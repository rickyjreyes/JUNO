"""Covariance-based spectral scan for verified, response-folded inputs."""
import argparse
import hashlib
import json
import numpy as np
from scipy.optimize import minimize

def prepare(d):
    y, signal, background, energy, response, cov = [np.asarray(d[k],float) for k in ("observed","signal_true","background_reco","energy_true_mev","response","covariance")]
    if y.ndim!=1 or energy.ndim!=1 or signal.shape!=energy.shape or background.shape!=y.shape or response.shape!=(len(y),len(energy)) or cov.shape!=(len(y),len(y)):
        raise ValueError("Inconsistent input dimensions")
    if not all(np.all(np.isfinite(x)) for x in (y,signal,background,energy,response,cov)):
        raise ValueError("Nonfinite input")
    if np.any(energy<=0) or np.any(signal<0) or np.any(background<0) or np.any(response<0) or np.any(response.sum(axis=0)>1+1e-8):
        raise ValueError("Invalid energies, yields or response probabilities")
    if not np.allclose(cov,cov.T):
        raise ValueError("Covariance must be symmetric")
    L=np.linalg.cholesky(cov)
    baseline=response@signal+background
    nuisance=np.asarray(d.get("nuisance_templates",np.empty((len(y),0))),float)
    if nuisance.ndim!=2 or nuisance.shape[0]!=len(y) or not np.all(np.isfinite(nuisance)):
        raise ValueError("Invalid nuisance templates")
    # Templates represent one-standard-deviation shifts with independent Gaussian priors.
    W=np.linalg.solve(L,nuisance)
    P=np.eye(len(y))-W@np.linalg.solve(np.eye(W.shape[1])+W.T@W,W.T)
    return y,baseline,L,P,signal,energy,response

def scan(d, simulations=1000, seed=20261218):
    y,b,L,P,s,E,R=prepare(d)
    grid=np.linspace(5,25,201)
    templates=[]
    for k in grid:
        X=R@(s[:,None]*np.column_stack((np.cos(k*np.log(E)),np.sin(k*np.log(E)))))
        templates.append(np.linalg.solve(L,X))
    def fit(residual):
        r=np.linalg.solve(L,residual)
        best=(0.,None,0.,None)
        for k,X in zip(grid,templates):
            H=X.T@P@X
            g=X.T@P@r
            v=np.linalg.lstsq(H,g,rcond=None)[0]
            if np.linalg.norm(v)>0.02:
                opt=minimize(lambda a: a@H@a-2*g@a,v*0.02/np.linalg.norm(v),jac=lambda a:2*(H@a-g),constraints=[{"type":"ineq","fun":lambda a:0.0004-a@a,"jac":lambda a:-2*a}],method="SLSQP",options={"ftol":1e-10})
                if not opt.success or np.linalg.norm(opt.x)>0.0200001:
                    raise RuntimeError("Constrained fit failed")
                v=opt.x
            improvement=float(2*g@v-v@H@v)
            if improvement>best[0]:
                best=(improvement,float(k),float(np.linalg.norm(v)),float(np.arctan2(-v[1],v[0])%(2*np.pi)))
        return best
    observed=fit(y-b)
    rng=np.random.default_rng(seed)
    N=np.asarray(d.get("nuisance_templates",np.empty((len(y),0))),float)
    exceed=0
    for _ in range(simulations):
        residual=L@rng.standard_normal(len(y))+N@rng.standard_normal(N.shape[1])
        exceed+=fit(residual)[0]>=observed[0]
    return dict(delta_chi2=observed[0],k=observed[1],amplitude=observed[2],phase=observed[3],global_p=(exceed+1)/(simulations+1),exceedances=int(exceed),simulations=simulations,seed=seed,amplitude_band_compatible_point_estimate=0.015<=observed[2]<=0.0169)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("input")
    p.add_argument("--simulations",type=int,default=1000)
    p.add_argument("--seed",type=int,default=20261218)
    a=p.parse_args()
    if a.simulations<1: p.error("Positive simulation count required")
    raw=open(a.input,"rb").read()
    d=json.loads(raw)
    if d.get("data_kind") not in ("synthetic","experimental"):
        p.error("Explicit data_kind required")
    if d["data_kind"]=="experimental" and not d.get("source_manifest"):
        p.error("Experimental provenance manifest required")
    print(json.dumps(dict(data_kind=d["data_kind"],input_sha256=hashlib.sha256(raw).hexdigest(),**scan(d,a.simulations,a.seed)),indent=2))
