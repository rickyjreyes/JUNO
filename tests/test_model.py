import unittest
from model import sigma_log, retention, minimum_amplitude, k_half, modulation

class ModelTests(unittest.TestCase):
    def test_resolution(self):
        self.assertAlmostEqual(sigma_log(1), 0.0344818793, places=8)
    def test_half(self):
        for E in (0.5,1,4,12):
            self.assertAlmostEqual(retention(E,k_half(E)),0.5)
    def test_threshold(self):
        self.assertGreater(minimum_amplitude(4,20),0.016)
        self.assertLess(minimum_amplitude(6,20),0.016)
    def test_zero_frequency(self):
        self.assertAlmostEqual(modulation(4,0.016,0,0),0.016)
    def test_invalid_energy(self):
        with self.assertRaises(ValueError):
            sigma_log(0)
