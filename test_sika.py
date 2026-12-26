"""Run SIKA 7 checks without interactive prompts or saved figures."""
import unittest

import matplotlib
matplotlib.use("Agg")
import sika7


class SikaTests(unittest.TestCase):
    def test_core(self):
        self.assertTrue(sika7.self_test(verbose=True))

    def test_mechanical_toppling(self):
        self.assertTrue(sika7.toppling_self_test())

    def test_normal_faulting(self):
        sika7.nf_tests()


if __name__ == "__main__":
    unittest.main(verbosity=2)
