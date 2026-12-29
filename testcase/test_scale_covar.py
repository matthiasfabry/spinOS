import io
import unittest
from contextlib import redirect_stdout
from pathlib import Path

import numpy as np

from modules.minimizer import LMminimizer
from modules.spinOS_io import guess_loader


class TestScaleCovariance(unittest.TestCase):
    def test_scaling_changes_uncertainty_but_not_fit(self):
        folder = Path(__file__).parent
        guesses = guess_loader(str(folder), 'guesses.txt')
        # Fit only the velocity offset so its unscaled uncertainty is known.
        guesses = {key: (value, key == 'gamma1') for key, (value, _) in guesses.items()}
        rv = np.loadtxt(folder / 'primary_vels.txt')
        with redirect_stdout(io.StringIO()):
            scaled = LMminimizer(guesses, {'RV1': rv})[0]
            unscaled = LMminimizer(guesses, {'RV1': rv}, scale_covar=False)[0]

        self.assertAlmostEqual(scaled.params['gamma1'].value, unscaled.params['gamma1'].value)
        self.assertAlmostEqual(scaled.chisqr, unscaled.chisqr)
        expected = 1 / np.sqrt(np.sum(1 / rv[:, 2] ** 2))
        np.testing.assert_allclose(unscaled.params['gamma1'].stderr, expected, rtol=1e-5)
        np.testing.assert_allclose(scaled.params['gamma1'].stderr, expected * np.sqrt(scaled.redchi),
                                   rtol=1e-5)
