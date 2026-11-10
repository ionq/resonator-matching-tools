"""Check both known-component paths against an independently minimized circuit."""
import unittest

import numpy as np
from scipy.optimize import minimize_scalar

from functools import partial
import resonator

critical_capacitor = partial(resonator.critical_capacitor, circuit="parallel")
reflection = partial(resonator.reflection, circuit="parallel")


class MatchingTests(unittest.TestCase):
    def test_known_L_and_known_C(self):
        # Generate exact circuit summaries at the actual dip. This tests the
        # inversion separately from the approximate Q-circle-to-circuit mapping.
        R, L, C, Z0 = 164828.0, 1.45e-6, 16.943154e-12, 50.0
        Q0 = R * np.sqrt(C / L)
        for trial_C_match in (1.3e-12, 2.198e-12):
            dip = minimize_scalar(
                lambda f_MHz: abs(reflection(2*np.pi*f_MHz*1e6, R, L, C, trial_C_match))**2,
                bounds=(28, 33), method="bounded", options={"xatol": 1e-12},
            )
            omega = 2 * np.pi * dip.x * 1e6
            kappa = R * Z0 / (Z0**2 + 1 / (omega * trial_C_match)**2)
            for known in ({"L": L}, {"C": C}):
                with self.subTest(trial_C_match=trial_C_match, known=known):
                    result = critical_capacitor(Q0, kappa, omega, **known)
                    self.assertAlmostEqual(result["R_ohm"] / R, 1, places=6)
                    self.assertAlmostEqual(result["L_uH"] * 1e-6 / L, 1, places=6)
                    self.assertAlmostEqual(result["C_pF"] * 1e-12 / C, 1, places=6)
                    self.assertAlmostEqual(result["C_match_current_pF"] * 1e-12 / trial_C_match, 1, places=6)
                    self.assertLess(result["critical_S11_abs"], 1e-10)

    def test_prior_result(self):
        result = critical_capacitor(563.43535, 1.0150253,
                                    2*np.pi*30.5041308e6, L=1.45e-6)
        self.assertAlmostEqual(result["C_match_critical_pF"], 1.8170277, places=6)



if __name__ == "__main__":
    unittest.main()
