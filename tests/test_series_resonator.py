"""Check series-circuit inversion against independently minimized reflection."""
import unittest

import numpy as np
from scipy.optimize import minimize_scalar

from functools import partial
import resonator

critical_capacitor = partial(resonator.critical_capacitor, circuit="series")
reflection = partial(resonator.reflection, circuit="series")


class MatchingTests(unittest.TestCase):
    def test_known_L_and_known_C(self):
        R, L, C, Z0 = 0.3, 1e-6, 25e-12, 50.0
        Q0 = np.sqrt(L / C) / R
        for current_capacitor in (1e-9, 2e-9):
            dip = minimize_scalar(
                lambda f: abs(reflection(2*np.pi*f*1e6, R, L, C, current_capacitor))**2,
                bounds=(31, 34), method="bounded", options={"xatol": 1e-12},
            )
            omega = 2 * np.pi * dip.x * 1e6
            kappa = Z0 / (R * (1 + (omega * Z0 * current_capacitor)**2))
            for known in ({"L": L}, {"C": C}):
                with self.subTest(current_capacitor=current_capacitor, known=known):
                    result = critical_capacitor(Q0, kappa, omega, **known)
                    self.assertAlmostEqual(result["R_ohm"] / R, 1, places=6)
                    self.assertAlmostEqual(result["L_uH"] * 1e-6 / L, 1, places=6)
                    self.assertAlmostEqual(result["C_pF"] * 1e-12 / C, 1, places=6)
                    self.assertAlmostEqual(result["C_match_current_pF"] * 1e-12 / current_capacitor, 1, places=6)
                    self.assertGreater(result["f_critical_MHz"], result["f_0_MHz"])
                    # Verify the actual parallel combination equals 50+j0 ohms.
                    w = 2 * np.pi * result["f_critical_MHz"] * 1e6
                    cm = result["C_match_critical_pF"] * 1e-12
                    r, l, c = result["R_ohm"], result["L_uH"] * 1e-6, result["C_pF"] * 1e-12
                    z = 1 / (1 / (r + 1j * (w*l - 1/(w*c))) + 1j*w*cm)
                    self.assertLess(abs(z - Z0), 1e-8)
                    self.assertLess(result["critical_S11_abs"], 1e-10)


if __name__ == "__main__":
    unittest.main()
