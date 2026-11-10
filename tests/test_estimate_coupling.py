"""Check specified-capacitor predictions against both circuits and the CLI."""
import io
import json
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import skrf as rf

import estimate_coupling as estimator
import resonance_fit
from resonator import critical_capacitor, reflection


class CouplingTests(unittest.TestCase):
    def test_report_example_and_circuit_agreement(self):
        R, L, C = 1856, .196e-6, 124.85e-12
        for cm in (5e-12, 11.5e-12, 30e-12):
            result = estimator.estimate_coupling(R, L, C, cm, "parallel")
            omega = 2 * np.pi * result["f_res_new_MHz"] * 1e6
            external = 1 / (50 - 1j / (omega * cm))
            total = 1 / R + 1j * (omega * C - 1 / (omega * L)) + external
            self.assertAlmostEqual(total.imag, 0, places=12)
            magnitude = abs(reflection(omega, R, L, C, cm, "parallel"))
            self.assertAlmostEqual(result["S11_new_dB"], 20*np.log10(magnitude), places=9)
        result = estimator.estimate_coupling(R, L, C, 11.5e-12, "parallel")
        self.assertAlmostEqual(result["f_res_new_MHz"], 30.8026924654, places=8)
        self.assertAlmostEqual(result["kappa_new"], .4540830969, places=8)
        self.assertAlmostEqual(result["return_loss_new_dB"], 8.5092536893, places=8)

    def test_critical_match_and_invalid_components(self):
        matched = critical_capacitor(46.9, 1.092, 2*np.pi*30.091e6, "parallel", L=.196e-6)
        result = estimator.estimate_coupling(matched["R_ohm"], matched["L_uH"]*1e-6,
                                            matched["C_pF"]*1e-12,
                                            matched["C_match_critical_pF"]*1e-12, "parallel")
        self.assertAlmostEqual(result["kappa_new"], 1, places=10)
        self.assertLess(result["reflected_power_new_pct"], 1e-20)
        for bad in (0, -1, float("nan"), float("inf")):
            with self.assertRaises(ValueError):
                estimator.estimate_coupling(1856, .196e-6, 124.85e-12, bad, "parallel")

    def test_series_circuit_and_critical_match(self):
        R, L, C = .3, 1e-6, 25e-12
        omega0 = 1 / np.sqrt(L*C)
        shift = np.sqrt(R*(50-R)) / (2*L)
        critical_omega = np.hypot(omega0, shift) + shift
        critical_cm = np.sqrt(R*(50-R)) / (critical_omega*R*50)
        for cm in (1e-10, 1e-9, 2e-9, critical_cm):
            result = estimator.estimate_coupling(R, L, C, cm, "series")
            omega = 2*np.pi*result["f_res_new_MHz"]*1e6
            total = R + 1j*(omega*L - 1/(omega*C)) + 50/(1+1j*omega*50*cm)
            self.assertAlmostEqual(total.imag, 0, places=10)
            self.assertGreater(omega, omega0)
            gamma = reflection(omega, R, L, C, cm, "series")
            predicted_power = result["reflected_power_new_pct"] / 100
            self.assertAlmostEqual(predicted_power, abs(gamma)**2, places=12)
            if cm == critical_cm:
                self.assertAlmostEqual(result["kappa_new"], 1, places=10)
                self.assertLess(predicted_power, 1e-20)

    def test_measurement_workflow_with_either_known_component(self):
        cases = (("parallel", 1856, .196e-6, 124.85e-12, 18.42e-12, 11.5e-12, 26, 35),
                 ("series", .3, 1e-6, 25e-12, 1e-9, 2e-9, 31, 34))
        for circuit, R, L, C, current, cm, low, high in cases:
            with self.subTest(circuit=circuit), tempfile.TemporaryDirectory() as folder:
                root = Path(folder)
                f = np.linspace(low, high, 4001) * 1e6
                s = np.zeros((len(f), 2, 2), dtype=complex)
                s[:, 0, 0] = reflection(2*np.pi*f, R, L, C, current, circuit)
                measurement = root / "measurement.s2p"
                rf.Network(f=f, s=s, z0=50).write_touchstone(str(measurement))
                for flag, value in (("--L-uH", L*1e6), ("--C-pF", C*1e12)):
                    output = root / "result.json"
                    args = ["estimate_coupling.py", str(measurement), "-"+circuit, flag, str(value),
                            "--C-match-pF", str(cm*1e12), "--json", str(output)]
                    with patch("sys.argv", args), patch.object(plt, "show"), \
                            patch.object(resonance_fit.Qfactor, "fit", autospec=True,
                                         side_effect=resonance_fit.Qfactor.fit) as fit, \
                            redirect_stdout(io.StringIO()) as console:
                        estimator.main()
                    self.assertEqual(fit.call_count, 1)
                    result = json.loads(output.read_text())
                    self.assertEqual(result["circuit"], circuit)
                    self.assertTrue((root / "measurement_fit.pdf").read_bytes().startswith(b"%PDF-"))
                    self.assertIn("Original measured setup", console.getvalue())
                    self.assertIn("User-specified capacitor", console.getvalue())
                    self.assertNotIn("return_loss_new_dB", console.getvalue())
                    self.assertAlmostEqual(result["C_match_new_pF"], cm*1e12)
                    self.assertGreater(result["kappa"], 1)
                    self.assertLess(result["kappa_new"], 1)
                    # Compare to the inferred circuit: Q-circle inference is approximate.
                    omega = 2*np.pi*result["f_res_new_MHz"]*1e6
                    gamma = reflection(omega, result["R_ohm"], result["L_uH"]*1e-6,
                                       result["C_pF"]*1e-12, cm, circuit)
                    self.assertAlmostEqual(result["return_loss_new_dB"],
                                           -20*np.log10(abs(gamma)), places=9)
                    digits = 0 if circuit == "parallel" else 3
                    self.assertIn(f"{'R_ohm':24s}: {result['R_ohm']:.{digits}f}", console.getvalue())
                    plt.close("all")


if __name__ == "__main__":
    unittest.main()
