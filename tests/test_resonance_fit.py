"""Exercise both command-line workflows with synthetic measurements."""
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

import parallel_resonator
import resonance_fit
import series_resonator


class WorkflowTests(unittest.TestCase):
    def test_both_circuits_fit_once_and_export(self):
        cases = (
            (parallel_resonator, 164828, 1.45e-6, 16.943154e-12, 2.198e-12, 28, 33),
            (series_resonator, 0.3, 1e-6, 25e-12, 1e-9, 31, 34),
        )
        for module, R, L, C, cm, low, high in cases:
            with self.subTest(circuit=module.__name__), tempfile.TemporaryDirectory() as folder:
                root = Path(folder)
                (root / "s2p").mkdir()
                f = np.linspace(low, high, 4001) * 1e6
                s = np.zeros((len(f), 2, 2), dtype=complex)
                s[:, 0, 0] = module.reflection(2*np.pi*f, R, L, C, cm)
                rf.Network(f=f, s=s, z0=50).write_touchstone(str(root / "s2p/measurement.s2p"))
                output = root / "result.json"
                arguments = [module.__name__, "measurement.s2p", "--L-uH", str(L*1e6), "--json", str(output)]
                with patch("sys.argv", arguments), patch.object(resonance_fit, "__file__", str(root / "resonance_fit.py")), \
                        patch.object(resonance_fit.Qfactor, "fit", autospec=True, side_effect=resonance_fit.Qfactor.fit) as fit, \
                        patch.object(plt, "show") as show, redirect_stdout(io.StringIO()) as console:
                    module.main()
                self.assertEqual(fit.call_count, 1)
                show.assert_called_once()
                self.assertTrue((root / "s2p/measurement_fit.pdf").read_bytes().startswith(b"%PDF-"))
                result = json.loads(output.read_text())
                self.assertLess(result["critical_S11_abs"], 1e-8)
                self.assertGreater(result["C_match_current_pF"], 0)
                self.assertGreater(result["C_match_critical_pF"], 0)
                for key in ("Z0_ohm", "omega_L", "f_0_MHz", "f_critical_MHz", "critical_S11_abs"):
                    self.assertNotIn(key, console.getvalue())
                    self.assertIn(key, result)
                precision = {"Q_L": 1, "Q_0": 1, "kappa": 3, "f_L_MHz": 3, "R_ohm": 0,
                             "L_uH": 3, "C_pF": 2, "C_match_current_pF": 2, "C_match_critical_pF": 2}
                for key, digits in precision.items():
                    self.assertIn(f"{key:24s}: {result[key]:.{digits}f}", console.getvalue())
                fig = plt.gcf()
                self.assertEqual(len(fig.axes), 2)
                self.assertEqual(fig._suptitle.get_text(),
                                 f"$f_L$ = {result['f_L_MHz']:.3f} MHz, $Q_L$ = {result['Q_L']:.1f}")
                plt.close("all")


if __name__ == "__main__":
    unittest.main()
