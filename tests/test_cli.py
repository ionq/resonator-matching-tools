"""Reject ambiguous circuit/component selections before reading measurements."""
import io
import unittest
from contextlib import redirect_stderr
from unittest.mock import patch

import estimate_coupling
import resonator


class InputTests(unittest.TestCase):
    def test_required_exclusive_flags_and_positive_components(self):
        for module in (resonator, estimate_coupling):
            extra = ["--C-match-pF", "11.5"] if module is estimate_coupling else []
            for options in (
                ["--L-uH", "1"],  # Missing circuit.
                ["-parallel", "-series", "--L-uH", "1"],
                ["-parallel"],  # Missing known component.
                ["-parallel", "--L-uH", "1", "--C-pF", "25"],
                ["-series", "--L-uH", "0"],
                ["-series", "--C-pF", "nan"],
            ):
                with self.subTest(script=module.__name__, options=options), \
                        patch("sys.argv", [module.__name__, "missing.s2p", *options, *extra]), \
                        patch.object(module, "fit_reflection") as fit, redirect_stderr(io.StringIO()):
                    with self.assertRaises(SystemExit) as error:
                        module.main()
                    self.assertEqual(error.exception.code, 2)
                    fit.assert_not_called()


if __name__ == "__main__":
    unittest.main()
