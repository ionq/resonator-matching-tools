"""Predict coupling for a user-specified matching capacitor on either circuit.

Example: python estimate_coupling.py measurement.s2p -parallel --L-uH 0.196 --C-match-pF 11.5
RLC is inferred from the measurement, then held fixed for the specified C_match.
"""
import argparse
import json

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

from resonator import Z0, add_inputs, check_circuit, critical_capacitor, positive, print_results
from resonance_fit import fit_reflection


def estimate_coupling(R, L, C, C_match, circuit):
    """Predict at reactive cancellation (susceptance or reactance); SI inputs."""
    check_circuit(circuit)
    if not all(np.isfinite(x) and x > 0 for x in (R, L, C, C_match)):
        raise ValueError("R, L, C, and C_match must be finite and positive.")
    omega0 = 1 / np.sqrt(L * C)

    def resonance_equation(t):
        # t = omega/omega0 keeps root-finder tolerance independent of MHz.
        omega = t * omega0
        denominator = 1 + (omega * Z0 * C_match)**2
        if circuit == "parallel":
            # Total susceptance divided by omega*C; external branch: Cm + Z0 in series.
            return 1 - 1 / t**2 + (C_match / C) / denominator
        # Total reactance divided by omega*L; external load: Cm in parallel with Z0.
        return 1 - 1 / t**2 - (Z0**2 * C_match / L) / denominator

    # The parallel root is below omega0; the series root is above it.
    # For series, omega^2*L <= 1/C + 1/Cm provides an upper bound.
    bounds = (1e-12, 1) if circuit == "parallel" else (1, np.sqrt(1 + C / C_match))
    omega = omega0 * brentq(resonance_equation, *bounds, xtol=1e-14)
    if circuit == "parallel":
        kappa = R * Z0 / (Z0**2 + 1 / (omega * C_match)**2)
    else:
        kappa = Z0 / (R * (1 + (omega * Z0 * C_match)**2))
    magnitude = abs(1 - kappa) / (1 + kappa)
    # A perfect ideal match has infinite return loss.
    s11_dB = float(20 * np.log10(magnitude)) if magnitude else -float("inf")
    return {
        "C_match_new_pF": float(C_match * 1e12),
        "f_res_new_MHz": float(omega / (2 * np.pi * 1e6)),
        "kappa_new": float(kappa),
        "S11_new_dB": s11_dB,
        "return_loss_new_dB": -s11_dB,
        "reflected_power_new_pct": float(100 * magnitude**2),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    add_inputs(parser)
    parser.add_argument("--C-match-pF", type=positive, required=True,
                        help="User-specified matching capacitor (pF)")
    args = parser.parse_args()
    L = None if args.L_uH is None else args.L_uH * 1e-6
    C = None if args.C_pF is None else args.C_pF * 1e-12

    # Reuse the original inference unchanged, and fit the measurement only once.
    fitted = fit_reflection(args.file)
    matched = critical_capacitor(fitted["Q_0"], fitted["kappa"], fitted["omega_L"], args.circuit, L=L, C=C)
    predicted = estimate_coupling(matched["R_ohm"], matched["L_uH"] * 1e-6,
                                  matched["C_pF"] * 1e-12, args.C_match_pF * 1e-12, args.circuit)
    original = {"source": args.file, "circuit": args.circuit, "Z0_ohm": Z0, **fitted, **matched}
    condition = "susceptance" if args.circuit == "parallel" else "reactance"
    for title, values in (("Original measured setup", original),
                          (f"User-specified capacitor (at zero total {condition})", predicted)):
        print(f"\n{title}")
        print_results(values, args.circuit)
    if args.json:
        # JSON has no infinity: null represents an ideal perfect-match dB value.
        result = {**original, **predicted}
        result = {k: None if isinstance(v, float) and not np.isfinite(v) else v
                  for k, v in result.items()}
        with open(args.json, "w", encoding="utf-8") as output:
            json.dump(result, output, indent=2, allow_nan=False)
    plt.show()


if __name__ == "__main__":
    main()
