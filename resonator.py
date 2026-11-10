"""Infer current and critical matching capacitors for either resonator circuit.

Example: python resonator.py measurement.s2p -parallel --L-uH 1.45
Use -series for a series RLC with a shunt matching capacitor.
Inputs use uH and pF; calculations use SI units and a 50-ohm port.
"""
import argparse
import json

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

from resonance_fit import fit_reflection

Z0 = 50.0


def check_circuit(circuit):
    if circuit not in ("parallel", "series"):
        raise ValueError("circuit must be 'parallel' or 'series'")


def reflection(omega, R, L, C, C_match, circuit):
    """Full input reflection, including the matching capacitor."""
    check_circuit(circuit)
    if circuit == "parallel":
        admittance = 1 / R + 1j * (omega * C - 1 / (omega * L))
        impedance = 1 / admittance - 1j / (omega * C_match)
        return (impedance - Z0) / (impedance + Z0)
    impedance = R + 1j * (omega * L - 1 / (omega * C))
    admittance = 1 / impedance + 1j * omega * C_match
    return (1 - Z0 * admittance) / (1 + Z0 * admittance)


def critical_capacitor(Q0, kappa, omega, circuit, L=None, C=None):
    """Infer RLC from the fit, then solve Zin = Z0 for critical matching.

    Q-to-circuit mappings are approximate. As in the original scripts, the
    fitted omega substitutes for the dip frequency in d|S11|^2/domega = 0.
    """
    check_circuit(circuit)
    parallel = circuit == "parallel"

    def components(u):
        # Parallel: u = 1/(omega*Z0*Cm), Q0 = R*sqrt(C/L).
        # Series:   u = omega*Z0*Cm,     Q0 = sqrt(L/C)/R.
        R = kappa * Z0 * (1 + u**2) if parallel else Z0 / (kappa * (1 + u**2))
        ratio = Q0 / R if parallel else 1 / (Q0 * R)  # sqrt(C/L)
        return (R, L, L * ratio**2) if L is not None else (R, C / ratio**2, C)

    def dip_equation(u):
        R, inductance, capacitance = components(u)
        # Return half the derivative of the reflection-power denominator,
        # holding all components fixed, including the trial matching capacitor.
        if parallel:
            X, G = Z0 * u, 1 / R
            B = omega * capacitance - 1 / (omega * inductance)
            return (1 + X*B + Z0*G) * 2*X / (omega**2 * inductance) + (
                Z0*B - X*G) * (Z0 * (capacitance + 1/(omega**2 * inductance)) + X*G/omega)
        X = omega * inductance - 1 / (omega * capacitance)
        dX = inductance + 1 / (omega**2 * capacitance)
        return -(R + Z0 - u*X) * (u*X/omega + u*dX) + (X + u*R) * (dX + u*R/omega)

    grid = np.geomspace(1e-7, 1e7, 4000)
    values = np.array([dip_equation(u) for u in grid])
    crossings = np.flatnonzero(np.signbit(values[:-1]) != np.signbit(values[1:]))
    for index in crossings:
        u = brentq(dip_equation, grid[index], grid[index + 1], xtol=1e-14)
        R, inductance, capacitance = components(u)
        current = 1 / (omega * Z0 * u) if parallel else u / (omega * Z0)
        frequencies = omega * np.array([1 - 1e-6, 1, 1 + 1e-6])
        power = abs(reflection(frequencies, R, inductance, capacitance, current, circuit))**2
        matchable = R > Z0 if parallel else 0 < R < Z0
        if matchable and power[1] < min(power[0], power[2]):
            L, C = inductance, capacitance
            break  # Retain the first matchable local minimum.
    else:
        raise ValueError(f"No matchable {circuit} RLC solution found for this fit.")

    omega0 = 1 / np.sqrt(L * C)
    if parallel:
        shift = np.sqrt(R / Z0 - 1) / (2 * R * C)
        # Stable form of sqrt(omega0^2 + shift^2) - shift.
        omega_crit = omega0**2 / (np.hypot(omega0, shift) + shift)
        critical = 1 / (omega_crit * np.sqrt(Z0 * (R - Z0)))
    else:
        reactance = np.sqrt(R * (Z0 - R))
        shift = reactance / (2 * L)
        omega_crit = np.hypot(omega0, shift) + shift
        critical = reactance / (omega_crit * R * Z0)
    return {
        "R_ohm": float(R), "L_uH": float(L * 1e6), "C_pF": float(C * 1e12),
        "f_0_MHz": float(omega0 / (2 * np.pi * 1e6)),
        "C_match_current_pF": float(current * 1e12),
        "C_match_critical_pF": float(critical * 1e12),
        "f_critical_MHz": float(omega_crit / (2 * np.pi * 1e6)),
        "critical_S11_abs": float(abs(reflection(omega_crit, R, L, C, critical, circuit))),
    }


def rough_capacitor(Q0, omega, circuit, L=None, C=None):
    """Use the fitted frequency for both bare and critical resonance."""
    check_circuit(circuit)
    if circuit == "parallel":
        R = Q0 * omega * L if L is not None else Q0 / (omega * C)
        return float(1 / (omega * np.sqrt(Z0 * (R - Z0))))
    R = omega * L / Q0 if L is not None else 1 / (omega * C * Q0)
    return float(np.sqrt(R * (Z0 - R)) / (omega * R * Z0))


def positive(value):
    """Reject nonphysical component values before fitting."""
    number = float(value)
    if not np.isfinite(number) or number <= 0:
        raise argparse.ArgumentTypeError("component values must be finite and positive")
    return number


def add_inputs(parser):
    """Shared input options for both command-line scripts."""
    parser.add_argument("file", help="Touchstone filename in s2p/ or an explicit path")
    circuit = parser.add_mutually_exclusive_group(required=True)
    circuit.add_argument("-parallel", dest="circuit", action="store_const", const="parallel",
                         help="Parallel RLC with a series matching capacitor")
    circuit.add_argument("-series", dest="circuit", action="store_const", const="series",
                         help="Series RLC with a shunt matching capacitor")
    known = parser.add_mutually_exclusive_group(required=True)
    known.add_argument("--L-uH", type=positive, help="Known resonator inductance (uH)")
    known.add_argument("--C-pF", type=positive, help="Known resonator capacitance (pF)")
    parser.add_argument("--json", help="Optional output JSON filename")


def print_results(values, circuit):
    """Keep the usual precision and leave redundant/internal values in JSON."""
    decimals = {"Q_L": 1, "Q_0": 1, "kappa": 3, "kappa_new": 3,
                "f_L_MHz": 3, "f_0_MHz": 3, "f_critical_MHz": 3,
                "f_res_new_MHz": 3, "R_ohm": 0 if circuit == "parallel" else 3, "L_uH": 3}
    for name, value in values.items():
        if name in ("Z0_ohm", "omega_L", "critical_S11_abs", "return_loss_new_dB"):
            continue
        formatted = f"{value:.{decimals.get(name, 2)}f}" if isinstance(value, float) else value
        print(f"{name:24s}: {formatted}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    add_inputs(parser)
    args = parser.parse_args()
    L = None if args.L_uH is None else args.L_uH * 1e-6
    C = None if args.C_pF is None else args.C_pF * 1e-12
    fitted = fit_reflection(args.file)
    matched = critical_capacitor(fitted["Q_0"], fitted["kappa"], fitted["omega_L"], args.circuit, L, C)
    result = {"source": args.file, "circuit": args.circuit, "Z0_ohm": Z0, **fitted, **matched}
    print_results(result, args.circuit)
    rough_pF = rough_capacitor(fitted["Q_0"], fitted["omega_L"], args.circuit, L, C) * 1e12
    print("\n\nRough estimate (ignoring frequency shifts)")
    print(f"{'C_match_critical_pF':24s}: {rough_pF:.2f}")
    if args.json:
        with open(args.json, "w", encoding="utf-8") as output:
            json.dump(result, output, indent=2)
    plt.show()


if __name__ == "__main__":
    main()
