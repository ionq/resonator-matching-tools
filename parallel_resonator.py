"""Estimate a series matching capacitor for a parallel RLC resonator.

Example: python parallel_resonator.py measurement.s2p --L-uH 1.45
Inputs use uH and pF; calculations use SI units. Z0 is fixed at 50 ohms.
"""
import argparse
import json

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

from resonance_fit import fit_reflection

Z0 = 50.0


def reflection(omega, R, L, C, C_match):
    """Full circuit: series C_match feeding a parallel R, L, C resonator."""
    admittance = 1 / R + 1j * (omega * C - 1 / (omega * L))
    impedance = 1 / admittance - 1j / (omega * C_match)
    return (impedance - Z0) / (impedance + Z0)


def critical_capacitor(Q0, kappa, omega, L=None, C=None):
    """Infer R and the missing L/C, then solve the exact critical-match equations.

    Assumptions: Q0 = R*sqrt(C/L), kappa = R*Ge(omega), and fitted omega_L
    substitutes for the dip frequency in d|S11|^2/domega = 0.
    These mappings from Q-circle results to circuit parameters are approximate.
    """
    def components(u):
        # u = |X_trial|/Z0. Retain the FULL external conductance:
        # Ge = Z0/(Z0^2 + X_trial^2), so R = kappa*Z0*(1+u^2).
        R = kappa * Z0 * (1 + u**2)
        if L is not None:
            return R, L, L * (Q0 / R) ** 2
        return R, C * (R / Q0) ** 2, C

    def dip_equation(u):
        R, inductance, capacitance = components(u)
        X = Z0 * u
        G = 1 / R
        B = omega * capacitance - 1 / (omega * inductance)
        # |S11|^2 = 1 - 4*Z0*G/D, where
        # D = (1 + X*B + Z0*G)^2 + (Z0*B - X*G)^2.
        # With fixed components, d|S11|^2/domega=0 is dD/domega=0.
        # X varies as 1/omega. The expression below is (1/2)*dD/domega.
        first = (1 + X * B + Z0 * G) * 2 * X / (omega**2 * inductance)
        second = (Z0 * B - X * G) * (
            Z0 * (capacitance + 1 / (omega**2 * inductance)) + X * G / omega
        )
        return first + second

    # Search broadly in reactance, then use a bracketed scalar root solver.
    # Keep minima that can be matched.
    grid = np.geomspace(1e-7, 1e7, 4000)
    values = np.array([dip_equation(u) for u in grid])
    crossings = np.flatnonzero(np.signbit(values[:-1]) != np.signbit(values[1:]))
    candidates = []
    for index in crossings:
        u = brentq(dip_equation, grid[index], grid[index + 1], xtol=1e-14)
        R, inductance, capacitance = components(u)
        trial_C_match = 1 / (omega * Z0 * u)
        # Check that the inferred current capacitor produces a local dip.
        frequencies = omega * np.array([1 - 1e-6, 1, 1 + 1e-6])
        power = abs(reflection(frequencies, R, inductance, capacitance, trial_C_match)) ** 2
        if R > Z0 and power[1] < min(power[0], power[2]):
            candidates.append((R, inductance, capacitance, trial_C_match))
    R, L, C, current_C_match = candidates[0]

    # At critical coupling Zin = Z0 (both real and imaginary parts).
    # Solve for the NEW frequency, retaining the coupling-induced frequency shift.
    omega0 = 1 / np.sqrt(L * C)
    shift = np.sqrt(R / Z0 - 1) / (2 * R * C)
    # Algebraically sqrt(omega0^2+shift^2)-shift, without subtractive cancellation.
    omega_crit = omega0**2 / (np.hypot(omega0, shift) + shift)
    C_match_crit = 1 / (omega_crit * np.sqrt(Z0 * (R - Z0)))
    mismatch = abs(reflection(omega_crit, R, L, C, C_match_crit))
    return {
        "R_ohm": float(R), "L_uH": float(L * 1e6), "C_pF": float(C * 1e12),
        "f_0_MHz": float(omega0 / (2 * np.pi * 1e6)),
        "C_match_current_pF": float(current_C_match * 1e12),
        "C_match_critical_pF": float(C_match_crit * 1e12),
        "f_critical_MHz": float(omega_crit / (2 * np.pi * 1e6)),
        "critical_S11_abs": float(mismatch),
    }


def rough_capacitor(Q0, omega, L=None, C=None):
    """Estimate the critical capacitor using omega_L for both omega0 and omega_crit."""
    R = Q0 * omega * L if L is not None else Q0 / (omega * C)
    return float(1 / (omega * np.sqrt(Z0 * (R - Z0))))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", help="Touchstone filename in s2p/ or an explicit file path")
    known = parser.add_mutually_exclusive_group(required=True)
    known.add_argument("--L-uH", type=float, help="Known resonator inductance in microhenries")
    known.add_argument("--C-pF", type=float, help="Known resonator capacitance in picofarads")
    parser.add_argument("--json", help="Optional output JSON filename")
    args = parser.parse_args()
    L = None if args.L_uH is None else args.L_uH * 1e-6
    C = None if args.C_pF is None else args.C_pF * 1e-12
    fitted = fit_reflection(args.file)
    matched = critical_capacitor(fitted["Q_0"], fitted["kappa"],
                                 fitted["omega_L"], L, C)
    result = {"source": args.file, "Z0_ohm": Z0, **fitted, **matched}
    decimals = {"Q_L": 1, "Q_0": 1, "kappa": 3, "f_L_MHz": 3, "f_0_MHz": 3, "f_critical_MHz": 3, "R_ohm": 0, "L_uH": 3}
    for name, value in result.items():
        if name in ("Z0_ohm", "omega_L", "critical_S11_abs"):
            continue
        formatted = f"{value:.{decimals.get(name, 2)}f}" if isinstance(value, float) else value
        print(f"{name:24s}: {formatted}")
    rough_pF = rough_capacitor(fitted["Q_0"], fitted["omega_L"], L, C) * 1e12
    print("\n\nRough estimate (ignoring frequency shifts)")
    print(f"{'C_match_critical_pF':24s}: {rough_pF:.2f}")
    if args.json:
        with open(args.json, "w", encoding="utf-8") as output:
            json.dump(result, output, indent=2)
    plt.show()


if __name__ == "__main__":
    main()
