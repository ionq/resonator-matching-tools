"""Estimate a shunt matching capacitor for a series RLC resonator.

Example: python series_resonator.py measurement.s2p --L-uH 1.45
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
    """Shunt C_match in parallel with the entire series RLC branch."""
    impedance = R + 1j * (omega * L - 1 / (omega * C))
    admittance = 1 / impedance + 1j * omega * C_match
    return (1 - Z0 * admittance) / (1 + Z0 * admittance)


def critical_capacitor(Q0, kappa, omega, L=None, C=None):
    """Infer the series RLC components, then solve the exact critical match.

    Use Q0 = sqrt(L/C)/R and kappa = Re(Ze)/R at the dip frequency,
    with Ze = Z0 / (1 + j*omega*Z0*C_match).
    These mappings from Q-circle results to circuit parameters are approximate.
    """
    def components(v):
        # v = omega*Z0*C_match; Re(Ze) = Z0/(1+v^2).
        R = Z0 / (kappa * (1 + v**2))
        if L is not None:
            return R, L, L / (Q0 * R)**2
        return R, C * (Q0 * R)**2, C

    def dip_equation(v):
        R, inductance, capacitance = components(v)
        X = omega * inductance - 1 / (omega * capacitance)
        dX = inductance + 1 / (omega**2 * capacitance)
        # |S11|^2 = 1 - 4*Z0*R/D, where
        # D = (R+Z0-v*X)^2 + (X+v*R)^2.
        # Return (1/2)*dD/domega with components fixed and dv/domega = v/omega.
        return -(R + Z0 - v * X) * (v * X / omega + v * dX) + (
            X + v * R) * (dX + v * R / omega)

    grid = np.geomspace(1e-7, 1e7, 4000)
    values = np.array([dip_equation(v) for v in grid])
    crossings = np.flatnonzero(np.signbit(values[:-1]) != np.signbit(values[1:]))
    candidates = []
    for index in crossings:
        v = brentq(dip_equation, grid[index], grid[index + 1], xtol=1e-14)
        R, inductance, capacitance = components(v)
        trial_C_match = v / (omega * Z0)
        frequencies = omega * np.array([1 - 1e-6, 1, 1 + 1e-6])
        power = abs(reflection(frequencies, R, inductance, capacitance, trial_C_match))**2
        if 0 < R < Z0 and power[1] < min(power[0], power[2]):
            candidates.append((R, inductance, capacitance, trial_C_match))
    R, L, C, current_C_match = candidates[0]

    # Zin = Z0 requires X = sqrt(R*(Z0-R)); the match is above the bare resonance.
    omega0 = 1 / np.sqrt(L * C)
    reactance = np.sqrt(R * (Z0 - R))
    shift = reactance / (2 * L)
    omega_crit = np.hypot(omega0, shift) + shift
    C_match_crit = reactance / (omega_crit * R * Z0)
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
    R = omega * L / Q0 if L is not None else 1 / (omega * C * Q0)
    return float(np.sqrt(R * (Z0 - R)) / (omega * R * Z0))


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
    decimals = {"Q_L": 1, "Q_0": 1, "kappa": 3, "f_L_MHz": 3, "f_0_MHz": 3, "f_critical_MHz": 3, "R_ohm": 3, "L_uH": 3}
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
