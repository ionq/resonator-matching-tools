"""Estimate the series capacitor that critically couples a parallel RLC resonator.

Example: python critical_capacitor.py measurement.s2p --L-uH 1.45
All calculations use SI units; command-line inputs use uH and pF. Z0 is fixed at 50 ohms.
The sweep is cropped around the measured dip, then fitted once.
"""

import argparse
import json

import numpy as np
import skrf as rf
from scipy.optimize import brentq
from skrf.qfactor import Qfactor

Z0 = 50.0


def reflection(omega, R, L, C, C0):
    """Full circuit: series C0 feeding a parallel R, L, C resonator."""
    admittance = 1 / R + 1j * (omega * C - 1 / (omega * L))
    impedance = 1 / admittance - 1j / (omega * C0)
    return (impedance - Z0) / (impedance + Z0)


def fit_reflection(filename):
    """Estimate the dip width, crop to +/- that width, and fit S11 once."""
    s11 = rf.Network(filename).s11
    f, power = s11.f, abs(s11.s[:, 0, 0]) ** 2
    dip = np.argmin(power)
    level = (power.max() + power[dip]) / 2
    left = np.flatnonzero(power[:dip] >= level)[-1]
    right = dip + np.flatnonzero(power[dip:] >= level)[0]
    f_left = np.interp(level, power[left:left + 2][::-1], f[left:left + 2][::-1])
    f_right = np.interp(level, power[right - 1:right + 1], f[right - 1:right + 1])
    bandwidth = f_right - f_left  # Half-depth power width estimates f_L / Q_L.
    s11 = s11[abs(f - f[dip]) <= bandwidth]
    q = Qfactor(s11, res_type="reflection", f_L0=f[dip], Q_L0=f[dip] / bandwidth)
    q.fit(method="NLQFIT6")
    Q0 = float(q.Q_unloaded())
    kappa = float(Q0 / q.Q_L - 1)
    omega_L = float(2 * np.pi * q.f_L)
    return {"Q_L": float(q.Q_L), "Q_0": Q0, "kappa": kappa,
            "omega_L": omega_L, "f_L_MHz": float(q.f_L / 1e6)}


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
        trial_C0 = 1 / (omega * Z0 * u)
        # The old capacitor is only an internal nuisance parameter, not the answer.
        frequencies = omega * np.array([1 - 1e-6, 1, 1 + 1e-6])
        power = abs(reflection(frequencies, R, inductance, capacitance, trial_C0)) ** 2
        if R > Z0 and power[1] < min(power[0], power[2]):
            candidates.append((R, inductance, capacitance))
    R, L, C = candidates[0]

    # At critical coupling Zin = Z0 (both real and imaginary parts).
    # Solve for the NEW frequency, retaining the coupling-induced frequency shift.
    omega0 = 1 / np.sqrt(L * C)
    shift = np.sqrt(R / Z0 - 1) / (2 * R * C)
    # Algebraically sqrt(omega0^2+shift^2)-shift, without subtractive cancellation.
    omega_crit = omega0**2 / (np.hypot(omega0, shift) + shift)
    C0_crit = 1 / (omega_crit * np.sqrt(Z0 * (R - Z0)))
    mismatch = abs(reflection(omega_crit, R, L, C, C0_crit))
    return {
        "R_ohm": float(R), "L_uH": float(L * 1e6), "C_pF": float(C * 1e12),
        "f_0_MHz": float(omega0 / (2 * np.pi * 1e6)),
        "C0_critical_pF": float(C0_crit * 1e12),
        "f_critical_MHz": float(omega_crit / (2 * np.pi * 1e6)),
        "critical_S11_abs": float(mismatch),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", help="Touchstone file (.s2p or .s1p)")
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
    for name, value in result.items():
        print(f"{name:24s}: {value:.8g}" if isinstance(value, float) else f"{name:24s}: {value}")
    print("\nModel assumption: fitted f_L substitutes for the dip; Q0 and kappa map to the parallel RLC model.")
    if args.json:
        with open(args.json, "w", encoding="utf-8") as output:
            json.dump(result, output, indent=2)


if __name__ == "__main__":
    main()
