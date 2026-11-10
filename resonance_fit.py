"""Shared S11 fitting and plots for resonator.py and estimate_coupling.py."""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import skrf as rf
from skrf.qfactor import Qfactor


def fit_reflection(filename):
    """Estimate the dip width, crop to +/- that width, and fit S11 once."""
    filename = Path(filename)
    stored_file = Path(__file__).resolve().parent / "s2p" / filename.name
    if filename.parent == Path(".") and stored_file.is_file():
        filename = stored_file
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
    fig = plot_fit(s11, q)
    pdf_path = Path(filename).with_name(Path(filename).stem + "_fit.pdf")
    fig.savefig(pdf_path)
    print(f"Fit plots saved to: {pdf_path}")
    return {"Q_L": float(q.Q_L), "Q_0": Q0, "kappa": kappa,
            "omega_L": omega_L, "f_L_MHz": float(q.f_L / 1e6)}


def plot_fit(s11, q):
    """Compare the fitted response and Q circle with the data used in the fit."""
    frequency = rf.Frequency(s11.f[0], s11.f[-1], 1001, unit="Hz")
    fitted = q.fitted_network(frequency=frequency)
    fig, (magnitude, smith) = plt.subplots(1, 2, figsize=(12, 5), layout="constrained")

    magnitude.plot(s11.f / 1e6, s11.s_db[:, 0, 0], ".", label="Measured", color="tab:blue")
    magnitude.plot(fitted.f / 1e6, fitted.s_db[:, 0, 0], label="Q-circle fit", color="C1")
    magnitude.set(xlabel="Frequency (MHz)", ylabel=r"$20\log_{10}|S_{11}|$ (dB)",
                  title="S11 magnitude — fitting window")
    magnitude.grid(alpha=0.3)
    magnitude.legend()

    # A=1 keeps the circle on the same scale as the measured S11.
    diameter, off_resonance, on_resonance = q.Q_circle(A=1)
    circle = (off_resonance + on_resonance) / 2 + diameter / 2 * np.exp(
        1j * np.linspace(0, 2 * np.pi, 361))
    radius = max(1.0, 1.05 * np.max(abs(np.r_[s11.s[:, 0, 0], circle])))
    s11.plot_s_smith(ax=smith, r=radius, linestyle="None", marker=".",
                    color="tab:blue", label="Measured")
    smith.plot(circle.real, circle.imag, "--", color="C1", alpha=0.5, label="Full Q circle")
    fitted.plot_s_smith(ax=smith, r=radius, color="C1", label="Q-circle fit")
    smith.set_title("S11 Smith chart")
    smith.legend(loc="lower left")
    fig.suptitle(f"$f_L$ = {q.f_L / 1e6:.3f} MHz, $Q_L$ = {q.Q_L:.1f}")
    return fig
