# Resonator matching tools

Estimate the **series coupling capacitor** $C_{\mathrm{match}}$ needed to critically couple a
**parallel RLC resonator** to a fixed 50-ohm reference impedance.

The calculation lives in one commented script, `critical_capacitor.py`.
Supply a cold Touchstone measurement and either the resonator inductance **L**
or resonator capacitance **C**. C is the parallel resonator capacitance, not $C_{\mathrm{match}}$.
Use effective values appropriate to the cold assembly.
For a short derivation, see [the LaTeX overview](critical_capacitor_overview.tex).

## Install and run

Requires Python 3.10 or newer. From this folder:

Place your `.s2p` measurement files in the `s2p/` folder beside the script.
Pass just the filename as shown below; the script looks in that folder
automatically. Explicit file paths also work. Measurement files are ignored
by Git; only the empty-folder placeholder is tracked.

```bash
python -m pip install -r requirements.txt
python critical_capacitor.py "measurement.s2p" --L-uH 1.45
```

Or specify C in picofarads instead:

```bash
python critical_capacitor.py "measurement.s2p" --C-pF 16.943154
```

Optionally save the results as JSON:

```bash
python critical_capacitor.py "measurement.s2p" --L-uH 1.45 --json result.json
```

Every run opens a figure with S11 log magnitude in dB and a Smith chart. Both show
the data in the fitting window as points and the fitted response as a solid
curve. The Smith chart also shows the complete Q circle as a dashed curve.
The plots reuse the single fit and are automatically saved together as
`<measurement_stem>_fit.pdf` beside the input file. For example,
`s2p/measurement.s2p` produces `s2p/measurement_fit.pdf`. Rerunning replaces that PDF.

The measurement may cover a wider range. The script finds the deepest S11 dip
and estimates its linewidth from the half-depth crossings of $|S_{11}|^2$, using
the maximum measured power as the baseline. It crops to the dip frequency
plus or minus that linewidth (approximately $f_{\mathrm{est}} \pm f_{\mathrm{est}}/Q_{L,\mathrm{est}}$), then
performs one circle fit. This simple estimate assumes an isolated, resolved dip
with an approximately flat baseline and both half-depth crossings in the sweep.
The input data must use a 50-ohm reference impedance; no renormalization is applied.
S1P files also work. S2P files use **S11 only**; S21 is not fitted.

## What the code does

1. `fit_reflection()` extracts S11, estimates the dip center and linewidth,
   and crops the data as described above. It performs one reflection Q-circle
   fit using NLQFIT6, seeded with the estimated frequency and loaded Q.
   It returns $Q_L$, $Q_0$, $\kappa = Q_0/Q_L - 1$, $\omega_L = 2\pi f_L$ in rad/s,
   and $f_L$ in MHz. $Q_0$ uses automatic off-resonance normalization.
2. `critical_capacitor()` combines those results with your L or C to infer the
   parallel RLC parameters. It solves one scalar equation numerically.
3. It holds R, L, and C fixed, calculates the new critical-match frequency and
   $C_{\mathrm{match}}$. The console reports the inferred current capacitor as
   `C_match_current_pF` and the target capacitor as `C_match_critical_pF`.
   Console precision is 1 decimal place for the Qs, 3 for kappa, f_L, and L,
   0 for R, and 2 for all capacitances. `Z0_ohm`, `omega_L`, `f_0_MHz`,
   `f_critical_MHz`, and `critical_S11_abs` remain in the returned results and
   optional JSON at full precision, but are not printed.

The core relations are:

$$
\begin{aligned}
Q_0 &= R\sqrt{C/L}, & G_e &= \frac{Z_0}{Z_0^2+X_{\mathrm{trial}}^2}, \\
\kappa &= R G_e, & X_{\mathrm{trial}} &= \frac{1}{\omega_L C_{\mathrm{match,trial}}}, \\
Z_{\mathrm{in}}(\omega) &= \frac{1}{1/R+j(\omega C-1/(\omega L))}-\frac{j}{\omega C_{\mathrm{match}}}.
\end{aligned}
$$

The trial capacitor need not be known. Internally the solver searches its
normalized reactance $u = X_{\mathrm{trial}}/Z_0$, which gives $R = \kappa Z_0(1+u^2)$.
$Q_0$ and the known $L$ or $C$ then determine the remaining component.
The condition $d|S_{11}|^2/d\omega = 0$ closes the equations. The code comments
derive this stationary-reflection condition from the denominator of $|S_{11}|^2$.
Only local minima with $R > Z_0$ are retained. The first retained solution is used.

Once R, L, and C are inferred:

$$
\begin{aligned}
\omega_0 &= \frac{1}{\sqrt{LC}}, & a &= \frac{\sqrt{R/Z_0-1}}{2RC}, \\
\omega_{\mathrm{crit}} &= \sqrt{\omega_0^2+a^2}-a, &
C_{\mathrm{match,crit}} &= \frac{1}{\omega_{\mathrm{crit}}\sqrt{Z_0(R-Z_0)}}.
\end{aligned}
$$

The implementation evaluates $\omega_{\mathrm{crit}}$ in an algebraically equivalent form
that avoids subtracting nearly equal numbers.

## Assumptions and interpretation

The circuit calculation uses $\omega_L$ as the dip angular frequency.
Q-circle $Q_0$ is interpreted as $R\sqrt{C/L}$, and its $\kappa$ as $R G_e$ at $f_L$.
These are model assumptions, not exact identities for an arbitrary measured
network. In particular, a narrow loaded resonance does not by itself make the
bare and loaded resonances equal or make these mappings exact.

The circuit equations retain the full finite-$Z_0$ conductance and the frequency
shift. They do **not** assume $\omega Z_0 C_{\mathrm{match}} \ll 1$ or $\omega_L = \omega_0$.
$R$, $L$, and $C$ are treated as frequency-independent and unchanged after replacing
$C_{\mathrm{match}}$. Loss in the coupling capacitor and extra parasitic elements are omitted.

Convergence alone does not establish model validity.
Use calibrated data with the reference plane at the circuit; this script does
not fit cable delay or de-embed a feed line. A second measurement port must
have negligible loading, or its loading must be understood as part of the
effective loss: S11-only extraction cannot separate it from internal loss.

## Reference calculation and tests

The earlier Assembly08 results below provide a reference for the capacitor
calculation with L = 1.45 uH. The measurement is not bundled, so these fit
values have not been rechecked with the current single-fit window selection.

| Quantity | Result |
| --- | ---: |
| $Q_L$ | 279.617 |
| $Q_0$ | 563.435 |
| $\kappa$ | 1.015025 |
| Fitted $f_L$ | 30.504131 MHz |
| Inferred R | 164.828 kohm |
| Inferred C | 16.943154 pF |
| Critical $C_{\mathrm{match}}$ | **1.817028 pF** |
| Critical frequency | 30.515746 MHz |

The tests check the capacitor calculation for both known-L and known-C inputs
and the reference capacitor value above. To run them:

```bash
python -m unittest -v
```

Reference: [scikit-rf Qfactor documentation](https://scikit-rf.readthedocs.io/en/latest/api/qfactor.html).
