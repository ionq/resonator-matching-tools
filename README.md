# Resonator matching tools

Two scripts support either circuit, selected with **exactly one** of
`-parallel` or `-series`:

| Script | Purpose |
| --- | --- |
| `resonator.py` | Infer the current and critical matching capacitors from a measurement |
| `estimate_coupling.py` | Predict coupling and S11 for a user-specified matching capacitor |

| Flag | Resonator | Matching capacitor |
| --- | --- | --- |
| `-parallel` | Parallel RLC | In series with the resonator |
| `-series` | Series RLC | Across the input, in parallel with the entire RLC branch |

Both use a fixed 50-ohm port. Supply a cold Touchstone measurement and either
resonator inductance **L** or capacitance **C**. The resonator capacitance is
separate from the matching capacitor $C_{\mathrm{match}}$.

## Install and run

Requires Python 3.10 or newer. From this folder:

```bash
python -m pip install -r requirements.txt
```

Place `.s2p` files in `s2p/` and pass just the filename. Explicit paths and
`.s1p` files also work. Measurements and generated fit PDFs are ignored by Git.

```bash
python resonator.py "measurement.s2p" -parallel --L-uH 1.45
python resonator.py "measurement.s2p" -series --L-uH 1.00
python resonator.py "measurement.s2p" -series --C-pF 25.0
```

Use `--C-pF` instead of `--L-uH` when C is known. Add `--json result.json`
to either script to save full-precision results. Component inputs must be
finite and positive. The former `parallel_resonator.py` and
`series_resonator.py` commands are replaced by `resonator.py` with the
corresponding circuit flag; there is no default circuit.

### Coupling for a user-specified matching capacitor

```bash
python estimate_coupling.py "Assembly09-256D-TV2A-trap_262_second_L_196nH.s2p" -parallel --L-uH 0.196 --C-match-pF 11.5
python estimate_coupling.py "measurement.s2p" -series --C-pF 25.0 --C-match-pF 2000 --json result.json
```

The circuit flag describes both the measured setup and the circuit being
predicted. The script infers R, L, C and the measured setup's matching
capacitor using the same calculation as `resonator.py`. It then holds R, L, C
fixed and predicts the response with the **user-specified** `--C-match-pF`.
This value need not equal the capacitor inferred from the measurement.

For parallel RLC, solve zero total susceptance:

$$
\omega C-\frac{1}{\omega L}
+\frac{\omega C_{\mathrm{match}}}{1+(\omega Z_0C_{\mathrm{match}})^2}=0,
\qquad
\kappa=\frac{RZ_0}{Z_0^2+1/(\omega C_{\mathrm{match}})^2}.
$$

For series RLC, solve zero total reactance:

$$
\omega L-\frac{1}{\omega C}
-\frac{\omega Z_0^2C_{\mathrm{match}}}{1+(\omega Z_0C_{\mathrm{match}})^2}=0,
\qquad
\kappa=\frac{Z_0}{R[1+(\omega Z_0C_{\mathrm{match}})^2]}.
$$

At these loaded resonances, $|S_{11}|=|1-\kappa|/(1+\kappa)$.
The frequencies can differ from the exact reflection minima because external
loading varies with frequency. Predictions are evaluated at the **new loaded
resonance**, not at the original measured frequency.

For parallel RLC with R = 1856 ohms, L = 0.196 uH, C = 124.85 pF and
C_match = 11.5 pF, the prediction is 30.803 MHz, kappa = 0.454 and
S11 = -8.51 dB. Running from a measurement uses full-precision inferred
components, so rounded report values may give slightly different results.

## Fit and plots

Both scripts use `resonance_fit.py`. It extracts S11, finds the deepest dip,
and estimates its linewidth from the half-depth crossings of $|S_{11}|^2$,
using the maximum measured power as the baseline. It crops to the dip center
plus or minus that linewidth and fits **once** using scikit-rf's reflection
Qfactor with NLQFIT6.

The sweep should resolve an isolated dip with an approximately flat baseline
and both half-depth crossings. Data must already use a 50-ohm reference
impedance; no renormalization is applied. Only S11 is fitted, even for S2P files.

Every run displays measured points and the fitted response in S11 log magnitude
and on a Smith chart, including the full Q circle. The figure is saved as
`<measurement_stem>_fit.pdf` beside the measurement. Rerunning either script on
the same file replaces that PDF. Plot titles show f_L to 3 decimals and Q_L to 1.
These plots describe the measured setup, not the user-specified capacitor's
predicted response. The two derivation PDFs below are separate from fit PDFs.

## Circuit inference

`resonator.py` infers R and the missing L or C from $Q_0$,
$\kappa=Q_0/Q_L-1$, and the fitted frequency $\omega_L$. It solves
$d|S_{11}|^2/d\omega=0$ for the current matching capacitor, retaining the first
matchable local minimum. Then it holds R, L, C fixed and solves
$Z_{\mathrm{in}}=50+j0\,\Omega$ for the critical capacitor and frequency.

| Relation | Parallel resonator | Series resonator |
| --- | --- | --- |
| Unloaded Q | $Q_0=R\sqrt{C/L}$ | $Q_0=\sqrt{L/C}/R$ |
| Coupling mapping | $\kappa=R G_e$ | $\kappa=R_e/R$ |
| Matchable resistance | $R>Z_0$ | $0<R<Z_0$ |
| Loaded resonance relative to bare resonance | Below | Above |

The Q-to-circuit mappings are approximate model assumptions. Both scripts
inherit the matchable-resistance restrictions. Components are treated as
frequency-independent; matching-capacitor loss and extra parasitics are
omitted. Use calibrated data at the circuit reference plane. Any loading from
a second port is included in the inferred loss.

Derivations for both circuit types:

- Matching: [LaTeX](docs/resonator.tex) / [PDF](docs/resonator.pdf)
- Coupling: [LaTeX](docs/estimate_coupling.tex) / [PDF](docs/estimate_coupling.pdf)

## Output

Both scripts print the selected `circuit`, the fit results, inferred RLC,
`C_match_current_pF`, `C_match_critical_pF`, `f_0_MHz` and `f_critical_MHz`.
Console precision is 1 decimal for Qs, 3 for coupling, frequencies and L,
and 2 for capacitances. R uses 0 decimals for parallel and 3 for series.
`Z0_ohm`, `omega_L`, and `critical_S11_abs` are hidden from the console but
retained in JSON.

`resonator.py` also prints a separate rough critical-capacitor estimate that
ignores frequency shifts. It uses fitted $\omega_L$ as both bare and critical
frequency, and infers R from $Q_0$ and the known L or C. It does not use kappa
or perform another fit. This comparison is printed to two decimals and is not
included in JSON.

`estimate_coupling.py` adds a user-specified-capacitor block with
`C_match_new_pF`, `f_res_new_MHz`, `kappa_new`, `S11_new_dB`, and
`reflected_power_new_pct`. S11 in dB is negative; positive return loss
(`return_loss_new_dB`) is included **only in JSON**. The `_new` suffix separates
these predictions from the original fit results. Infinite perfect-match dB
values are stored as `null` in this script's JSON.

## Tests

```bash
python -m unittest discover -v
```

Tests cover both circuits, both known-component paths, current and critical
capacitor recovery, coupling predictions against full circuit reflection,
critical coupling, input flags, single-fit execution, fit PDFs, JSON output,
console precision and rough estimates. The parallel solver retains its
reference result of 1.817028 pF for $Q_0=563.43535$, $\kappa=1.0150253$,
$f_L=30.5041308$ MHz, and $L=1.45$ uH.

Reference: [scikit-rf Qfactor documentation](https://scikit-rf.readthedocs.io/en/latest/api/qfactor.html).
