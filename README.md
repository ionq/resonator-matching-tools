# Resonator matching tools

Estimate the current and critical matching capacitor for a resonator connected
to a fixed 50-ohm transmission line. Choose the script for your circuit:

| Script | Resonator | Matching capacitor |
| --- | --- | --- |
| `parallel_resonator.py` | Parallel RLC | In series with the resonator |
| `series_resonator.py` | Series RLC | Across the input, in parallel with the entire RLC branch |

Supply a cold Touchstone measurement and either the resonator inductance **L**
or capacitance **C**. The resonator capacitance is separate from the matching
capacitor $C_{\mathrm{match}}$.

## Install and run

Requires Python 3.10 or newer. From this folder:

```bash
python -m pip install -r requirements.txt
```

Place `.s2p` files in `s2p/` and pass just the filename. Explicit paths and
`.s1p` files also work. Measurements and generated fit PDFs are ignored by Git;
only the folder placeholder is tracked.

```bash
python parallel_resonator.py "measurement.s2p" --L-uH 1.45
python series_resonator.py "measurement.s2p" --L-uH 1.00
```

For either script, supply `--C-pF` instead of `--L-uH` when C is known:

```bash
python series_resonator.py "measurement.s2p" --C-pF 25.0
```

Add `--json result.json` to save the full-precision results. The former
`critical_capacitor.py` entry point is now `parallel_resonator.py`.

## Fit and plots

Both scripts use `resonance_fit.py`. It extracts S11, finds the deepest dip,
and estimates its linewidth from the half-depth crossings of $|S_{11}|^2$,
using the maximum measured power as the baseline. It crops to the dip center
plus or minus that linewidth, approximately
$f_{\mathrm{est}}\pm f_{\mathrm{est}}/Q_{L,\mathrm{est}}$, and fits **once**
using scikit-rf's reflection Qfactor with NLQFIT6.

The sweep should resolve an isolated dip with an approximately flat baseline
and both half-depth crossings. Data must already use a 50-ohm reference
impedance; no renormalization is applied. Only S11 is fitted, even for S2P files.

Every run displays measured points and the fitted response in S11 log magnitude
and on a Smith chart, including the full Q circle. The figure is saved as
`<measurement_stem>_fit.pdf` beside the measurement. Rerunning either script on
the same file replaces that PDF. Plot titles show f_L to 3 decimals and Q_L to 1.

## Circuit calculations

Each script infers R and the missing L or C from $Q_0$, $\kappa=Q_0/Q_L-1$,
and the dip frequency $\omega_L$. It solves the stationary-reflection condition
$d|S_{11}|^2/d\omega=0$ for the current matching capacitor, retaining the first
matchable local minimum. Then it holds R, L, and C fixed and solves
$Z_{\mathrm{in}}=50+j0\,\Omega$ for the critical capacitor and frequency.

| Relation | Parallel resonator | Series resonator |
| --- | --- | --- |
| Unloaded Q | $Q_0=R\sqrt{C/L}$ | $Q_0=\sqrt{L/C}/R$ |
| External loading | $G_e=Z_0/[Z_0^2+(1/(\omega_L C_{\mathrm{match}}))^2]$ | $R_e=Z_0/[1+(\omega_L Z_0 C_{\mathrm{match}})^2]$ |
| Coupling mapping | $\kappa=R G_e$ | $\kappa=R_e/R$ |
| Matchable resistance | $R>Z_0$ | $0<R<Z_0$ |
| Critical frequency relative to bare resonance | Below | Above |

The Q-to-circuit mappings are model assumptions. The circuits retain the full
external loading and coupling-induced frequency shift. Components are treated
as frequency-independent; matching-capacitor loss and extra parasitics are
omitted. Use calibrated data at the circuit reference plane. Any loading from
a second port is included in the inferred loss.

Short derivations:

- Parallel: [LaTeX](docs/parallel_resonator.tex) / [PDF](docs/parallel_resonator.pdf)
- Series: [LaTeX](docs/series_resonator.tex) / [PDF](docs/series_resonator.pdf)

## Output

Both scripts print `C_match_current_pF` and `C_match_critical_pF`, along with
the fit results and inferred circuit components. Console precision is 1 decimal
for the Qs, 3 for kappa, all frequencies and L, and 2 for all capacitances.
R uses 0 decimals for the parallel circuit and 3 for the series circuit.
`f_0_MHz` and `f_critical_MHz` are printed to 3 decimal places.
`Z0_ohm`, `omega_L`, and `critical_S11_abs` are
hidden from the console but retained in the results and optional JSON.

Below the main console results, both scripts print a separate rough estimate
of `C_match_critical_pF`, using the fitted $\omega_L$ for both the bare and
critical-match frequencies. With L supplied, the estimated resistance is
$R=\omega_L L/Q_0$ for series and $R=Q_0\omega_L L$ for parallel.
With C supplied, it is $R=1/(\omega_L C Q_0)$ for series and
$R=Q_0/(\omega_L C)$ for parallel. Each script then substitutes that resistance
and $\omega_L$ into its critical-capacitor formula. This comparison is printed
to two decimals and is not included in JSON. It uses the fitted unloaded $Q_0$
and supplied L or C, independently of the main inferred R; it does not use
kappa or perform another fit.

## Tests

```bash
python -m unittest discover -v
```

Tests recover known components and current capacitors for both circuits with
either L or C supplied, verify critical matching, and exercise both complete
workflows with synthetic S2P data. They also check single-fit execution, PDF
export, JSON output, console precision, and rough estimates for either known
component. The parallel solver retains its
reference result of 1.817028 pF for $Q_0=563.43535$, $\kappa=1.0150253$,
$f_L=30.5041308$ MHz, and $L=1.45$ uH.

Reference: [scikit-rf Qfactor documentation](https://scikit-rf.readthedocs.io/en/latest/api/qfactor.html).
