# Indexed smooth cyclic isogeny evaluation: thesis reproducibility

Python 3 with NumPy, SciPy, SymPy and pandas:

```sh
python -m pip install -r requirements.txt
python unified_experiment/run_experiment.py
python averaged_vow_estimates.py
python full_list_estimates.py
```

## Current experiment (Section 4.3)

The unified cost-averaging experiment uses 432 function versions: three configurations, three starting curves each, two distinguished-point policies, and 24 versions per curve and policy. It replaces the earlier five-configuration experiment.

| p | X | b | N | Qualifying pairs per curve | Prefix R | Randomized R |
|---:|---:|---:|---:|---:|---:|---:|
| 10007 | 32 | 3 | 266 | 84–220 | 1.12222 | 0.99818 |
| 100003 | 40 | 5 | 596 | 64–146 | 1.09653 | 0.99627 |
| 1000000007 | 48 | 7 | 1020 | 0–9 | 1.08810 | 1.00626 |

The command regenerates observations.csv, summary.csv and by_curve.csv in unified_experiment/. See [the experiment documentation](unified_experiment/README.md) for the methodology and limitations. The previous local reproduction took about 7–9 seconds; timings vary by hardware.

## Numerical estimates

The first numerical script was reconstructed from Section 5 and checked against the manuscript's tables (three decimal places). Both numerical scripts report heuristic work proxies, not calibrated security estimates.

## Historical experiments

The root-level isogeny_average*.py scripts and fp2_roots* files are retained for provenance and are not needed to reproduce the current manuscript's experiment. Optional Linux native acceleration for the legacy scripts:

```sh
g++ -O3 -shared -fPIC fp2_roots_native.cpp -o fp2_roots_native.so
python isogeny_average_scaled.py --output reproduced_legacy.csv
```

Without the shared library, the legacy solver uses the Python fallback. Native binary is not included. Historical observations are in the earlier thesis reproducibility ZIP. No license is assigned by this package.
