# Indexed smooth cyclic isogeny evaluation: thesis reproducibility

Install the Python dependencies and run the Section 4.3 experiment from the repository root.

```sh
python -m pip install -r requirements.txt
python unified_experiment/run_experiment.py
```

## Current experiment (Section 4.3)

The unified cost-averaging experiment uses 432 function versions: three configurations, three starting curves each, two distinguished-point policies, and 24 versions per curve and policy.

| p | X | b | N | Qualifying pairs per curve | Prefix R | Randomized R |
|---:|---:|---:|---:|---:|---:|---:|
| 10007 | 32 | 3 | 266 | 84–220 | 1.12222 | 0.99818 |
| 100003 | 40 | 5 | 596 | 64–146 | 1.09653 | 0.99627 |
| 1000000007 | 48 | 7 | 1020 | 0–9 | 1.08810 | 1.00626 |

The command regenerates observations.csv, summary.csv and by_curve.csv in unified_experiment/. See [the experiment documentation](unified_experiment/README.md) for the methodology and limitations. The previous local reproduction took about 7–9 seconds; timings vary by hardware.

## Numerical study (Section 5 and Appendix A)

The [numerical directory](numerical/) contains the C++17 discrete cutoff search, the Python balanced-factorization sampler, and their reference results. The search compares five arithmetic cost models at 15 memory budgets. The reported work values are base-two logarithms of model estimates. See the [reproduction commands](numerical/README.md).

No license is assigned by this package.
