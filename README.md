# Indexed smooth cyclic isogeny evaluation: thesis reproducibility

Python 3 with NumPy, SciPy and SymPy:

```sh
python -m pip install -r requirements.txt
python averaged_vow_estimates.py
python full_list_estimates.py
```

The first numerical script was reconstructed from Section 5 and checked against the manuscript's tables (three decimal places). Both numerical scripts report heuristic work proxies, not calibrated security estimates.

For the current experiments (the five configurations in Table 1):

```sh
python isogeny_average_scaled.py --output reproduced.csv
```

Optional Linux native acceleration:

```sh
g++ -O3 -shared -fPIC fp2_roots_native.cpp -o fp2_roots_native.so
python isogeny_average_scaled.py --config 1000000000039,8192,512 --output largest.csv
```

Without the shared library, the solver uses the Python fallback. Native binary is not included.

- `isogeny_average_scaled.py`: current experiment.
- `fp2_roots.py`, `fp2_roots_fast.py`, `fp2_roots_native.cpp`: root solver and optional acceleration.
- `isogeny_average.py`, `isogeny_average_control.py`, `isogeny_average_large.py`, `isogeny_average_extended.py`: earlier experiments retained for provenance. The first two now write their CSV outputs to the current directory rather than `/mnt/data`.
- The original observations supporting Table 1 (`isogeny_average_scaled.csv`) and historical CSVs are in the separate thesis reproducibility ZIP, not currently committed here. The commands above regenerate experimental observations.

Experiments use precomputed modular-polynomial endpoints and charged arithmetic proxies, not measured decoder runtime or a full Frobenius-claw attack. No license is assigned by this package.
