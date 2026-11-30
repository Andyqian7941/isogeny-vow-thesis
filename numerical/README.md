# Reproduce the SQIsign comparison

From this directory, run:

```sh
g++ -O3 -std=c++17 indexed_vow_dp.cpp -o dp
./dp 64 1048576 > reproduced_vow.csv
diff -u sqisign_vow.csv reproduced_vow.csv
```

Use the optimistic `coarse`, `batched_indexed` and `full_list` rows for the three DP columns. The batched indexed search includes an unbatched indexed fallback. The three DP methods use nearest rounding and the same degree DP, success proxy and cutoff range. The estimator uses nominal budgets of 80, 120 and 160 log2 entries, converted to bits using twice the characteristic bit length per entry. The work columns are modeled log2 gate counts. The vOW estimates assume aggregate cost averaging and use the optimistic smooth-degree sum. The category V vOW candidate reaches the largest prime in the search.

The `extrapolated,hypersolver` rows use the 3.67 √p field-multiplication estimate reported by Mamah (ePrint 2026/1821, Section 5.2), with the common conversion of 2^15.88 gates per multiplication. The DP memory budget and search fields do not apply to these rows.

The previous illustrative grids and balanced-factorization sampling remain available at commit `b9bb7f5`.
