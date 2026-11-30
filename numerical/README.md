# Reproduce the SQIsign comparison

From this directory, run:

```sh
g++ -O3 -std=c++17 indexed_vow_dp.cpp -o dp
./dp 64 1048576 nearest > reproduced_vow.csv
diff -u sqisign_vow.csv reproduced_vow.csv
```

For the vOW column, use the rows marked `optimistic,batched_indexed`. Use the optimistic full_list rows for full-list enumeration. Both baselines and batched indexed vOW use the same degree DP, success proxy and cutoff range. The estimator uses nominal budgets of 80, 120 and 160 log2 entries, converted to bits using twice the characteristic bit length per entry. The work columns are modeled log2 gate counts. The vOW estimates assume aggregate cost averaging and use the optimistic smooth-degree sum. The category V vOW candidate reaches the largest prime in the search.

The previous illustrative grids and balanced-factorization sampling remain available at commit `b9bb7f5`.
