# Reproduce the SQIsign comparison

Install the Python requirements from the repository root. From this directory, run:

```sh
g++ -O3 -std=c++17 indexed_vow_dp.cpp -o dp
./dp 64 1048576 nearest > reproduced_vow.csv
python full_list_estimates.py > reproduced_full_list.csv
diff -u sqisign_vow.csv reproduced_vow.csv
diff -u sqisign_full_list.csv reproduced_full_list.csv
```

For the vOW column, use the rows marked `optimistic,batched_indexed`. The full-list CSV reports the minimum for each category over primes below 200. Both scripts use nominal budgets of 80, 120 and 160 log2 entries, converted to bits using twice the characteristic bit length per entry. The work columns are modeled log2 gate counts. The vOW estimates assume aggregate cost averaging and use the optimistic smooth-degree sum. Differences in cutoff ranges and degree models are part of the comparison. The category V vOW candidate reaches the largest prime in the search.

The previous illustrative grids and balanced-factorization sampling remain available at commit `b9bb7f5`.
