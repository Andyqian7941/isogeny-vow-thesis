# Indexed smooth cyclic isogeny evaluation: thesis reproducibility

The [thesis PDF](manuscript/thesis_indexed.pdf) and [LaTeX source](manuscript/thesis_indexed.tex) include the Section 4 corollary for adaptive calls without visit averaging. Its per-version bound uses fresh randomness for full root extraction. The corollary states the cohort condition needed for the per-budgeted-call estimate.

## Illustrative decoder comparison (Section 5)

From a clone with its Git history, run `python3 numerical/illustrative_table.py` to print the five LaTeX data rows of the illustrative comparison. The script reads the archived resolution-64 grid at commit `b9bb7f5`. The two grid points use different budgets and characteristics from the SQIsign table. Each point reports the optimized work under both degree proxies.

## Fixed-cohort cost calibration (Section 6)

Install SymPy from the repository requirements, then run:

```sh
python decoder_benchmark/run.py > reproduced_operations.csv
diff -u decoder_benchmark/operations.csv reproduced_operations.csv
```

The benchmark counts field additions (including subtractions), multiplications and inversions for batched indexed decoding over characteristic 10007 at degrees 2 and 3. It charges each operation once and excludes coefficient construction and tape generation. The proxy sums the indexed root cost and the specialization cost of each block, including incomplete blocks. The script fits one multiplier by geometric mean of observed-to-proxy ratios at 16 and 64 requests and evaluates it at 256.

## SQIsign comparison (Section 5)

The [numerical directory](numerical/) contains the batched indexed vOW and prescribed-degree full-list estimators used in the current SQIsign comparison, with reference outputs and reproduction commands.

No license is assigned by this package.
