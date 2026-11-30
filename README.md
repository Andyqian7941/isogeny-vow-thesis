# Indexed smooth cyclic isogeny evaluation: thesis reproducibility

## Fixed-cohort decoder benchmark (Section 4.3)

Install SymPy from the repository requirements, then run:

```sh
python decoder_benchmark/run.py > reproduced_operations.csv
diff -u decoder_benchmark/operations.csv reproduced_operations.csv
```

The benchmark counts field additions (including subtractions), multiplications and inversions for batched indexed decoding over characteristic 10007 at degrees 2 and 3. It charges each operation once and excludes coefficient construction and tape generation. The proxy sums the indexed root cost and the specialization cost of each block, including incomplete blocks. The script fits one multiplier by geometric mean of observed-to-proxy ratios at 16 and 64 requests and evaluates it at 256. The earlier conventional vOW study is in [unified_experiment](unified_experiment/).

## SQIsign comparison (Section 5)

The [numerical directory](numerical/) contains the batched indexed vOW and prescribed-degree full-list estimators used in the current SQIsign comparison, with reference outputs and reproduction commands.

No license is assigned by this package.
