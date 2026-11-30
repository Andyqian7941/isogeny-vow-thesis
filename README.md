# Indexed smooth cyclic isogeny evaluation: thesis reproducibility

## Fixed-cohort decoder benchmark (Section 4.3)

Install SymPy from the repository requirements, then run:

```sh
python decoder_benchmark/run.py > reproduced_operations.csv
diff -u decoder_benchmark/operations.csv reproduced_operations.csv
```

The four variants combine individual Horner specialization or product/remainder-tree batching with full extraction or indexed selection. Each uses identical degree chains and digits over the supersingular start \(j=1728\) in characteristic 10007. The benchmark counts field operations by stage, excludes coefficient construction and tape generation, and checks endpoint agreement for the two specialization strategies within each root-ordering convention. It measures fixed cohorts. The earlier conventional vOW experiment is available separately in [unified_experiment](unified_experiment/).

## SQIsign comparison (Section 5)

The [numerical directory](numerical/) contains the batched indexed vOW and prescribed-degree full-list estimators used in the current SQIsign comparison, with reference outputs and reproduction commands.

No license is assigned by this package.
