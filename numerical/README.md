# Reproduce the indexed thesis estimates

Run these commands from the numerical directory after installing the repository's Python requirements. The C++ program uses GCC with libstdc++.

## Cutoff search

```sh
mkdir -p reproduced
g++ -O3 -std=c++17 indexed_vow_dp.cpp -o reproduced/dp
for h in 64 32; do
    reproduced/dp "$h" 1048576 nearest > "reproduced/indexed_vow_dp${h}.csv"
    diff -u "indexed_vow_dp${h}.csv" "reproduced/indexed_vow_dp${h}.csv"
done
```

The manuscript selects candidates using resolution 64 and checks sensitivity at 32. Each CSV includes both degree proxies and all five decoder models. A zero log-width denotes the unbatched fallback.

## Balanced-factorization samples

The two sample directories use different seed conventions. To regenerate their transcripts from the selected cutoffs, run the following shell loop. Each filename encodes the bit length and prime cutoff.

```sh
for group in indexed_samples discrete_dp_samples; do
    mkdir -p "reproduced/$group"
    for path in "$group"/sample_*.txt; do
        name=${path##*/}
        pair=${name#sample_}
        L=${pair%%_*}
        b=${pair#*_}
        b=${b%.txt}
        case "$group" in
            indexed_samples) seed=$((20261129 + L + b)) ;;
            discrete_dp_samples) seed=$((20261201 + b)) ;;
        esac
        python estimate_balanced_density.py "$L" "$b" --samples 100000 --seed "$seed" > "reproduced/$path"
    done
done
```

`indexed_sampled_results.csv` gives the work intervals for the selected indexed candidates in Section 5. `discrete_dp_sampled_results.csv` contains the full-root comparison. For a sampled candidate, add the original DP log2P to its log2work, then subtract the updated log2 probability. The latter equals the smaller of zero and `log2W + (log2(12) - L)/2 + log2(ratio)`. Use the upper partition ratio for the lower work bound and the lower ratio for the upper work bound. The transcripts print rounded values. The thesis handles cutoff 2 directly and cutoff 3 by exact enumeration.
