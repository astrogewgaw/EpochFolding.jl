# Test data

The tests fold a real millisecond pulsar, PSR J1643−1224 (P ≈ 4.62 ms), and
compare the result with PRESTO's `prepfold`.

| File | What it is |
|---|---|
| `J1643.dat` | Dedispersed (DM = 62) time series: 262 144 little-endian `Float32` samples, `dt` = 72 µs (≈ 18.9 s). |
| `J1643_reference.toml` | `prepfold`'s raw profiles and per-sub-integration statistics for `J1643.dat`, in drizzle and `-samples` mode, plus the exact fold parameters. |
| `make_reference.py` | Extracts `J1643_reference.toml` from the `.pfd` files. |

## Source

The time series is cut from `GBT_Lband_PSR.fil`, the sample observation that
accompanies Scott Ransom's
[PRESTO search tutorial](https://www.cv.nrao.edu/~sransom/PRESTO_search_tutorial.pdf).
It was observed with the Green Bank Telescope in January 2004 (MJD 53010) and is
publicly available at <http://www.cv.nrao.edu/~sransom/GBT_Lband_PSR.fil>.

SHA-256 checksums:

```
0ef6a018fc717bb21af368360a4c90f8e90cf9cc08705b728836c150047205e8  GBT_Lband_PSR.fil
13ef7da2b1dc4e7efe07fb57e8fe674d35987671571935f72a20cd7f0fe9da67  J1643.dat
```

## How it was made

This was done with PRESTO 6.3.3 (conda-forge package `presto-pulsar`). That
release's `src/fold.c` is identical to `master` as of November 2026.

```bash
# 1. Dedisperse without barycentring (DM from the tutorial).
prepdata -nobary -dm 62.0 -o Lband_DM62.00 GBT_Lband_PSR.fil

# 2. Keep the first 2^18 samples. This avoids the padding prepdata adds at the
#    end of the file. Write a matching .inf for J1643.dat: copy
#    Lband_DM62.00.inf, set the number of bins to 262144, set "Any breaks" to
#    0, and delete the on/off bin pair lines.
head -c $((262144 * 4)) Lband_DM62.00.dat > J1643.dat

# 3. Fold at a fixed period, without searching. The period is the best
#    topocentric period found by a searching prepfold run on J1643.dat. The
#    -fd and -phs values are arbitrary; they exercise the frequency-derivative
#    and phase-offset paths.
prepfold -noxwin -nosearch -n 64 -npart 16 -p 0.00462132 -fd 1e-8 -phs 0.25 \
         -o drizzle J1643.dat
prepfold -noxwin -nosearch -n 64 -npart 16 -p 0.00462132 -fd 1e-8 -phs 0.25 \
         -samples -o samples J1643.dat

# 4. Extract the reference values. The .pfd does not store -phs, so it is
#    passed explicitly.
python make_reference.py drizzle_4.62ms_Cand.pfd samples_4.62ms_Cand.pfd 0.25 \
       J1643_reference.toml
```

## What the test checks

For a single-channel `.dat` file, `prepfold` reads the data in blocks of 1024
samples (`SUBSBLOCKLEN`), with 16 blocks per sub-integration. It calls `fold()`
on each block with `tlo` set to the block's start time. The drizzle buffer
carries over between sub-integrations, while each sub-integration has its own
profile and statistics. `prepfold_like` in `runtests.jl` makes the same calls
through `fold!(Y, state, ...)`. The test compares every sub-integration's
profile and all seven `foldstats` fields.

In delta (`-samples`) mode, the profiles are identical. In drizzle mode, they
agree to about 1e−11 (relative). The remaining difference comes from PRESTO
computing sample times in double precision (see `BUGS.md`, #2).
