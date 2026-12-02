# Test data

The tests fold a real millisecond pulsar, PSR J1643−1224 (P ≈ 4.62 ms), and
compare the result with PRESTO's `prepfold`.

| File | What it is |
|---|---|
| `J1643.dat` | Dedispersed (DM = 62) time series: 262 144 little-endian `Float32` samples, `dt` = 72 µs (≈ 18.9 s). |
| `J1643_reference.toml` | `prepfold`'s raw profiles and per-sub-integration statistics for `J1643.dat`, in drizzle and `-samples` mode, plus the exact fold parameters. |
| `make_reference.py` | Extracts `J1643_reference.toml` from the `.pfd` files. |
| `J1643_stats_reference.toml` | PRESTO's statistics: the significance of the summed J1643 profiles, `chi2_logp`, `chi2_sigma`, `equivalent_gaussian_sigma` and `DOF_corr` on a grid of values, and the H-test of a fixed set of phases. |
| `make_stats_reference.py` | Computes `J1643_stats_reference.toml` with PRESTO's Python package. |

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

# Statistics reference

`J1643_stats_reference.toml` was made from the same `.pfd` files, and the
`.bestprof` files that `prepfold` writes next to them, with PRESTO 6.3.3's
Python package. Its `src/characteristics.c` (`chi2_logp`, `chi2_sigma`,
`equivalent_gaussian_sigma` and `z2n`) is unchanged in PRESTO 6.4.0.

```bash
python make_stats_reference.py drizzle_4.62ms_Cand.pfd samples_4.62ms_Cand.pfd \
       J1643_stats_reference.toml
```

For each fold, it records:

- the effective degrees of freedom, reduced χ², log probability and
  significance of the summed profile, computed with PRESTO's C functions as
  `prepfold_plot.c` does, and the rounded values that `prepfold` printed in the
  `.bestprof` file. PRESTO's Python `pfd` class always applies the DOF
  correction, so it is only used as a cross-check of the drizzled fold;
- PRESTO's `z2n` of the summed profile for 1 to 8 harmonics. It is half of the
  Z²ₙ of Bachetti et al. (2021), which this package computes;
- for the drizzled fold only, the off-pulse reduced χ², averaged over 2000
  random trials (`estimate_offsignal_redchi2`).

The tests compare `combine`, `redchi`, `foldsigma` and `znbinned` with these
values. They agree to about 1e−11 in drizzle mode, as the profiles do, and to
rounding in `-samples` mode. The grid values agree to 1e−10; the remaining
difference is between GSL and SpecialFunctions.jl. The off-pulse estimate is
random. It agrees to 1%, and is checked to 5%.

The `.pfd` files regenerated with the commands above, using the minimal
`J1643.inf` in this directory, reproduce `J1643_reference.toml` exactly.

# PulsarX reference (TLSM folding)

The TLSM tests compare the same time series with PulsarX's `psrfold_tim`, in
its `--render` (TRLSM, Men et al. 2023) and `--presto` modes.

| File | What it is |
|---|---|
| `J1643.inf` | A minimal PRESTO `.inf` for `J1643.dat`, which `psrfold_tim` needs. The epoch is nominal (MJD 53010.0). The tests only use time relative to it, because the fold uses `--pepoch` equal to the epoch. |
| `J1643_pulsarx_reference.toml` | The stored profiles from both archives (`DATA * DAT_SCL + DAT_OFFS`), with the fold parameters. |
| `make_pulsarx_reference.py` | Extracts `J1643_pulsarx_reference.toml` from the `.ar` files. Needs `astropy`. |

## How it was made

PulsarX `0ec4cb93d4adc03ae129a321e9e24bdc28cb29c4` was built against XLibs
`2d4e928cf966d879d2276c073b111e58c63ae162`, PlotX
`4380dbbec91d5bed8a209da88ca4a22f9b1fddb3` and erfa (`master`), all with GCC 16.
The build used the stock configure flags (`-O3 -mavx2 -mfma -fopenmp`), except
`-std=c++17` instead of `-std=c++11`, which current Boost requires.

```bash
for mode in render presto; do
    psrfold_tim --$mode --nosearch --noplot \
        --template PulsarX/include/template/meerkat_fold.template \
        -b 64 --nbinplan 0.0001 64 --f0 216.38839119558915 --f1 0 \
        --pepoch 53010 -L 2 --blocksize 1 -o $mode J1643.dat
done
python make_pulsarx_reference.py render_*.ar presto_*.ar 216.38839119558915 1 2 \
       J1643_pulsarx_reference.toml
```

`--f0` is the same frequency as in the prepfold reference. With `--f1 0`,
PulsarX's phase is exact even though it recomputes it only every 1024 samples
and holds the frequency fixed in between.

## What the test checks

`pulsarx_like` in `runtests.jl` reproduces everything `psrfold_tim` does between
reading the `.dat` file and writing the archive:

1. It reads blocks of `ceil(1 s / dt) = 13889` samples, with 2 blocks per
   sub-integration. That gives 9 sub-integrations; the trailing partial block
   is dropped.
2. It standardises each block in `Float32` with that block's mean and rms
   (`DataBuffer::get_mean_rms` and `Equalize::filter`).
3. It folds with `tlsm!` and solves with `tlsmprofile` (`--render`), or keeps
   `Wᵀx` (`--presto`).
4. It applies `GridSearch::normalize`: subtract the mean of the half-profile
   window with the smallest sum, then divide by the accumulated noise rms.
   PulsarX's DM, frequency and delay corrections do nothing with `--nosearch`
   on a single channel.

Both modes agree with PulsarX to about 4e−5 (relative to the peak). That is
about one Int16 quantisation step of the stored profiles (1/32767). PulsarX
also works in `Float32` throughout. For comparison, the `--render` and
`--presto` profiles differ from each other by about 6e−2.

# Search reference

The test of `ppdotsearch` compares its best trial with `prepfold`'s own P–Ṗ
search of the same data. The fold of step 3 above, without `-nosearch`:

```bash
prepfold -noxwin -n 64 -npart 16 -p 0.00462132 -fd 1e-8 -phs 0.25 -o srch J1643.dat
```

searches 257 periods and 257 p-dots, and writes `P_topo = 4.62139072066388` ms
and `P'_topo = -2.13565985424e-13` to its `.bestprof` file. `searchgrid` gives
the same grid, and the best trial of `ppdotsearch` matches both values.
