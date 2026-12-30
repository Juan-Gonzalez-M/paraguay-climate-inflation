# Reproduction in detail

Moved from the README in December 2026, text unchanged. Paths are given from the root of the repository.

```bash
python3 src/download_fred.py   # the two FRED series are not redistributed: fetch (or verify) them, see below
./run_all.sh            # regenerates everything from data/derived/ into results/_runs/<stamp>/ and checks it
./run_all.sh --paper    # after a PASS, also rebuilds the working paper and the slides
paper/build.sh          # only rebuilds the working paper and the slides from the versioned results/tables/
```

`run_all.sh` checks the inputs against `data/derived/MANIFEST.csv`, runs the R forecasting chain, the Python
recalibration, bounds (E01), WIS decomposition (E02) and local projections, the additional robustness
blocks (R1–R5), and ends with `src/check_outputs.py`, which compares the SHA-256 of every regenerated output
listed in the manifests (`results/tables/MANIFEST.csv`, `results/robustness/*/MANIFEST*.csv` and the five
extracts in `results/`) with the versioned file and exits with 1 on any difference. CSV files must be byte
identical; JSON run records, which carry run times, are compared after a fixed normalisation (run times,
memory use, run folder names and the interpreter build string are dropped; see the docstring of
`src/check_outputs.py`) and reported as `PASS_NORMALISED`. It takes about 6–7 minutes on an Apple M-series
laptop. It needs no files outside the repository, but it does need the two FRED series (IMF food and all-commodities
price indices), which are not redistributed: `src/download_fred.py` fetches them into `data/fred/` (network access,
and only if the vintage is the recorded one: FRED revises its series in place, see `DATA_SOURCES.md`, section 6) or
verifies copies you already have, and `src/restore_series.py` (called by `run_all.sh`) rebuilds
`data/derived/series_mensual.csv` from them and the tracked `series_mensual_sin_fred.csv`, checking the SHA-256 of the
result. **Without the recorded copies, `run_all.sh` cannot re-estimate anything** (the food index is a predictor in
every model): it checks the other inputs and every versioned result against the SHA-256 in its manifest, regenerates
nothing, and ends with exit status 2 (partial verification: the five CSV extracts directly under `results/` have no recorded hash and are listed as NOT_CHECKED, as are the two robustness panels that carry the FRED series); `--offline` skips the download attempt. `paper/build.sh` reads
`results/tables/` (checked against its manifest) and the inflation-target start month `TargetStart` from
`src/preparar.R`, never the untracked `results/_runs/`, so the working paper and the
slides build from a clean clone; `--paper` calls it only after the check has shown that the regenerated
tables are identical to the versioned ones.

**Requirements.** R with `quantreg`; R package `SPEI` (1.8.1) for the SPEI6 robustness step; Python 3 with numpy, pandas, scipy and matplotlib (figures only);
for the paper, latexmk and a TeX distribution with Beamer.

**Environment used for the release** (`results/ENTORNO.txt`): R 4.5.1 with `quantreg` 6.1; Python 3.9.6 with
numpy 2.0.2, pandas 2.3.3 and scipy 1.13.1. The simultaneous bands of the local projections use 100,000
Monte Carlo draws with a fixed seed; another numpy version may move their endpoints in the third decimal.
Single-threaded BLAS is enforced by the scripts.

**Known difference on newer macOS.** On macOS, this numpy uses the system's linear algebra library. The last full run with
every file identical dates from 13 December 2026. Repeated on macOS 27.3.1 with the same code, data and package versions,
`run_all.sh` reports 12 differences in 161 checks and exits with 1, so `--paper` does not reach the build; use
`paper/build.sh` on its own. All 12 come from the local projections and robustness block R5: compared
value by value, every CSV file agrees to within 1e-12, and one run record differs in the hashes of those files. The numbers generated for the working paper and the slides
are identical with either set of tables. The recorded output hashes were not changed.
