# Detailed results, provenance and independent replication

Moved from the README in December 2026, text unchanged. Paths are given from the root of the repository.

## Detailed results

The detailed numbers behind the main findings are in the tables of the working paper; one count stated in its text is not tabulated:

- Headline: all 96 differences of the two climate models from the baseline are unfavorable (both
  climate models, 12 horizons, two windows, with and without recalibration; the differences are listed in the
  appendix tables of the working paper).

## Provenance and parity

The code is a port of a research project in the author's archive. The numerical logic is the
original one; path and scope changes are marked `# PORT:` in the code. Every central result (panel, quantile
forecasts, cal60 metrics, E01, E02, local-projection curves) was reproduced **byte for byte** against the
archived run (`results/PARITY.json`, with negative controls). `src/run_parity.sh` repeats that comparison but
needs the archive, which is not distributed; `run_all.sh` is the public entry point. That parity record
predates the withdrawal of the BCP's Cuadro 49 (world prices without a source note; see `DATA_SOURCES.md`
§1): since then the panel has six fewer columns (five Cuadro 49 series and transformed Brent), every other
cell is identical, and no reported number or result table changed. As a consequence, `src/run_parity.sh` no
longer reports panel equality (stage T-0) against the archive; the downstream comparisons are unaffected.

## Independent replication

The central results were independently replicated outside this repository, and the replication record does
not travel with it, so the replication cannot be audited from here. A separate implementation in Python, written from the
public derived data and a written definition of the design, without access to this code or its results,
recomputed the recalibrated mean WIS at h = 12 and its expanding- and rolling-window differences, the h = 4
dryness coefficient for fruit and vegetables (exact to six decimals) and the sample sizes (138 forecast
origins; 374 months), all within tolerances fixed before the comparison. The replication record
(definitions, input hashes, tolerances and report) is kept in the author's research archive, not in this
repository. The central
new results of v1.1.0 were replicated in the same way, from the published forecasts and quantiles: at h = 12
in the expanding window, the common origins and events (138; 19), the mean Brier scores of the baseline and
ENSO+climate logits and the identified Brier bounds of the baseline quantiles all agree with the reported
values to within 1e-8 (tolerance fixed before the comparison: 1e-6).
