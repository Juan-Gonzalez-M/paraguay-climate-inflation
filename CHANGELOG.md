# Changelog

## Unreleased

- `config/sources.csv` added: the inputs of `data/` with origin, access and SHA-256, taken from the existing manifest,
  `config/fred_sources.csv` and `DATA_SOURCES.md`. No script reads it.
- Repository layout only: `code/` is now `src/` and `run_parity.sh` moved into it; the script paths and hashes in the
  robustness manifests were updated to match. No number, text of the paper or method changes. Earlier entries, the run
  records (`ejecucion.json`) and `V11_RESUMEN.json` keep the old `code/` paths.

## v1.2.0 (2026-12-23)

- A shorter working paper and shorter slides replace the long versions under the same file names (`paper/note.pdf`,
  `slides/slides.pdf`; the previous ones are in the Git history). The text runs to 8 pages, cover included, and the
  detail moves to the appendix; the slides go from 28 to 14 PDF pages.
- Two statements are more precise. The abstract and the introduction now say that the 96 headline comparisons refer to
  the two main climate models, not to every model with climate terms. The paper now says which forecasts are also
  reported after recalibration (headline inflation, and food for the parsimonious climate models) instead of "every
  forecast".
- Some sentences claim less. The paper says that there is "no convincing evidence" of an improvement, as its conclusion
  does, where the abstract, the introduction and two later passages said that there was none; the first numbered slide
  now says the same. Two table labels say that the windows left out are those that overlap 2020–22. The slides say which
  2020–22 observations are left out of the dryness estimate and give both values, that the logits fall inside the range
  on the full common sample, and that the six-month result in the rolling window is descriptive and holds with the main
  penalty. The README also says which 2020–22 observations are left out, that this raises the four-month
  coefficient, and that the logit result is for the full common sample.
- Two terms are corrected in the text: recalibration narrows the intervals (it said "lowers"), and a higher log score
  is marked as worse. The slides say to which forecasts the count of high-inflation cases refers.
- The dot plot of twelve-month scores is no longer in the paper; the README keeps it.
- README: section headings follow a common template, and the section on the use of AI tools is reworded.
- README: a note on a known difference. On macOS 27.3.1, 12 of the 161 checks of `run_all.sh` fail the byte comparison
  (local projections and robustness block R5) by less than 1e-12; no reported number changes.
- No estimate, result table, generated number (`paper/numbers.tex`), figure file, data file or analysis script changed.

## v1.1.9 (2026-12-13)

- The two FRED series (IMF food and all-commodities price indices, PFOODINDEXM and PALLFNFINDEXM) are no longer
  redistributed. `data/derived/series_mensual.csv` is replaced by `series_mensual_sin_fred.csv` (the same file
  without those 830 rows; the full file is generated and gitignored). `code/download_fred.py` fetches the series, or
  verifies copies you have, against the SHA-256 recorded in `config/fred_sources.csv`; `code/restore_series.py`
  rebuilds the full file and checks its SHA-256 against the one the results were computed from (unchanged).
  `run_all.sh` calls both; without the recorded FRED copies it checks the other inputs and the versioned results
  against their manifests, regenerates nothing and exits with status 2 (`code/check_outputs.py --shipped-only`;
  19 of 161 rows are listed as NOT_CHECKED, among them the five CSV extracts directly under `results/`, which have
  no recorded hash). Status 2 is reserved for that case: bad usage exits 64 and any other failure exits 1.
- Also removed from the versioned tree because they carried both series in full: the two `panel_mensual.csv` of
  `results/robustness/A/spei_prior/` (`panel/` and `panel_acotado/`; their hashes stay in
  `MANIFEST_SPEI_PRIOR.csv` and a full run regenerates and checks them).
- The recorded FRED copies were rebuilt from the values in the earlier releases, so their retrieval date remains
  unrecorded (`DATA_SOURCES.md`, section 6).
- No text, number, table, figure or claim of the working paper or the slides changed; every regenerated output is
  identical to the versioned one.

## v1.1.8 (2026-12-08)

- README only: the main findings open with a short statement of the question, the answer and why a
  well-measured negative answer is a result, followed by Figure 1 of the working paper as a PNG
  (`paper/figures/fig_wis_h12.png`, drawn by `paper/make_figures.py` after the PDF, which is unchanged; its
  SHA-256 is pinned and checked by `paper/build.sh`). The three detailed findings are unchanged; no text,
  number, table, figure or claim of the working paper or the slides changed.

## v1.1.7 (2026-12-04)

- Note only: references start on a new page and the appendix starts on the
  page after them; no text, number, table, figure or claim changed.

## v1.1.6 (2026-12-04)

- Presentation only: the abstract opens with the question of whether climate shocks raise the risk of high
  inflation, as chosen by the author.
- The slides close with a title slide carrying the thanks and the contact before the appendix; appendix slides
  are labelled A1 to A8 without an "Appendix:" prefix, body slides link to their appendix section with a
  discreet button, and each appendix section links back.
- No reported number, table, figure or claim changed.

## v1.1.5 (2026-12-04)

- Presentation and wording only: a new abstract that opens with the question and states the main result in
  words; the Working Paper's introduction and body read as connected prose, without bold or run-in paragraph
  headings; the slides carry one figure, table or up to three short points each, with equations, method,
  specifications and robustness moved to an appendix.
- A shorter abstract; the conclusion splits the verdict from the headline result and states the tail
  diagnostics in two sentences, with the detail kept in the body; the closing caveats of the tail-logit
  section read as prose. The slide on the full grid is titled for forecasts without recalibration.
- Data distributors are no longer named in the Working Paper or the slides; sources remain in
  `DATA_SOURCES.md`.
- No reported number, table, figure or claim changed.

## v1.1.4 (2026-12-04)

- Slides state the predictor lags precisely: two months before the forecast date, three for the ONI, dated by
  reference month on final data; the fourteen months at h = 12 are a calendar distance, not real-time
  availability.
- `DATA_SOURCES.md` states that the retrieval date and vintage of the FRED and NOAA copies are not recorded,
  identifies those copies by their content, and no longer cites the INE boundaries under the state open-data
  licence, whose application to that dataset is unverified.
- No result changed: no reported number, table or figure was modified.

## v1.1.3 (2026-12-04)

- Working Paper and slides distinguish the month to which each predictor is dated from the date on which it
  was released: the evaluation is retrospective on final data and does not establish real-time availability.
- Sources are attributed correctly in the text: CPI series from the BCP statistical annex, the exchange rate
  from the BCP quotations workbook, world food prices from the IMF index via FRED and the ONI from NOAA.
- The tail-logit coverage states its denominator: origins with the three recalibrated (60-month window)
  quantiles and an observed outcome.
- The rolling-window h = 12 interval is read as admitting improvements of about a fifth of the baseline's mean
  WIS instead of "small" ones (one new macro in `paper/numbers.tex`, derived from `ROB_R1_GRILLA.csv`; no
  existing macro changed).
- `DATA_SOURCES.md` adds an extraction record of the central macroeconomic series (file, sheet, label,
  transformation) and no longer treats the state open-data licence as applicable to the MAG- and INE-derived
  aggregates, whose terms remain unverified.
- No result changed: no reported number, table or figure was modified.

## v1.1.2 (2026-12-04)

- Working Paper, slides and README describe the exercise as a retrospective (pseudo out-of-sample) evaluation
  on final, revised data, not a real-time evaluation. A new paragraph in the data section states what is and
  is not available at each origin (revised, centered ONI; final climate products; a single recent edition of
  the statistical annex without observation-level release dates; the 1991–2020 SPEI normal against the
  1991–2008 sensitivity).
- The headline WIS discussion adds the rolling-window h = 12 difference of ENSO+climate without recalibration
  and its 95% HAC interval, and states which improvements that interval cannot rule out (three new macros in
  `paper/numbers.tex`, read from `results/tables/ROB_R1_GRILLA.csv`; no existing macro changed).
- E01: the common tail completion is described exactly (a common factor that multiplies each model's own
  inter-quantile distances), not as a common tail length; the tail-logit section reports the logit's issuance
  coverage by window next to the climate ranking.
- Data section, slides, README and `DATA_SOURCES.md` state that all CPI series are for the Asunción
  metropolitan area (base December 2017) and that the climate aggregates are national.
- `DATA_SOURCES.md` marks the MAG and INE redistribution terms as not verified; the README states that the
  independent replication was done outside the repository and that its record is not distributed with it.
- `data/derived/00_admision_series.csv` keeps only its publisher-facing columns (31 of 133; no script reads
  the removed ones) and internal run labels were dropped from `data/derived/MANIFEST.csv` (SHA-256 updated).
- `code/robustness/spei_prior_normal.R`: in the bounded SPEI6 sensitivity, the out-of-support month is now
  bounded with values observed before the first forecast origin instead of the whole series; the bound is the
  same month, so every output is byte-identical.
- No result changed: no reported number, table or figure was modified.

## v1.1.1 (2026-12-03)

- Cleaned the climate-input construction scripts (`code/climate_inputs/`): internal folder paths and notes
  replaced by paths relative to the repository and documented environment variables (`CLIMA_ACQ_DIR`,
  `CLIMA_ACQ_NEW_DIR`, `CLIMA_OUT_DIR`); the root check now looks for `run_all.sh`. These scripts are not run
  by `run_all.sh`.
- Shorter README: three main findings, a short "Detailed results" section and a one-sentence note on the
  use of AI tools.
- Removed the note on the use of AI tools from the PDFs (the README keeps one sentence) and renamed an internal
  batch label in the `archivo_origen` column of `data/derived/clima_era5land.csv` (SHA-256 updated in the manifest).
- No result changed: no number or table was modified; the PDFs differ only by the removed paragraph.

## v1.1.0 (2026-11-30)

- Added: comparison of the direct ridge-logit probabilities of the E01 tail event (already estimated in
  v1.0.0 but not compared) with the identified Brier bounds left by the three quantiles and with their
  piecewise-linear completions, under a specification fixed before any score was computed: verdicts by
  pre-written rules, climate terms within the logit, raw/recalibrated designs, a decomposition by episode and
  reliability at h = 12 (`code/logit_vs_cdf12.py`, `code/collect_v11.py`, `results/tables/V11_*`).
- Working Paper: new section on direct tail probabilities, one sentence each in the abstract, limits and conclusion,
  and a row in the appendix; slides: one main slide and one backup slide.
- The raw/recalibrated designs are compared on identical origins (those where the recalibrated logit
  exists); full-sample rows of the raw-logit designs are kept for continuity (`muestra` column of
  `V11_RECALIBRACION.csv`). The specification and reading rules were fixed before any score was computed;
  that order is documented in the author's notes, which are not part of this repository, and the rules are
  stated in `code/logit_vs_cdf12.py`. On those origins the verdict is the same in the three designs in 11 of
  12 model–horizon cells in each window; both exceptions are at h = 12 (34 origins, one event): in the
  expanding window the inherited design (raw logit against cal60 quantiles) changes it, in the rolling
  window the inherited and the recalibrated designs do.
- `code/check_outputs.py` now requires `results/tables/MANIFEST_V11.csv` and exactly one row for each of the
  ten v1.1.0 outputs (missing, unexpected or duplicated rows fail).
- No result of v1.0.0 changed: `results/tables/MANIFEST.csv` is identical and `code/check_outputs.py`
  returns PASS on a full regeneration. The new tables are listed in `results/tables/MANIFEST_V11.csv` and
  checked by `run_all.sh`.

## v1.0.0 (2026-11-29)

First public release.

- Port of a research project (climate information and inflation density forecasts in Paraguay) to a
  self-contained repository that runs from public derived inputs with SHA-256 checksums
  (`data/derived/MANIFEST.csv`), without the article-level CPI weights or restricted survey microdata.
- Byte-for-byte parity of the panel, quantile forecasts, cal60 recalibration, E01 bounds, E02 WIS
  decomposition and local-projection curves against the archived run (`results/PARITY.json`, recorded on
  2026-11-28, before the Cuadro 49 withdrawal below; panel parity holds for every column except the six
  withdrawn ones).
- Withdrawn before release: the five world-price series of the BCP's Cuadro 49 (Chicago grains and beef,
  Brent), which carry no source note in the workbook. They fed no reported number; the panel loses six
  columns and every result table is unchanged (`DATA_SOURCES.md` §1).
- Additional robustness blocks: full grids with Holm families (R1), HLN and fixed-b EWC inference (R2),
  parsimonious climate models (R3), E01 under a common completion rule (R4), lag-augmented local projections
  with EHW standard errors and further sample variants (R5).
- `run_all.sh`: regeneration from `data/derived/` with a SHA-256 check of every output listed in the
  manifests against the versioned file (`code/check_outputs.py`; CSV byte identical, JSON run records after a
  documented normalisation of run times, run folder names and the interpreter build string).
- `paper/build.sh` builds the working paper and the slides from the versioned `results/tables/` alone, so it works
  from a clean clone.
- Working Paper (English) and Beamer slides, with every number generated from `results/tables/`.
