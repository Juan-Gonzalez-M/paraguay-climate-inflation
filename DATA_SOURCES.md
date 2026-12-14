# Data sources

All inputs are public. They are redistributed in `data/derived/` as filtered derivatives, with a SHA-256
checksum, row count, source and consuming script for each file in `data/derived/MANIFEST.csv`. Nothing in this
repository comes from unpublished data.

**How the derived files were built.** `data/derived/` is a cut of a frozen analysis preview (`cb818a566a9f`)
that the author built from a local research database of official Paraguayan and international publications.
Each series keeps its publisher, table and source identifier (`data/derived/diccionario_series.csv`, columns
`fuente`, `tabla`, `candidate_id`), but the files are not raw downloads from the publishers, and this
repository does not include scripts that re-download them. The values are the publishers' values as parsed by
that database; no series is rescaled, spliced or seasonally adjusted before `code/preparar.R`.

**Extraction record of the central macroeconomic series.** Taken from the catalogue
(`data/derived/00_admision_series.csv`, columns `current_source_file`, `source_sheet`, `original_source_label`,
`source_sha256`; and `diccionario_series.csv` for the external series). Annex workbook:
`Anexo_Estadístico_del_Informe_Económico_13_08_2026.xlsx` (SHA-256 `25818cb75022…`); quotations workbook:
`Cotizaciones - Julio 2026.xlsx` (SHA-256 `a822c1e0cb97…`). The catalogue records only an upper bound for the
date on which these workbooks entered the database (`available_at` = 2026-08-24, `inferred_upper_bound`). The
transformations are those of `code/preparar.R` (lines 16–22) and `code/distribuciones.R` (lines 13–14); the
predictor lags are calendar lags of the panel, not release lags.

| Use in the note | `serie` | File · sheet | Label in the source | Transformation |
|---|---|---|---|---|
| Headline inflation (target, own lag) | `ipc15_cuadro_15_inflacion_total_variaciones_pct_interanual` | Annex · CUADRO 15 | Inflación total — Variaciones (%) — Interanual | as published (`pi_headline`); checked against the 12-month ratio of `ipc_indice` (Annex · CUADRO 14, Índice general) |
| Core inflation | `ipc15_cuadro_15_subyacente_variaciones_pct_interanual` | Annex · CUADRO 15 | Subyacente — Variaciones (%) — Interanual | as published |
| X1 core inflation | `ipc15_cuadro_15_subyacente_x1_variaciones_pct_interanual` | Annex · CUADRO 15 | Subyacente (X1) — Variaciones (%) — Interanual | as published |
| Food inflation (food division) | `ipc_alimentos_div` | Annex · CUADRO 14 | Alimentación bebidas no alchoholicas [sic] | `100·(x_t/x_{t−12} − 1)` |
| CPI excluding food and energy (SAE) | `ipcsae` | Annex · CUADRO 14 b | IPCSAE — Inter. | `100·(x_t/x_{t−12} − 1)` |
| Fruit and vegetables (local projections) | `ipc15_cuadro_15_frutas_y_verduras_indice` | Annex · CUADRO 15 | Frutas y verduras — Índice | `100·log x_t` |
| Food goods (local projections) | `ipc_bienes_alimenticios` | Annex · CUADRO 14 b | Índice de bienes alimenticios | `100·log x_t` |
| Exchange rate | `pyg_usd_prom_venta` | Quotations · USD Prom | USD — VENTA (Promedio Mensual) | `100·(log x_t − log x_{t−1})`, entered at `t−2` |
| World food prices | `alimentos_indice_mundial` | FRED · PFOODINDEXM | Global price of Food index | `100·(log x_t − log x_{t−1})`, entered at `t−2` |
| ONI | `oni` | NOAA CPC · `oni.ascii.txt` | Oceanic Niño Index | value at `t−3`, warm and cold parts with knots at 0 and 0.5 |

The sheet, label and hash identify each central-bank series; re-extracting them requires the workbook editions
above, which this repository does not redistribute. For the FRED and NOAA series the repository does not record
the retrieval date or the vintage of the copy used. That copy is identified only by its content as frozen in
preview `cb818a566a9f`. The ONI is stored in `data/derived/series_mensual_sin_fred.csv` (SHA-256 in
`data/derived/MANIFEST.csv`; 919 observations, 1950-01 to 2026-07). The two FRED series (PFOODINDEXM and
PALLFNFINDEXM, 415 observations each, 1992-01 to 2026-07) are **not redistributed** (section 6): their SHA-256 are in
`config/fred_sources.csv`.
Because both series are revised, a later retrieval may differ from it.

**Not used (unpublished).** The 465 article-level CPI basket weights and the restricted micro panel of the
central bank's Survey of Economic Expectations (EVE). The original project reconciled the weights in
`preparar.R`, but that step did not feed the panel and was removed in the port. Byte-for-byte parity of every
central result (`results/PARITY.json`) shows that no reported number depended on either.

Licence pages were consulted on 2026-11-29. For the MAG and INE files (sources 8b and 8c) the dataset-level
licence pages could not be read that day, so **their terms are not verified** and this repository does not
assume that the Paraguayan State open-data licence applies to them. Neither file is redistributed; only
aggregates computed with them are (sources 8b and 8c). Please confirm current terms with each publisher before
reusing those aggregates.

## 1. Consumer and producer prices, policy rate: Banco Central del Paraguay (BCP), Statistical Annex of the Economic Report

- **Publisher:** Banco Central del Paraguay, *Anexo Estadístico del Informe Económico*, version of 13 August 2026.
- **Coverage:** every CPI series used (headline, food division, food goods, core, X1 core, CPI excluding food
  and energy, fruit and vegetables) is the index for the Asunción metropolitan area (Área Metropolitana de
  Asunción), base December 2017 = 100, as stated in the table titles. The climate aggregates are national.
- **Tables used:** Cuadro 14, 14a, 14b, 14c (CPI and its aggregates: headline, food division, food goods, core
  measures, CPI excluding food and energy, tradables/non-tradables, administered prices); Cuadro 15 (CPI
  groups for Asunción and the metropolitan area, including fruit and vegetables and fuels); Cuadro 16 (CPI
  food subgroups); Cuadro 17 (producer price index); Cuadro 19 (monetary policy rate). Cuadro 49 (world prices: Chicago soybeans, maize, wheat,
  beef, and Brent oil) was in the original panel and was **withdrawn** from this release on 2026-11-29 (see
  Terms below); no reported number used it.
- **URL:** <https://www.bcp.gov.py/web/institucional/anexo-estadistico-> (landing page supplied by the author;
  bcp.gov.py does not serve automated clients, so the page was not retrieved by the tools used for this release).
- **File:** `data/derived/series_mensual_sin_fred.csv` (long format, all monthly series except the two FRED ones), and
  `data/derived/series_mensual.csv`, the full file that every script reads, generated by `code/restore_series.py` (not
  versioned; SHA-256 `1af641cb…`, full hash in `config/fred_sources.csv`).
- **Used in reported numbers:** CPI headline, food division, core, X1 core and CPI excluding food and energy
  (forecast targets); fruit and vegetables (Cuadro 15) and food goods (Cuadro 14b) in the local projections.
  Brent and the Chicago prices (Cuadro 49) entered no reported number; the only use of Brent was the auxiliary
  specification `controles_globales` of `fit12()` in `code/modelos.R`, which is not run in this repository.
  With Cuadro 49 withdrawn, `code/preparar.R` (line 22) no longer transforms Brent and `controles_globales`
  keeps only world food prices and the exchange rate (a documented deviation from the original code). Every
  reported number and every table in `results/tables/` is unchanged; the panel loses only those six columns.
- **Terms:** «Licencia de Uso de la Información y los Datos Abiertos Públicos propiedad del Estado
  Paraguayo», published by the BCP
  (<https://www.bcp.gov.py/es/web/institucional/w/licencia-de-uso-de-la-informaci%C3%B3n-p%C3%BAblica>). The page
  text was read by the author on 2026-11-29. It grants a free, perpetual and non-exclusive authorization to use
  and transform state-owned public data (copy, extract, reproduce, distribute, communicate publicly, adapt,
  transform and any other lawful use, in any format), on conditions that include (items a, b and e) citing the
  public source that provided the data and stating that the content is governed by that licence, citing the
  date of the last update where known, and not using the data in a way that suggests or simulates an official
  use or sponsorship by the Paraguayan State. Under the licence, use of the data is the user's responsibility. **Declaration:** the BCP-owned content redistributed in `data/derived/` (sources 1–4: the
  series from Cuadros 14–17 and 19, the EVE medians, the quotations, and the target announcements in
  `eventos_meta.csv`) is governed by that licence. Its last known update is the workbook date stated under
  each source (for `eventos_meta.csv`, the announcement dates listed under source 4), and this repository is
  not official, sponsored or endorsed by the BCP or the Paraguayan State. The international prices of Cuadro 49 (Chicago
  grains and beef, Brent; the sheet also carries projected values up to 2028) carry no source note in the
  workbook and may originate from third parties that the licence may not cover; they are therefore **not
  redistributed** (withdrawn on 2026-11-29). Cite as:
  *Banco Central del Paraguay, Anexo Estadístico del Informe Económico, 13 August 2026.*

## 2. Inflation expectations: BCP Survey of Economic Expectations (EVE), published medians

- **Publisher:** Banco Central del Paraguay, *Anexo Estadístico de la Encuesta de Expectativas de Variables
  Económicas (EVE)*, August 2026. Only the published medians (current month, calendar year, 12 and 24 months
  ahead) are used; the restricted micro panel is not.
- **URL:** <https://www.bcp.gov.py/web/institucional/encuesta-de-expectativas-de-variables-economicas-eve-> (landing
  page supplied by the author).
- **File:** in `data/derived/series_mensual.csv` (`eve_inf_*`).
- **Terms:** BCP licence, as declared under source 1 (cite the BCP, the licence and the workbook date).

## 3. Exchange rate: BCP quotations

- **Publisher:** Banco Central del Paraguay, *Cotizaciones* (guaraní per US dollar, monthly average, selling
  rate), July 2026.
- **URL:** <https://www.bcp.gov.py/web/institucional/cotizacion-minorista-del-tipo-de-cambio-nominal> (landing page
  supplied by the author). The workbook downloaded there also contains, in other sheets, the monthly average
  selling rate used here (per the author; the sheet name was not re-checked for this release).
- **File:** in `data/derived/series_mensual.csv` (`pyg_usd_prom_venta`).
- **Terms:** BCP licence, as declared under source 1 (cite the BCP, the licence and the workbook date).

## 4. Inflation-target announcements: BCP

- **File:** `data/derived/eventos_meta.csv` (3 rows: the target changes announced in 2014, 2017 and 2024, with
  previous and new levels, the dating convention and the public URL of each announcement in the `referencia`
  column). Documentary dates (column `fecha_documental`, which serves as the last known update of each
  record): 17 December 2014 (5% to 4.5%, announcement page), 24 February 2017 (4.5% to 4%, catalogued
  resolution date) and 16 December 2024 (4% to 3.5%, announcement page). Used to build the target-plus-two-points tail threshold; the start of that threshold (2011-05, at a
  5% target) is set in `code/preparar.R` (line 31). That initial date and level are not in `eventos_meta.csv`.
  Primary sources, located on 2026-11-29 but not retrieved for this release (bcp.gov.py does not serve
  automated clients), so they are cited as located, not as read: BCP Resolution No. 22, Acta No. 31 of 18 May 2011, which starts the
  inflation-targeting regime (<https://www.bcp.gov.py/web/institucional/politica-monetaria-en-paraguay>), and
  a BCP technical note on monetary policy in Paraguay (12 March 2018) giving the initial 5% target
  (<https://www.bcp.gov.py/documents/20117/0/Nota_T%C3%A9c_Pol_Monet_Parag_12_03_2018.pdf>). Two IMF documents
  corroborate them only indirectly: Press Release No. 11/233 (14 June 2011,
  <https://www.imf.org/external/np/sec/pr/2011/pr11233.htm>) welcomes the BCP's «recently announced plans» to
  implement inflation targeting, and Public Information Notice No. 12/85 (20 July 2012,
  <https://www.imf.org/external/np/sec/pn/2012/pn1285.htm>) says inflation «eased to 5 percent at year-end 2011
  (the central bank's target)» (both read 2026-11-29). May 2011 is coded from the first day of the month, a monthly convention of the panel.
- **Terms:** BCP licence, as declared under source 1 (cite the BCP, the licence and the workbook date).

## 5. ENSO: NOAA Climate Prediction Center

- **Publisher:** NOAA National Weather Service, Climate Prediction Center (CPC).
- **Files used by the database:** `oni.ascii.txt` (Oceanic Niño Index and the Niño 3.4 three-month mean),
  `RONI.ascii.txt` (relative ONI), `sstoi.indices` (monthly Niño 3.4 anomaly), from
  <https://www.cpc.ncep.noaa.gov/data/indices/>. The `sstoi.indices` file was reachable at that address on
  2026-11-29; the ONI page could not be loaded from the tools used for this release.
- **File:** in `data/derived/series_mensual.csv` (`oni`, `nino34_sst_3m`, `roni`, `nino34_anom_mensual`).
- **Terms:** NWS web information is in the public domain unless noted otherwise, and may be used for any
  lawful purpose provided it is not claimed as one's own and NWS endorsement is not implied
  (<https://www.weather.gov/disclaimer>, read 2026-11-29). No CPC-specific terms were found.
- **Note:** the ONI is revised; the forecasts are a retrospective evaluation on final releases, and the value dated
  `t−3` is not claimed to have been available at the origin (see the note, Section 2).

## 6. World food and commodity price indices: IMF Primary Commodity Prices, via FRED

- **Publisher:** International Monetary Fund, *Primary Commodity Prices*; retrieved from FRED, Federal Reserve
  Bank of St. Louis: Global price of Food index (PFOODINDEXM,
  <https://fred.stlouisfed.org/series/PFOODINDEXM>) and Global Price Index of All Commodities (PALLFNFINDEXM,
  <https://fred.stlouisfed.org/series/PALLFNFINDEXM>).
- **File:** not in the repository (`alimentos_indice_mundial`, `commodities_indice`). `code/download_fred.py` downloads the two series, or verifies copies you already
  have at `data/fred/<SERIES>.csv`, against the SHA-256 recorded in `config/fred_sources.csv` (the copy used for the
  published results; the retrieval date was not recorded). FRED revises series and appends observations in place, so a
  later download normally differs and is then not stored; ALFRED (<https://alfred.stlouisfed.org>) keeps every
  vintage. `code/restore_series.py` writes `data/derived/series_mensual.csv` (the `alimentos_indice_mundial` and
  `commodities_indice` rows, in the values of the recorded copies, followed by `series_mensual_sin_fred.csv`) and checks that it has the
  SHA-256 of the file the results were computed from. No transformation before `code/preparar.R`.
- **Used in reported numbers:** the food index only, as an external-price control in month-on-month log
  changes, `100·(log x_t − log x_{t−1})` (`code/preparar.R`, line 22: `lag12()` defaults to a one-month lag,
  line 3). The all-commodities index is transformed in `code/preparar.R` but enters no model run in this
  repository.
- **Terms:** FRED marks both series «Copyrighted: Citation Required» and refers to the IMF terms. The IMF terms
  (<https://www.imf.org/en/about/copyright-and-terms>, read 2026-11-29) state that users «may download, extract,
  copy, create derivative works, publish, distribute, and use Data», listing Primary Commodity Prices, with
  attribution to the IMF and an explicit statement of any material transformation. Commercial reuse requires
  permission (copyright@imf.org).
- **Cite:** *International Monetary Fund, Global price of Food index [PFOODINDEXM] and Global Price Index of All
  Commodities [PALLFNFINDEXM], retrieved from FRED, Federal Reserve Bank of St. Louis.*

## 7. Rainfall: CHIRPS v3.0, monthly

- **Publisher:** Climate Hazards Center (CHC), University of California, Santa Barbara.
- **File:** `data/derived/clima_chirps_precipitacion.csv` (Paraguay aggregates of monthly precipitation),
  SHA-256 `552d8a88…`.
- **Terms:** «CHIRPS3 is in the public domain, as registered with Creative Commons, and is licensed under a
  Creative Commons Attribution 4.0 International License» (<https://www.chc.ucsb.edu/data/chirps3>, read
  2026-11-29). We attribute in any case.
- **Cite:** Climate Hazards Center (2025), *CHIRPS3 Data Repository*, <https://doi.org/10.15780/G2JQ0P>; Funk et al.
  (2026), *Scientific Data* 13, 718, <https://doi.org/10.1038/s41597-026-07096-4>.

## 8. Temperature, hot days and evaporation: ERA5-Land, monthly means and hourly data (Copernicus C3S)

- **Publisher:** Copernicus Climate Change Service (C3S), Climate Data Store, operated by ECMWF.
- **File:** `data/derived/clima_era5land.csv` (Paraguay aggregates), SHA-256 `6703b3c4…`. This is a version
  regenerated on 2026-10-05; the original run used a file with SHA-256 `488f610f…`. The panel built from either
  is byte-identical (`results/PARITY.json`, check T-0, run before the withdrawal of Cuadro 49).
- **Terms:** the dataset page states «Licence: CC-BY licence»
  (<https://cds.climate.copernicus.eu/datasets/reanalysis-era5-land-monthly-means>, read 2026-11-29); the CDS
  terms of use (<https://cds.climate.copernicus.eu/disclaimer-privacy>) add that users may not imply ECMWF or
  EU endorsement.
- **Cite:** Muñoz Sabater, J. (2019), *ERA5-Land monthly averaged data from 1950 to present*, Copernicus Climate
  Change Service (C3S) Climate Data Store, <https://doi.org/10.24381/cds.68d2bb30>.
- **Hot days.** The counts of days with daily maximum temperature at or above 35 °C (and 30 °C) are not in the
  monthly-means product. They are computed from **hourly** ERA5-Land 2 m temperature
  (<https://cds.climate.copernicus.eu/datasets/reanalysis-era5-land>, same licence): daily maximum per grid
  cell over the local day (UTC−3, complete 24-hour days only), days at or above the threshold counted per
  cell and month, then averaged over the country with area weights (so the national value is not an
  integer). Code: `code/climate_inputs/06_era5land.R`. Cite also Muñoz Sabater, J. (2019), *ERA5-Land hourly
  data from 1950 to present*, <https://doi.org/10.24381/cds.e2161bac>.

## 8b. Crop-area weights of the agricultural aggregate `PY-AGRO`

- **Publisher:** Ministerio de Agricultura y Ganadería (MAG), Dirección de Censos y Estadísticas Agropecuarias,
  *Síntesis Estadística*, series of the 16 main crops by department ("1 - SERIEHISTORICA_16_principales.xlsx"),
  published on the national open-data portal (<https://www.datos.gov.py>, file
  <https://www.datos.gov.py/sites/default/files/1%20-%20SERIEHISTORICA_16_principales.xlsx>, downloaded
  2026-09-23). The 2007/08 column is marked by the publisher as census data (2008 National Agricultural Census).
- **Calculation:** fixed departmental weights = planted area of the 16 crops in campaign 2007/08, normalised to
  one (Asunción weight 0); the `PY-AGRO` series are the weighted means of the departmental series (for SPEI,
  PET and the water balance are averaged before the index is computed). Code: `code/climate_inputs/02_mag_produccion.R`
  and `03_chirps.R`, lines 49–58. Possible double counting of first and second plantings of the same crop in the
  area sum is not corrected.
- **Use:** `PY-AGRO` enters no reported number (the central specifications use the national `PY` aggregate);
  it is distributed because the auxiliary models of `code/modelos.R` read it.
- **Terms (not verified):** the workbook was obtained from the national open-data portal (datos.gov.py), which
  generally offers its datasets under the «Licencia de Uso de la Información y los Datos Abiertos Públicos
  propiedad del Estado Paraguayo», but the licence attached to this dataset could not be read (the portal served
  only a maintenance page on 2026-11-29), and neither the MAG website nor the pages consulted that day state
  terms for it. This repository therefore does not assume that the state licence applies. The workbook is not
  redistributed; the only derived content distributed is the `PY-AGRO` aggregate in the climate files, whose
  conditions of reuse remain to be confirmed with the MAG. This repository is not official and is not
  sponsored by the MAG or by the Paraguayan State.

## 8c. Departmental boundaries: Instituto Nacional de Estadística (INE)

- **File:** `DEPARTAMENTOS_PY_CNPV2022.geojson` (18 departmental units including the capital, 2022 Population
  and Housing Census boundaries), from the dataset «Base de datos GeoJSON geoespacial de departamentos,
  distritos, ciudades y barrios de todo el país» on the national open-data portal
  (<https://www.datos.gov.py/dataset/base-de-datos-geojson-geoespacial-de-departamentos-distritos-ciudades-y-barrios-de-todo-el>;
  file <https://www.datos.gov.py/sites/default/files/DEPARTAMENTOS_PY_CNPV2022.geojson>, downloaded
  2026-09-23T12:52:55Z, 12,444,670 bytes, SHA-256 `43ef72cc53f471f8852e3efd79ff9b0e859aff4ae5c568c38ca058de44153846`).
  The portal dates the dataset 31 July 2023 and shows no separate version number for the file.
- **Use:** only to aggregate the gridded climate inputs (sources 7 and 8) to departments and to `PY`/`PY-AGRO`
  (`code/climate_inputs/00_utils.R`, line 140; `03_chirps.R`, line 27). It is not redistributed here.
  The 2022 boundaries are applied to the whole sample, so historical changes of jurisdiction are not resolved.
- **Terms (not verified):** on 2026-11-29 the datos.gov.py portal served
  only a maintenance page, so the licence attached to this dataset could not be read, and this repository
  does not assume that any particular licence applies to it. The file is not redistributed here, so the
  open question is limited to the distributed aggregates computed over these boundaries (the departmental,
  `PY` and `PY-AGRO` series in `clima_*.csv`). This repository is not official and is not sponsored or endorsed
  by the INE or by the Paraguayan State.

## 9. Drought indices: SPI and SPEI (computed)

- **Files:** `data/derived/clima_spi.csv` (SPI from CHIRPS) and `data/derived/clima_spei.csv` (SPEI from CHIRPS
  precipitation and ERA5-Land inputs; log-logistic distribution, `SPEI::spei`, reference
  period 1991–2020). Both were computed by the author in the research database, not downloaded; they inherit
  the terms of sources 7 and 8. Because the 1991–2020 reference period postdates the first forecast origins,
  the new forecasting sensitivity for `spei6` reported in the note (the original R3 aggregate and the local
  projections keep the 1991–2020 normal) uses an SPEI-6 recomputed in this repository with
  reference period 1991–2008 (`code/robustness/spei_prior_normal.R`, from the distributed CHIRPS
  precipitation and Hargreaves PET; parity check against the distributed series with the 1991–2020 reference
  in `results/tables/`). The distributed `clima_spei.csv` is unchanged.
- **Used in reported numbers:** SPEI-6 is the dryness indicator of the local projections and of the
  parsimonious `spei6` forecasting model (robustness R3).

## 10. Metadata files

`diccionario_series.csv` (description, unit, publisher and table of each series), `00_admision_series.csv`
(catalogue metadata, no values; since v1.1.2 reduced to the publisher-facing columns: source, table, unit,
period coverage, source file and its hash, publication date and project use) and `contratos_analiticos.csv` (unit and analytical meaning of each BCP
series) are metadata produced by the author's database. They contain no data values from unpublished sources.
