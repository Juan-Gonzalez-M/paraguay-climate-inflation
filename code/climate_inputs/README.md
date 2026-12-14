# Construction of the climate inputs (provenance only; not run by `run_all.sh`)

These scripts built the climate files distributed in `data/derived/` (`clima_chirps_precipitacion.csv`,
`clima_era5land.csv`, `clima_spi.csv`, `clima_spei.csv`). They are copied from the author's research archive
(comments in Spanish; folder paths replaced by environment variables and internal notes removed) so that the source and the
calculation of every climate series can be inspected. `run_all.sh` starts from the derived files and their
SHA-256 (`data/derived/MANIFEST.csv`); it does not re-run these scripts, which need about 5.3 GB of hourly
ERA5-Land files, the CHIRPS monthly grids and a personal Copernicus CDS API token. To run them, start from the
repository root (`Rscript code/climate_inputs/NN_name.R`) and set `CLIMA_ACQ_DIR` (raw acquisition files: MAG,
INE, CHIRPS; default `climate_raw/acquisition`), `CLIMA_ACQ_NEW_DIR` (ERA5-Land downloads; default
`climate_raw/downloads`) and `CLIMA_OUT_DIR` (output; default `climate_build`, so `data/derived/` is never
overwritten).

| Script | Builds | Source (public) |
|---|---|---|
| `02_mag_produccion.R` | departmental planted area of the 16 main crops | MAG–DCEA, *Síntesis Estadística*, "SERIEHISTORICA_16_principales.xlsx", published on datos.gov.py (campaign 2007/08 = census year) |
| `03_chirps.R` | monthly precipitation, national (`PY`) and crop-area weighted (`PY-AGRO`); fixed 2007/08 weights computed at lines 49–58 | CHIRPS v3.0 monthly (UCSB Climate Hazards Center) |
| `04_spi.R` | SPI from CHIRPS | derived |
| `06_era5land.R` | monthly mean temperature (ERA5-Land monthly means) and days with daily maximum temperature ≥ 30 °C and ≥ 35 °C, counted per grid cell from **hourly** 2 m temperature (local day UTC−3, complete 24-hour days only; lines 146–168, 224–229), then area-weighted over the country (lines 174–190) | Copernicus C3S, ERA5-Land hourly (`reanalysis-era5-land`) and monthly means (`reanalysis-era5-land-monthly-means`) |
| `07_spei.R` | SPEI from CHIRPS precipitation minus Hargreaves PET (ERA5-Land monthly Tmin/Tmax), log-logistic fit, 1991–2020 calibration | derived |
| `00_utils.R` | helpers (paths, polygon union, area-weighted extraction, SHA) | — |

Aggregation: departmental and national values are means over grid cells weighted by the fraction of each
cell inside the polygon and by cell area (`exactextractr`, `weights = "area"`), on the 18 units of the INE
2022 census cartography; `PY` is the union of the polygons. The 35 °C threshold follows the categories of the
national meteorological service yearbook; it is the author's choice. The central specifications of the note
use `PY` only; `PY-AGRO` and Asunción (`PY-00`) enter only the auxiliary physical models of `code/modelos.R`,
which feed no reported number.
