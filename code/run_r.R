# PORT: replaces the original ejecutar.R driver (proyectos/12_d4_inflacion_climatica/analisis/ejecutar.R).
# Usage (from the repo root): Rscript code/run_r.R <stage> <out_dir>
#   stage: preparacion | distribuciones | evaluacion
# Differences with the original driver, all non-numeric:
#  * paths are relative to the repo; public inputs live in data/derived/;
#  * the original sourced datos_locales/cargar_insumos.R (not archived). `insumos$por_bloques` is
#    re-implemented below as a minimal block reader over the four public climate CSVs, reading every
#    column as character so that literal "NA" flags stay strings (as preparar.R expects: it admits flag
#    'NA' and parses values with num12());
#  * stage 'preparacion' runs prepare12() only. The original also ran fit12()/pairs12() (component
#    propagation regressions) and test_modelos.R; those feed no number of the dictamen and are not ported.
#  * stage 'abasto_graficos' (abasto prices, figures) is not ported.
options(warn=2)
args <- commandArgs(trailingOnly = TRUE); stopifnot(length(args) == 2L)
stage <- args[1]; out <- args[2]
derived <- 'data/derived'
climate_files <- c(precipitacion = 'clima_chirps_precipitacion.csv', temperatura_era5 = 'clima_era5land.csv',
                   spi = 'clima_spi.csv', spei = 'clima_spei.csv')
insumos <- list(por_bloques = function(id, fun, tamano = 1000L) {
  stopifnot(id %in% names(climate_files))
  x <- read.csv(file.path(derived, climate_files[[id]]), colClasses = 'character', na.strings = character(0))
  n <- nrow(x); starts <- seq(1L, n, by = tamano)
  for (s in starts) fun(x[s:min(n, s + tamano - 1L), , drop = FALSE])
  invisible(NULL)
})
source('code/preparar.R')
source('code/modelos.R')
source('code/distribuciones.R')
source('code/evaluacion.R')
cat('Etapa:', stage, '\n')
if (stage == 'preparacion') {
  z <- prepare12(derived, out, derived)
} else {
  p <- read.csv(file.path(out, 'panel_mensual.csv'))
  if (stage == 'distribuciones') distributions12(p, out) else if (stage == 'evaluacion') evaluate12(p, out) else stop('Etapa desconocida')
}
cat('Etapa', stage, 'terminada\n')
