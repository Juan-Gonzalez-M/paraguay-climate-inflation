# R3 SPEI6 with a pre-evaluation normal (prepublication review, F1).
# code/climate_inputs/07_spei.R fits the log-logistic SPEI on the 1991-2020 reference period, so the
# transformation of SPEI6 at t-2 uses data from after the first evaluation origin (2010-01). This script
# rebuilds the national (PY) water balance from the distributed inputs (CHIRPS precipitation minus
# Hargreaves PET, both in data/derived/), checks that the 1991-2020 normal reproduces the distributed
# spei_6 (|d| <= 1e-8, same missing pattern), refits SPEI6 on a 1991-01..2008-12 reference that ends
# before the first origin, and writes a copy of the run panel with only PY_spei_6 replaced. The R3 script
# (code/robustness/forecast_robustness.R) is then run unmodified on that panel.
# Usage (repo root): Rscript code/robustness/spei_prior_normal.R <run_resultados_dir> <out_dir> [acotar]
# With 'acotar' (sensitivity), a value outside the support of the fitted log-logistic (-Inf/+Inf) is set to
# the most extreme finite value of the same series observed before the first forecast origin (2010-01, as in
# code/distribuciones.R) instead of NA, and the panel goes to <out_dir>/panel_acotado.
options(warn = 2)
suppressPackageStartupMessages(library(SPEI))
args <- commandArgs(trailingOnly = TRUE); stopifnot(length(args) %in% 2:3)
run <- args[1]; out <- args[2]; acotar <- length(args) == 3L && args[3] == 'acotar'
pdir <- file.path(out, if (acotar) 'panel_acotado' else 'panel'); dir.create(pdir, recursive = TRUE, showWarnings = FALSE)
pr <- read.csv('data/derived/clima_chirps_precipitacion.csv'); pr <- pr[pr$id_geo == 'PY' & pr$variable == 'precipitacion', c('fecha', 'valor')]
pe <- read.csv('data/derived/clima_spei.csv'); sp <- pe[pe$id_geo == 'PY' & pe$variable == 'spei_6', c('fecha', 'valor')]
pe <- pe[pe$id_geo == 'PY' & pe$variable == 'pet_hargreaves', c('fecha', 'valor')]
d <- merge(setNames(pr, c('fecha', 'pre')), setNames(pe, c('fecha', 'pet')), by = 'fecha'); d <- d[order(d$fecha), ]
f <- as.Date(d$fecha); stopifnot(identical(f, seq(min(f), max(f), by = 'month')))
bal <- ts(d$pre - d$pet, start = c(as.integer(format(f[1], '%Y')), as.integer(format(f[1], '%m'))), frequency = 12)
fit <- function(ref_end) {
  v <- as.numeric(suppressWarnings(spei(bal, scale = 6, distribution = 'log-Logistic', ref.start = c(1991, 1), ref.end = ref_end, verbose = FALSE))$fitted)
  v[-seq_len(5)]
}
fe <- d$fecha[-seq_len(5)]
old <- fit(c(2020, 12)); new <- fit(c(2008, 12))
m <- merge(data.frame(fecha = fe, rec = old, previa = new), setNames(sp, c('fecha', 'dist')), by = 'fecha', all = TRUE)
na_rec <- !is.finite(m$rec); na_dist <- is.na(m$dist)
dif <- max(abs(m$rec[!na_rec] - m$dist[!na_rec]))
ok <- nrow(m) == length(fe) && identical(na_rec, na_dist) && dif <= 1e-8
par <- data.frame(meses = nrow(m), meses_distribuidos = nrow(sp), no_finitos_reconstruidos = sum(na_rec), na_distribuidos = sum(na_dist),
                  max_abs_dif = dif, tolerancia = 1e-8, paridad = if (ok) 'PASA' else 'FALLA',
                  no_finitos_normal_previa = sum(!is.finite(new)), ref_previa = '1991-01..2008-12', paquete_SPEI = as.character(packageVersion('SPEI')))
if (!acotar) write.csv(par, file.path(out, 'SPEI6_PARIDAD.csv'), row.names = FALSE)
print(par)
if (!ok) stop('SPEI6: la reconstruccion no reproduce la serie distribuida; no se reporta la variante')
PRIMER_ORIGEN <- as.Date('2010-01-01')  # first forecast origin (code/distribuciones.R)
if (acotar) { pre <- is.finite(new) & as.Date(fe) < PRIMER_ORIGEN
  new[new == -Inf] <- min(new[pre]); new[new == Inf] <- max(new[pre]) }
new[!is.finite(new)] <- NA_real_
write.csv(data.frame(fecha = fe, spei6_ref_1991_2020 = m$dist[match(fe, m$fecha)], spei6_ref_1991_2008 = new),
          file.path(out, if (acotar) 'SPEI6_NORMAL_PREVIA_SERIE_ACOTADA.csv' else 'SPEI6_NORMAL_PREVIA_SERIE.csv'), row.names = FALSE)
p <- read.csv(file.path(run, 'panel_mensual.csv'), check.names = FALSE)
k <- match(p$fecha, fe); chk <- !is.na(k) & !is.na(p$PY_spei_6)
stopifnot(max(abs(p$PY_spei_6[chk] - m$dist[match(p$fecha[chk], m$fecha)])) <= 1e-8)
p$PY_spei_6 <- new[k]
write.csv(p, file.path(pdir, 'panel_mensual.csv'), row.names = FALSE)
cat('panel con PY_spei_6 (normal 1991-2008) escrito;', sum(is.na(p$PY_spei_6)), 'NA en el panel\n')
