# R3 (p2_robustez_spec.md): parsimonious climate forecast models. Reuses code/modelos.R,
# code/distribuciones.R and code/preparar.R (sourced, unmodified). Re-estimates base and enso_clima
# for the parity control and adds enso1, enso_ma12, clima_pc1 and spei6.
# Usage (repo root): Rscript code/robustness/forecast_robustness.R <run_resultados_dir> <out_dir>
# Same origins, same `valid` mask and same `muestra_insuficiente` rule as distributions12 (both defined
# on the enso_clima design), so every new model is paired with base on identical training samples.
options(warn=2)
args <- commandArgs(trailingOnly = TRUE); stopifnot(length(args) == 2L)
run <- args[1]; out <- args[2]; dir.create(out, recursive = TRUE, showWarnings = FALSE)
source('code/preparar.R'); source('code/modelos.R'); source('code/distribuciones.R')
p <- read.csv(file.path(run, 'panel_mensual.csv'))
oni3 <- lag12(p$oni, 3L)
oni_ma <- rowMeans(sapply(3:12, function(k) lag12(p$oni, k)))   # mean of ONI(t-3)...ONI(t-12)
clim2 <- cbind(lluvia = lag12(p$PY_precipitacion, 2L) / 100, temperatura = lag12(p$PY_temperatura_media, 2L),
               calor = lag12(p$PY_dias_tmax_ge_35C, 2L))
spei2 <- lag12(p$PY_spei_6, 2L)
spei_x <- cbind(spei6_seco = -pmin(spei2, 0), spei6_humedo = pmax(spei2, 0))
# PC1 of the three climate regressors: centre, scale and loadings from the training rows only.
pc1 <- function(train, i) {
  xt <- clim2[train, , drop = FALSE]; ce <- colMeans(xt); sc <- apply(xt, 2, sd)
  zt <- sweep(sweep(xt, 2, ce, '-'), 2, sc, '/'); e <- eigen(crossprod(zt) / (nrow(zt) - 1L), symmetric = TRUE)
  v <- e$vectors[, 1]; if (v[2] < 0) v <- -v                     # sign fixed: positive temperature loading
  list(train = as.numeric(zt %*% v), new = sum(((clim2[i, ] - ce) / sc) * v), share = e$values[1] / sum(e$values),
       loadings = paste(signif(v, 6), collapse = ';'))
}
models <- c('base', 'enso_clima', 'enso1', 'enso_ma12', 'clima_pc1', 'spei6')
allp <- list(); alla <- list()
for (target in c('headline', 'alimentos')) for (h in 1:12) {
  designs <- lapply(c('base', 'enso_clima'), function(m) forecast_design12(p, target, h, m)); names(designs) <- c('base', 'enso_clima')
  z <- designs$enso_clima; valid <- z$complete & is.finite(z$y) & p$fecha >= '1995-01-01'
  xb <- designs$base$x; preds <- list(); attempts <- list(); a <- b <- 0L
  extra <- list(enso1 = cbind(xb, oni_lag3 = oni3), enso_ma12 = cbind(xb, oni_media_3_12 = oni_ma), spei6 = cbind(xb, spei_x))
  for (window in c('expansiva', 'ultimos120')) for (i in which(p$fecha >= '2010-01-01')) {
    train <- which(valid & z$end <= p$t[i] - 2L); if (window == 'ultimos120') train <- tail(train, 120L)
    state <- if (!z$complete[i]) 'predictores_objetivo_faltantes' else if (length(train) < max(120L, 5L * ncol(z$x))) 'muestra_insuficiente' else 'estimado'
    stopifnot(all(z$end[train] <= p$t[i] - 2L))
    meta <- data.frame(resultado = target, h = h, ventana = window, t = p$t[i], fecha = p$fecha[i], fin_resultado = z$end[i],
                       fin_predictor = z$last_predictor[i], fin_entrenamiento = if (length(train)) max(z$end[train]) else NA_integer_, n = length(train))
    for (model in models) {
      fit <- list(status = state); info <- ''
      if (state == 'estimado') {
        if (model %in% names(designs)) { X <- designs[[model]]$x[train, , drop = FALSE]; nx <- designs[[model]]$x[i, ] }
        else if (model == 'clima_pc1') { pc <- pc1(train, i); X <- cbind(xb[train, , drop = FALSE], clima_pc1 = pc$train); nx <- c(xb[i, ], clima_pc1 = pc$new)
          info <- paste0('share=', signif(pc$share, 6), ';loadings=', pc$loadings) }
        else { X <- extra[[model]][train, , drop = FALSE]; nx <- extra[[model]][i, ] }
        if (!all(is.finite(X)) || !all(is.finite(nx))) fit <- list(status = 'predictor_nuevo_faltante')
        else fit <- quantile12(X, z$y[train], nx)
      }
      a <- a + 1L; attempts[[a]] <- cbind(meta, modelo = model, estado = fit$status, advertencias = if (is.null(fit$warnings)) '' else fit$warnings, info = info)
      if (fit$status != 'estimado') next
      q <- fit$q; y <- z$y[i]; b <- b + 1L
      preds[[b]] <- cbind(meta, modelo = model, observado = y, q10_raw = fit$raw[1], q50_raw = fit$raw[2], q90_raw = fit$raw[3],
                          q10 = q[1], q50 = q[2], q90 = q[3], cruce = fit$crossed, wis = if (is.finite(y)) wis12(y, q) else NA_real_,
                          cobertura80 = if (is.finite(y)) y >= q[1] && y <= q[3] else NA, info = info)
    }
  }
  allp[[length(allp) + 1L]] <- do.call(rbind, preds); alla[[length(alla) + 1L]] <- do.call(rbind, attempts)
  cat(format(Sys.time(), '%H:%M:%S'), 'R3:', target, 'h', h, 'terminado\n')
}
write12(do.call(rbind, allp), 'R3_PRONOSTICOS', out); write12(do.call(rbind, alla), 'R3_INTENTOS', out)
cat('R3 terminado\n')
