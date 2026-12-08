# ============================================================================
# R/functions/composite_functions.R
#
# Stages 40 (components) and 50 (risk), per sub-risk in the indicator
# register, propagating GCM uncertainty from the per-GCM indicator scores
# written by make_indicator() (stage 30), for each invasives scenario.
#
# make_components(): two levels (8 Dec 2026). Block index = weighted mean of
#   the indicator scores in a block (register `block` and `weight`, default
#   1), ignoring NA indicators; a block is NA when the available weight is
#   < min_w of the block total. Component index = weighted mean of the
#   available blocks (block_weights.csv), NA only where no block is
#   available (e.g. V outside settlements = land block, since the household
#   shares are NA there). Blocks whose indicators all have weight 0 drop out.
#   The override `w` takes indicator ids and block keys "b.<component>.<block>",
#   e.g. w = c(grazing_capacity = 1, stocking_pressure = 0,
#   b.vulnerability.household = 2). Alternatives (register `alt_of`) have
#   weight 0 unless `w` gives them one.
#   - components with only static indicators: one layer
#     <out>/<subrisk>_<component>_index.tif; if an indicator has scenario
#     layers ("{scn}" in src), one file per scenario, _<scn> suffix for
#     all but base
#   - components with NEX indicators (hazard): one index per GCM and period
#     <out>/gcm/<subrisk>_<component>_index_<period>.tif (INT2U, x GCM_SCALE)
#     and ensemble statistics across GCMs
#     <out>/<subrisk>_<component>_index_ensemble.tif (<period>_median|p10|p90)
#   - <out>/<subrisk>_components.csv: index files, scenario ("all" when the
#     component does not vary), indicators and weights.
#
# make_risk(): risk per GCM, period and scenario from the component indices
#   (method "geomean" = (H*V*E)^(1/3), "product" or "mean"); hazard is read
#   once per period and reused for every scenario. Per scenario
#   <out>/<subrisk>_risk_ensemble[_<scn>].tif layers
#     <period>_median, <period>_p10, <period>_p90 (across GCMs) and
#     <period>_high_share (% of GCMs with risk >= threshold), where the
#     threshold is the q_high quantile of the historical median risk of the
#     base scenario over the CRA extent (one fixed reference for all
#     scenarios and periods);
#   <out>/<subrisk>_risk_settings.csv: one row per scenario.
#
# indicator_influence(): nominal weight and actual influence of each active
#   indicator on its component (Becker et al. 2017): Spearman correlation
#   with the component, share of the component variance (weight x
#   covariance / variance), and leave-one-out stability (Spearman and
#   top-20% overlap of the component without the indicator). V and E for the
#   base scenario, H for the historical period from the ensemble-median
#   scores.
#
# summarise_scenarios(): per scenario x SSP x period, mean vulnerability,
#   mean median risk, share of cells and households at or above the
#   threshold, for the study area (and for the cells with alien-tree data
#   when these are fewer, as with the pre-Dec 2026 catchment + district extent).
# ============================================================================

COMPONENTS <- c("hazard", "vulnerability", "exposure")


row_q <- function(m, probs) {
  s <- if (ncol(m) > 1) t(apply(m, 1, sort, na.last = TRUE)) else m
  n <- rowSums(!is.na(m))
  i <- which(n > 0)
  vapply(probs, function(p) {
    h <- (n[i] - 1) * p + 1
    lo <- floor(h)
    out <- rep(NA_real_, nrow(m))
    out[i] <- s[cbind(i, lo)] + (h - lo) * (s[cbind(i, pmin(lo + 1, n[i]))] - s[cbind(i, lo)])
    out
  }, numeric(nrow(m)))
}

ens_stats <- function(r, probs = c(0.5, 0.1, 0.9)) {
  out <- terra::rast(r, nlyrs = length(probs))
  terra::values(out) <- row_q(terra::values(r), probs)
  out
}

wmean <- function(rr, w, min_w) {
  num <- 0
  den <- 0
  for (k in seq_along(rr)) {
    ok <- !is.na(rr[[k]])
    num <- num + w[k] * terra::ifel(ok, rr[[k]], 0)
    den <- den + w[k] * ok
  }
  terra::ifel(den > 0 & den >= min_w * sum(w), num / den, NA)
}

read_blocks <- function(blocks, reg, w = NULL) {
  bt <- if (length(blocks) && file.exists(blocks)) utils::read.csv(blocks, stringsAsFactors = FALSE) else
    data.frame(component = character(), block = character(), label = character(), weight = numeric())
  k <- unique(reg[reg$component %in% COMPONENTS, c("component", "block")])
  k <- k[!paste(k$component, k$block) %in% paste(bt$component, bt$block), ]
  if (nrow(k)) bt <- rbind(bt, data.frame(component = k$component, block = k$block, label = k$block, weight = 1))
  bt$key <- paste("b", bt$component, bt$block, sep = ".")
  if (length(w)) {
    i <- match(names(w), bt$key)
    bt$weight[i[!is.na(i)]] <- as.numeric(w[!is.na(i)])
  }
  bt
}

# two-level weighted mean: blocks of indicators (min_w within a block), then
# the available blocks
cmean <- function(rr, a, bt, min_w) {
  b <- bt[bt$weight > 0 & bt$block %in% a$block, ]
  if (!nrow(b)) stop(a$component[1], ": no block with weight > 0.")
  bl <- lapply(b$block, function(k) { i <- which(a$block == k); wmean(rr[i], a$weight[i], min_w) })
  wmean(bl, b$weight, 0)
}

sfx <- function(scn) ifelse(scn %in% c("base", "all"), "", paste0("_", scn))


make_components <- function(register, indicator_files, periods, models, scns = "base",
                            w = NULL, out_dir = "data/processed/components",
                            ind_dir = "data/processed/indicators", min_w = 0.5,
                            blocks = "R/30_indicators/block_weights.csv") {
  force(indicator_files)
  reg <- read_indicator_register(register, syms = FALSE, alternatives = TRUE)
  reg$weight[!reg$active] <- 0
  bt <- read_blocks(blocks, reg[reg$component %in% COMPONENTS, ], w)
  if (length(w)) {
    if (is.null(names(w))) stop("w must be named.")
    bad <- setdiff(names(w), c(reg$id, bt$key))
    if (length(bad)) stop("Unknown ids in w: ", paste(bad, collapse = ", "))
    k <- names(w) %in% reg$id
    reg$weight[match(names(w)[k], reg$id)] <- as.numeric(w[k])
  }
  reg <- reg[reg$component %in% COMPONENTS & reg$weight > 0, ]
  reg$scn <- has_scn(reg$src)
  dir.create(file.path(out_dir, "gcm"), recursive = TRUE, showWarnings = FALSE)
  gdal <- c("COMPRESS=DEFLATE", "TILED=YES")
  hp <- periods[grepl("^hist", periods)]
  pers <- c(hp, setdiff(periods, hp))

  out <- character()
  for (s in unique(reg$subrisk)) {
    tab <- list()
    for (cp in COMPONENTS) {
      a <- reg[reg$subrisk == s & reg$component == cp, ]
      if (!nrow(a)) stop("Sub-risk ", s, " has no active ", cp, " indicators.")
      dyn <- any(a$temporal == "nex")
      b <- bt[bt$component == cp, ]
      row <- function(sc, f) data.frame(subrisk = s, component = cp, scenario = sc, dynamic = dyn,
                                        file = f, indicators = paste(a$id, collapse = ";"),
                                        weights = paste(a$weight, collapse = ";"),
                                        blocks = paste(a$block, collapse = ";"),
                                        block_weights = paste(b$block, b$weight, sep = ":", collapse = ";"))
      if (!dyn) {
        for (sc in if (any(a$scn)) scns else "all") {
          sf <- file.path(ind_dir, cp, paste0(a$id, "_score", ifelse(a$scn, sfx(sc), ""), ".tif"))
          f <- file.path(out_dir, paste0(s, "_", cp, "_index", sfx(sc), ".tif"))
          x <- cmean(lapply(sf, function(z) terra::rast(z)[[1]]), a, b, min_w)
          names(x) <- "baseline"
          terra::writeRaster(x, f, overwrite = TRUE, datatype = "FLT4S", gdal = gdal)
          out <- c(out, f)
          tab[[paste(cp, sc)]] <- row(sc, f)
        }
        next
      }
      if (any(a$scn)) stop(cp, ": scenario indicators in a NEX component are not supported.")
      sf <- file.path(ind_dir, cp, paste0(a$id, "_score.tif"))
      ens <- list()
      for (p in pers) {
        rr <- lapply(seq_len(nrow(a)), function(k) {
          if (a$temporal[k] == "static") return(terra::rast(sf[k])[[1]])
          read_gcm_scores(file.path(ind_dir, cp, "gcm", paste0(a$id[k], "_score_", p, ".tif")))
        })
        g <- terra::rast(lapply(models, function(m) {
          cmean(lapply(rr, function(z) if (terra::nlyr(z) > 1) z[[m]] else z), a, b, min_w)
        }))
        names(g) <- models
        f <- file.path(out_dir, "gcm", paste0(s, "_", cp, "_index_", p, ".tif"))
        terra::writeRaster(round(g * GCM_SCALE), f, overwrite = TRUE, datatype = "INT2U",
                           gdal = c(gdal, "PREDICTOR=2"))
        out <- c(out, f)
        e <- ens_stats(g)
        names(e) <- paste0(p, c("_median", "_p10", "_p90"))
        ens[[p]] <- e
      }
      f <- file.path(out_dir, paste0(s, "_", cp, "_index_ensemble.tif"))
      terra::writeRaster(terra::rast(unname(ens)), f, overwrite = TRUE, datatype = "FLT4S", gdal = gdal)
      out <- c(out, f)
      tab[[cp]] <- row("all", f)
    }
    f <- file.path(out_dir, paste0(s, "_components.csv"))
    tab <- do.call(rbind, tab)
    tab$min_w <- min_w
    utils::write.csv(tab, f, row.names = FALSE)
    out <- c(out, f)
  }
  out
}


make_risk <- function(component_files, periods, models, method = "geomean",
                      q_high = 0.8, out_dir = "data/processed/risk") {
  if (!method %in% c("geomean", "product", "mean")) stop("Unknown risk method: ", method)
  fun <- switch(method,
                geomean = function(h, v, e) (h * v * e)^(1 / 3),
                product = function(h, v, e) h * v * e,
                mean    = function(h, v, e) (h + v + e) / 3)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  gdal <- c("COMPRESS=DEFLATE", "TILED=YES")
  hp <- periods[grepl("^hist", periods)]
  pers <- c(hp, setdiff(periods, hp))

  out <- character()
  for (cf in component_files[grepl("_components\\.csv$", component_files)]) {
    tab <- utils::read.csv(cf, stringsAsFactors = FALSE)
    if (!"scenario" %in% names(tab)) tab$scenario <- "all"
    s <- tab$subrisk[1]
    cdir <- dirname(cf)
    scns <- unique(c("base", setdiff(tab$scenario, "all")))
    comp <- function(cp, p, sc) {
      x <- tab[tab$component == cp & tab$scenario %in% c(sc, "all"), ]
      if (nrow(x) != 1) stop(cp, ": expected one component file for scenario ", sc)
      if (!x$dynamic) return(terra::rast(x$file)[[1]])
      read_gcm_scores(file.path(cdir, "gcm", paste0(s, "_", cp, "_index_", p, ".tif")))
    }
    rk <- lapply(stats::setNames(scns, scns), function(sc) list())
    for (p in pers) {
      h <- comp("hazard", p, "base")
      for (sc in scns) {
        rk[[sc]][[p]] <- fun(h, comp("vulnerability", p, sc), comp("exposure", p, sc))
      }
    }
    ens <- lapply(rk, function(x) lapply(x, ens_stats))
    thr <- stats::quantile(terra::values(ens$base[[hp]][[1]], mat = FALSE), q_high,
                           na.rm = TRUE, names = FALSE)
    fs <- character()
    for (sc in scns) {
      lay <- lapply(pers, function(p) {
        x <- c(ens[[sc]][[p]], 100 * terra::mean(rk[[sc]][[p]] >= thr))
        names(x) <- paste0(p, c("_median", "_p10", "_p90", "_high_share"))
        x
      })
      f <- file.path(out_dir, paste0(s, "_risk_ensemble", sfx(sc), ".tif"))
      terra::writeRaster(terra::rast(lay), f, overwrite = TRUE, datatype = "FLT4S", gdal = gdal)
      fs <- c(fs, f)
    }
    fset <- file.path(out_dir, paste0(s, "_risk_settings.csv"))
    utils::write.csv(data.frame(subrisk = s, scenario = scns, method = method, q_high = q_high,
                                threshold = thr, threshold_ref = "base", hist_period = hp,
                                n_models = length(models), file = fs), fset, row.names = FALSE)
    out <- c(out, fs, fset)
  }
  out
}


summarise_scenarios <- function(component_files, risk_files, alien_file, households, out) {
  set <- utils::read.csv(risk_files[grepl("_risk_settings\\.csv$", risk_files)][1],
                         stringsAsFactors = FALSE)
  ct <- utils::read.csv(component_files[grepl("_components\\.csv$", component_files)][1],
                        stringsAsFactors = FALSE)
  thr <- set$threshold[1]
  catch <- !is.na(terra::values(terra::rast(alien_file)[[1]], mat = FALSE))
  hh <- terra::values(terra::rast(households)[[1]], mat = FALSE)
  hh[is.na(hh)] <- 0
  vf <- function(sc) ct$file[ct$component == "vulnerability" & ct$scenario %in% c(sc, "all")]
  rows <- list()
  for (j in seq_len(nrow(set))) {
    sc <- set$scenario[j]
    v <- terra::values(terra::rast(vf(sc))[[1]], mat = FALSE)
    r <- terra::rast(set$file[j])
    for (p in unique(sub("_(median|p10|p90|high_share)$", "", names(r)))) {
      rm <- terra::values(r[[paste0(p, "_median")]], mat = FALSE)
      hi <- !is.na(rm) & rm >= thr
      doms <- list(study_area = rep(TRUE, length(rm)))
      if (any(!catch & !is.na(v))) doms$catchment_alien <- catch
      for (dom in names(doms)) {
        k <- doms[[dom]]
        ok <- k & !is.na(rm)
        rows[[length(rows) + 1]] <- data.frame(
          scenario = sc, ssp = if (grepl("ssp", p)) sub(".*_(ssp\\d+)$", "\\1", p) else "historical",
          period = sub("_ssp\\d+$", "", p), domain = dom, n_cells = sum(ok),
          mean_v = mean(v[k], na.rm = TRUE), mean_risk = mean(rm[ok]),
          high_share = mean(hi[ok]), households = sum(hh[ok]), households_high = sum(hh[ok & hi]))
      }
    }
  }
  tab <- do.call(rbind, rows)
  tab$households_high_share <- tab$households_high / tab$households
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(tab, out, row.names = FALSE)
  out
}


indicator_influence <- function(register, component_files, out, min_w = 0.5,
                                ind_dir = "data/processed/indicators",
                                blocks = "R/30_indicators/block_weights.csv") {
  force(component_files)
  reg <- read_indicator_register(register, syms = FALSE, alternatives = FALSE)
  reg <- reg[reg$component %in% COMPONENTS & reg$weight > 0, ]
  bt <- read_blocks(blocks, reg)
  vm <- function(cp, ids, w) {
    b <- bt[bt$component == cp & bt$weight > 0 & bt$block %in% reg$block[match(ids, reg$id)], ]
    num <- den <- 0
    for (k in seq_len(nrow(b))) {
      i <- ids[reg$block[match(ids, reg$id)] == b$block[k]]
      if (!length(i)) next
      wi <- w[i]
      x <- S[, i, drop = FALSE]
      n0 <- rowSums(sweep(ifelse(is.na(x), 0, x), 2, wi, `*`))
      d0 <- rowSums(sweep(!is.na(x), 2, wi, `*`))
      bv <- ifelse(d0 > 0 & d0 >= min_w * sum(wi), n0 / d0, NA)
      ok <- !is.na(bv)
      num <- num + b$weight[k] * ifelse(ok, bv, 0)
      den <- den + b$weight[k] * ok
    }
    ifelse(den > 0, num / den, NA)
  }
  top <- function(x) x >= stats::quantile(x, 0.8, na.rm = TRUE)
  rows <- list()
  for (cp in COMPONENTS) {
    a <- reg[reg$component == cp, ]
    S <- sapply(seq_len(nrow(a)), function(i) {
      r <- terra::rast(file.path(ind_dir, cp, paste0(a$id[i], "_score.tif")))
      terra::values(r[[if (a$temporal[i] == "nex") grep("^hist", names(r))[1] else 1]], mat = FALSE)
    })
    colnames(S) <- a$id
    w <- stats::setNames(a$weight, a$id)
    C <- vm(cp, a$id, w)
    b <- bt[bt$component == cp & bt$weight > 0 & bt$block %in% a$block, ]
    for (i in seq_len(nrow(a))) {
      bw <- b$weight[b$block == a$block[i]] / sum(b$weight)
      ew <- bw * a$weight[i] / sum(a$weight[a$block == a$block[i]])
      ok <- !is.na(S[, i]) & !is.na(C)
      c1 <- if (nrow(a) > 1) vm(cp, a$id[-i], w[-i]) else rep(NA_real_, length(C))
      rows[[length(rows) + 1]] <- data.frame(
        component = cp, block = a$block[i], id = a$id[i], nominal_weight = ew,
        spearman = stats::cor(S[ok, i], C[ok], method = "spearman"),
        variance_share = ew * stats::cov(S[ok, i], C[ok]) / stats::var(C[ok]),
        loo_spearman = suppressWarnings(stats::cor(C, c1, method = "spearman", use = "complete.obs")),
        loo_top20_overlap = if (all(is.na(c1))) NA else mean(top(c1)[top(C) & !is.na(C) & !is.na(c1)]),
        n_cells = sum(ok), period = if (any(a$temporal == "nex")) "hist (ensemble-median scores)" else "static, base")
    }
  }
  tab <- do.call(rbind, rows)
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(tab, out, row.names = FALSE)
  out
}
