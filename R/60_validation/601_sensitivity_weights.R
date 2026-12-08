# ============================================================================
# 601_sensitivity_weights.R
#
# First-pass sensitivity of SR1 risk to the composite structure (base
# invasives scenario). Stage-30 scores are combined in memory with the
# stage 40-50 rules (two-level block means with COMP_MIN_W inside blocks,
# hazard per GCM rounded to 1e-4, risk per GCM = geometric mean, median
# across GCMs), so each variant takes seconds instead of a pipeline run.
#   0. Check: the register variant reproduces the pipeline's median risk.
#   1. Variants: block shares 0.3-0.7 in V (household vs land) and E
#      (people vs assets); each alternative indicator swapped in; V and/or
#      E blocks rescaled to 0-1 over the catchment before combining.
#   2. Per variant and period (hist, late SSP2-4.5, late SSP5-8.5):
#      Spearman with the register risk, share of the register's top-20%
#      cells that stay in the top 20%, share of cells at or above the
#      variant's own historical high-risk threshold, share of agricultural
#      households in those cells. Thresholds 0.75 / 0.8 / 0.85 for the
#      register variant.
#   3. Hotspot stability: per cell, share of variants with historical
#      median risk in the top 20%.
# Writes outputs/tables/sensitivity_weights.csv,
# outputs/maps/sensitivity_top20_frequency.tif and .png (target
# sensitivity_weights; the map 701 shows the frequency as "Hotspot
# stability (weights)").
# ============================================================================

library(terra)

for (f in list.files("R/functions", full.names = TRUE)) source(f)

reg_csv <- "R/30_indicators/indicator_register.csv"
blk_csv <- "R/30_indicators/block_weights.csv"
ind_dir <- "data/processed/indicators"
pers    <- c("hist_1981_2014", "late_2071_2100_ssp245", "late_2071_2100_ssp585")
shares  <- c(0.3, 0.4, 0.6, 0.7)
qs      <- c(0.75, 0.8, 0.85)
out_csv <- "outputs/tables/sensitivity_weights.csv"
out_tif <- "outputs/maps/sensitivity_top20_frequency.tif"

ct    <- read.csv("data/processed/components/water_insecurity_components.csv", stringsAsFactors = FALSE)
set   <- read.csv("data/processed/risk/water_insecurity_risk_settings.csv", stringsAsFactors = FALSE)
min_w <- ct$min_w[1]
q0    <- set$q_high[1]
tmpl  <- rast("data/processed/template/cra_template_1km.tif")
cel   <- which(!is.na(values(tmpl, mat = FALSE)))
reg <- as.data.frame(read_indicator_register(reg_csv, syms = FALSE, alternatives = TRUE))
hh  <- values(rast(reg$src[reg$id == "agricultural_households"]), mat = FALSE)[cel]
hh[is.na(hh)] <- 0
reg <- reg[reg$component %in% COMPONENTS, ]
bt  <- read_blocks(blk_csv, reg)
w0  <- c(setNames(ifelse(reg$active, reg$weight, 0), reg$id), setNames(bt$weight, bt$key))
mods <- sort(unique(read.csv("data/processed/hazard/manifests/nex_ensemble_models_used.csv")$model))

# scores: static (cells) and per-GCM hazard (cells x models, per period)
st <- reg$id[reg$temporal == "static"]
S  <- sapply(st, function(id) values(rast(file.path(ind_dir, reg$component[reg$id == id],
                                                    paste0(id, "_score.tif")))[[1]], mat = FALSE)[cel])
nx <- reg$id[reg$temporal == "nex"]
G  <- lapply(setNames(pers, pers), function(p) lapply(setNames(nx, nx), function(id)
  values(read_gcm_scores(file.path(ind_dir, "hazard", "gcm", paste0(id, "_score_", p, ".tif")))[[mods]],
         mat = TRUE)[cel, , drop = FALSE]))

wm <- function(x, w, mw) {
  n <- 0; d <- 0
  for (k in seq_along(x)) { ok <- !is.na(x[[k]]); n <- n + w[k] * ifelse(ok, x[[k]], 0); d <- d + w[k] * ok }
  ifelse(d > 0 & d >= mw * sum(w), n / d, NA)
}
rs <- function(x) (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
cmp <- function(cp, w, X, resc = FALSE) {
  a <- reg[reg$component == cp & w[reg$id] > 0, ]
  b <- bt[bt$component == cp & w[bt$key] > 0 & bt$block %in% a$block, ]
  bl <- lapply(b$block, function(k) {
    i <- a$id[a$block == k]
    v <- wm(lapply(i, function(id) X[[id]]), w[i], min_w)
    if (resc) rs(v) else v
  })
  wm(bl, w[b$key], 0)
}
risk <- function(w, resc = c(V = FALSE, E = FALSE)) {
  sl <- lapply(setNames(st, st), function(id) S[, id])
  v <- cmp("vulnerability", w, sl, resc[["V"]])
  e <- cmp("exposure", w, sl, resc[["E"]])
  lapply(G, function(g) {
    h <- sapply(seq_along(mods), function(m) {
      x <- c(lapply(g, function(z) z[, m]), sl)
      round(cmp("hazard", w, x) * GCM_SCALE) / GCM_SCALE
    })
    apply((h * v * e)^(1 / 3), 1, stats::median, na.rm = TRUE)
  })
}

# 0. Check against the pipeline ---------------------------------------------
r0 <- risk(w0)
pr <- rast(set$file[set$scenario == "base"])
chk <- sapply(pers, function(p) max(abs(r0[[p]] - values(pr[[paste0(p, "_median")]], mat = FALSE)[cel]), na.rm = TRUE))
print(signif(chk, 3))
if (any(chk > 1e-4)) stop("In-memory risk differs from the pipeline: ", paste(signif(chk, 3), collapse = ", "))

# 1. Variants ---------------------------------------------------------------
vs <- list(list(name = "register", group = "register", w = w0))
blk <- function(cp, b1, b2, s) { w <- w0; w[paste("b", cp, b1, sep = ".")] <- 1 - s; w[paste("b", cp, b2, sep = ".")] <- s; w }
for (s in shares) {
  vs[[length(vs) + 1]] <- list(name = sprintf("V household share %.1f", s), group = "block weights", w = blk("vulnerability", "land", "household", s))
  vs[[length(vs) + 1]] <- list(name = sprintf("E people share %.1f", s), group = "block weights", w = blk("exposure", "assets", "people", s))
}
for (a in reg$id[!reg$active & !is.na(reg$alt_of)]) {
  w <- w0; w[strsplit(reg$alt_of[reg$id == a], ";")[[1]]] <- 0; w[a] <- 1
  vs[[length(vs) + 1]] <- list(name = paste("alternative:", a), group = "alternatives", w = w)
}
for (r in list(c(V = TRUE, E = FALSE), c(V = FALSE, E = TRUE), c(V = TRUE, E = TRUE)))
  vs[[length(vs) + 1]] <- list(name = paste("rescaled blocks:", paste(names(r)[r], collapse = "+")),
                               group = "rescaled blocks", w = w0, resc = r)

# 2. Metrics ----------------------------------------------------------------
top <- function(x, q = 0.8) !is.na(x) & x >= stats::quantile(x, q, na.rm = TRUE)
res <- list(); hot <- list()
for (v in vs) {
  rk <- if (identical(v$name, "register")) r0 else risk(v$w, if (is.null(v$resc)) c(V = FALSE, E = FALSE) else v$resc)
  thr <- stats::quantile(rk[[pers[1]]], q0, na.rm = TRUE)
  hot[[v$name]] <- top(rk[[pers[1]]], q0)
  for (p in pers) {
    hi <- !is.na(rk[[p]]) & rk[[p]] >= thr
    res[[length(res) + 1]] <- data.frame(
      variant = v$name, group = v$group, period = p, q_high = q0,
      spearman = cor(rk[[p]], r0[[p]], method = "spearman", use = "complete.obs"),
      top20_kept = mean(top(rk[[p]])[top(r0[[p]])]),
      high_share = mean(hi[!is.na(rk[[p]])]), households_high = sum(hh[hi]) / sum(hh))
  }
}
for (q in setdiff(qs, q0)) {
  thr <- stats::quantile(r0[[pers[1]]], q, na.rm = TRUE)
  for (p in pers) {
    hi <- !is.na(r0[[p]]) & r0[[p]] >= thr
    res[[length(res) + 1]] <- data.frame(
      variant = sprintf("threshold q %.2f", q), group = "threshold", period = p, q_high = q,
      spearman = 1, top20_kept = 1, high_share = mean(hi[!is.na(r0[[p]])]), households_high = sum(hh[hi]) / sum(hh))
  }
}
tab <- do.call(rbind, res)
tab[, 5:8] <- round(tab[, 5:8], 4)
dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
write.csv(tab, out_csv, row.names = FALSE)
print(tab[tab$period == pers[1], c("variant", "spearman", "top20_kept", "households_high")], row.names = FALSE)

# 3. Hotspot stability --------------------------------------------------------
fq <- rowMeans(do.call(cbind, hot))
out <- rast(tmpl); values(out) <- NA; out[cel] <- fq
names(out) <- "share_of_variants_in_top20"
dir.create(dirname(out_tif), recursive = TRUE, showWarnings = FALSE)
writeRaster(out, out_tif, overwrite = TRUE, gdal = c("COMPRESS=DEFLATE"))
cat(sprintf("Cells in the top 20%% in every variant: %d; in none: %d; in some: %d (of %d variants)\n",
            sum(fq == 1), sum(fq == 0), sum(fq > 0 & fq < 1), length(hot)))
png(sub("\\.tif$", ".png", out_tif), width = 1600, height = 1600, res = 200)
plot(out, main = "Share of sensitivity variants with historical risk in the top 20%",
     col = hcl.colors(10, "YlOrRd", rev = TRUE), range = c(0, 1))
lines(project(vect(CRA_BOUNDARIES[["catchment"]]), crs(out)))
dev.off()
