# ============================================================================
# 702_check_visualisation_map_engine.R
#
# Checks the composite engine of the 701 map against the R pipeline. The map
# is opened in headless Chromium (chromote); window.CRA.dump() returns the
# full-map arrays (hazard median/P10/P90, V, E, risk median/P10/P90, high
# share) for a period, invasives scenario and weights.
#   1. Register weights, every scenario x period: JS vs the stage 40-50
#      rasters (max abs diff, NA pattern, high share mismatches).
#   2. One random set of indicator and block weights, and two sets of
#      alternative indicators (register alt_of, e.g. grazing_capacity for
#      stocking_pressure): R rebuilt with make_components(w = ...) and
#      make_risk() in a temporary folder, compared with JS for every
#      scenario x period.
#   3. Scenario sanity on the R rasters: all_clr V <= base V <= rip_inv V,
#      and V and risk identical across scenarios outside the catchment.
#   4. Timing: cold full recompute (incl. the historical threshold) and a
#      weight change with cached hazard scores.
# Writes outputs/checks/map_engine_check.csv and map_engine_timing.csv.
# ============================================================================

library(terra)
library(chromote)
library(jsonlite)

for (f in list.files("R/functions", full.names = TRUE)) source(f)

html  <- normalizePath("outputs/maps/umzimvubu_cra_indicators_leaflet.html", winslash = "/")
reg   <- "R/30_indicators/indicator_register.csv"
cdir  <- "data/processed/components"
set   <- read.csv("data/processed/risk/water_insecurity_risk_settings.csv", stringsAsFactors = FALSE)
scns  <- set$scenario
model <- sort(unique(read.csv("data/processed/hazard/manifests/nex_ensemble_models_used.csv")$model))
haz   <- rast(file.path(cdir, "water_insecurity_hazard_index_ensemble.tif"))
pers  <- unique(sub("_(median|p10|p90)$", "", names(haz)))
alien <- !is.na(values(rast("data/processed/vulnerability/alien_trees/alien_tree_cover_MapWAPS2023_1km.tif"),
                       mat = FALSE))
tol   <- 1e-4
dir.create("outputs/checks", showWarnings = FALSE)

b <- ChromoteSession$new(width = 1200, height = 900)
b$Page$navigate(paste0("file:///", html))
for (i in 1:120) {
  ok <- tryCatch(b$Runtime$evaluate("!!(window.CRA && window.CRA.EN)")$result$value, error = function(e) FALSE)
  if (isTRUE(ok)) break
  Sys.sleep(1)
}
if (!isTRUE(ok)) stop("Map did not load in headless Chromium: ", html)

js <- function(x) b$Runtime$evaluate(x, returnByValue = TRUE, awaitPromise = TRUE, timeout = 6e5)$result$value
dec <- function(s) { r <- base64_dec(s); readBin(r, "double", n = length(r) / 8, size = 8, endian = "little") }
dump <- function(p, s, w = NULL) {
  x <- js(sprintf("JSON.stringify(window.CRA.dump(%s, %s, %s))", toJSON(p, auto_unbox = TRUE),
                  toJSON(s, auto_unbox = TRUE), if (is.null(w)) "null" else toJSON(as.list(w), auto_unbox = TRUE)))
  x <- fromJSON(x)
  c(list(ms = x$ms, thr = x$thr), lapply(x[setdiff(names(x), c("ms", "thr"))], dec))
}

cmpv <- function(j, r, what, hs = FALSE) {
  na <- xor(is.na(j), is.na(r))
  d  <- abs(j - r)
  data.frame(what = what, n = sum(!is.na(r)), na_mismatch = sum(na),
             max_abs = if (all(is.na(d))) NA else max(d, na.rm = TRUE),
             n_gt_tol = sum(d > tol, na.rm = TRUE),
             hs_mismatch = if (hs) sum(d > 1e-6, na.rm = TRUE) else NA)
}

compare <- function(rdir, cdir2, w = NULL, label) {
  st <- read.csv(file.path(rdir, "water_insecurity_risk_settings.csv"), stringsAsFactors = FALSE)
  ct <- read.csv(file.path(cdir2, "water_insecurity_components.csv"), stringsAsFactors = FALSE)
  hz <- rast(file.path(cdir2, "water_insecurity_hazard_index_ensemble.tif"))
  cf <- function(cp, s) ct$file[ct$component == cp & ct$scenario %in% c(s, "all")]
  out <- list()
  for (s in scns) {
    rk <- rast(st$file[st$scenario == s])
    v  <- values(rast(cf("vulnerability", s)), mat = FALSE)
    e  <- values(rast(cf("exposure", s)), mat = FALSE)
    for (p in pers) {
      j <- dump(p, s, w)
      rv <- function(l) values(rk[[paste0(p, "_", l)]], mat = FALSE)
      hv <- function(l) values(hz[[paste0(p, "_", l)]], mat = FALSE)
      tab <- rbind(
        cmpv(j$median, rv("median"), "risk_median"), cmpv(j$p10, rv("p10"), "risk_p10"),
        cmpv(j$p90, rv("p90"), "risk_p90"), cmpv(j$high_share, rv("high_share"), "high_share", TRUE),
        cmpv(j$h_median, hv("median"), "hazard_median"), cmpv(j$h_p10, hv("p10"), "hazard_p10"),
        cmpv(j$h_p90, hv("p90"), "hazard_p90"), cmpv(j$v, v, "vulnerability"), cmpv(j$e, e, "exposure"))
      tab$thr_diff <- abs(j$thr - st$threshold[1])
      out[[length(out) + 1]] <- cbind(test = label, scenario = s, period = p, tab)
    }
  }
  do.call(rbind, out)
}

# 1. Register weights --------------------------------------------------------
res <- list(compare("data/processed/risk", cdir, NULL, "register"))

# 2. Random weights and alternative indicators (R rebuilt with the override) --
rg <- read_indicator_register(reg, syms = FALSE, alternatives = TRUE)
rg <- rg[rg$component %in% COMPONENTS, ]
bt <- read_blocks("R/30_indicators/block_weights.csv", rg)
w0 <- c(setNames(ifelse(rg$active, rg$weight, 0), rg$id), setNames(bt$weight, bt$key))
set.seed(702)
wr <- w0
wr[rg$id[rg$active]] <- sample(seq(0, 5, 0.5), sum(rg$active), replace = TRUE)
wr[bt$key] <- sample(seq(0.5, 5, 0.5), nrow(bt), replace = TRUE)
for (k in unique(paste(rg$component, rg$block))) {
  i <- rg$id[paste(rg$component, rg$block) == k & rg$active]
  if (all(wr[i] == 0)) wr[i[1]] <- 1
}
alt <- function(sw) { w <- w0; for (a in names(sw)) { w[strsplit(sw[[a]], ";")[[1]]] <- 0; w[a] <- 1 }; w }
alt_of <- setNames(rg$alt_of, rg$id)
sets <- list(
  random_1 = wr,
  alternatives_1 = alt(alt_of[c("grazing_capacity", "alien_riparian", "unimproved_water_2011",
                                "settlement_households")]),
  alternatives_2 = alt(alt_of[c("biomass_gpp", "annual_rainfall")])
)
for (k in names(sets)) {
  w   <- sets[[k]]
  tmp <- file.path(tempdir(), k)
  cf  <- make_components(reg, character(), pers, model, scns = scns, w = w,
                         out_dir = file.path(tmp, "components"))
  make_risk(cf, pers, model, method = set$method[1], q_high = set$q_high[1],
            out_dir = file.path(tmp, "risk"))
  r <- compare(file.path(tmp, "risk"), file.path(tmp, "components"), w, k)
  r$weights <- paste(names(w), w, sep = ":", collapse = ",")
  res[[length(res) + 1]] <- r
}
res <- do.call(rbind, lapply(res, function(x) { if (is.null(x$weights)) x$weights <- ""; x }))
write.csv(res, "outputs/checks/map_engine_check.csv", row.names = FALSE)

agg <- aggregate(cbind(max_abs, na_mismatch, n_gt_tol, hs_mismatch, thr_diff) ~ test + what,
                 data = transform(res, hs_mismatch = ifelse(is.na(hs_mismatch), 0, hs_mismatch)),
                 FUN = max, na.action = na.pass)
print(agg, row.names = FALSE)

# 3. Scenario sanity (R rasters) ---------------------------------------------
ct <- read.csv(file.path(cdir, "water_insecurity_components.csv"), stringsAsFactors = FALSE)
vv <- sapply(scns, function(s) values(rast(ct$file[ct$component == "vulnerability" & ct$scenario == s]), mat = FALSE))
rr <- lapply(setNames(scns, scns), function(s) values(rast(set$file[set$scenario == s]), mat = TRUE))
eq <- function(a, b) all((is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b))
san <- data.frame(
  check = c("all_clr V <= base V", "rip_inv V >= base V", "rip_clr V <= base V",
            "V identical outside catchment", "risk identical outside catchment"),
  ok = c(all(vv[, "all_clr"] <= vv[, "base"] + 1e-7, na.rm = TRUE),
         all(vv[, "rip_inv"] >= vv[, "base"] - 1e-7, na.rm = TRUE),
         all(vv[, "rip_clr"] <= vv[, "base"] + 1e-7, na.rm = TRUE),
         all(sapply(scns[-1], function(s) eq(vv[!alien, s], vv[!alien, "base"]))),
         all(sapply(scns[-1], function(s) eq(rr[[s]][!alien, ], rr$base[!alien, ])))))
print(san, row.names = FALSE)

# 4. Timing ----------------------------------------------------------------
tm <- function(expr) js(sprintf("(function(){var t=performance.now(); %s; return performance.now()-t;})()", expr))
p  <- tail(pers, 1)
timing <- data.frame(
  step = c("cold: period + threshold, base", "scenario change (cached hazard)",
           "V weight change", "H weight change", "draw risk median (incl. canvas)"),
  ms = c(tm(sprintf("CRA.EN.clear(); CRA.dump('%s','base')", p)),
         tm(sprintf("CRA.dump('%s','rip_inv')", p)),
         tm(sprintf("CRA.W.old_fields = 2; CRA.dump('%s','rip_inv')", p)),
         tm(sprintf("CRA.W.cdd = 2; CRA.dump('%s','rip_inv')", p)),
         tm("CRA.st.id='cmp:risk'; CRA.st.kind='cmp'; CRA.st.stat='median'; CRA.draw()")))
print(timing, row.names = FALSE)
write.csv(timing, "outputs/checks/map_engine_timing.csv", row.names = FALSE)
write.csv(san, "outputs/checks/scenario_sanity.csv", row.names = FALSE)
b$close()
