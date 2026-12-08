# ============================================================================
# 703_check_visualisation_water_points.R
#
# Checks the map's water point check (701) against R in headless Chromium
# (chromote), for a set of test points spread over the catchment:
#   1. UTM projection: JS transverse Mercator vs terra::project (metres).
#   2. Flow: the JS D8 accumulation and the size of the unlimited upslope
#      area vs the WhiteboxTools accumulation (214) at the snapped cell.
#   3. Alien counts within 250 m / 500 m / 1 km and upslope within 5 km:
#      JS sums vs R sums of the 100 m counts (209) over the same cells.
#   4. 1 km cell: JS risk (historical median) per invasives scenario vs the
#      stage-50 rasters.
# Writes outputs/checks/water_point_check.csv.
# ============================================================================

library(terra)
library(chromote)
library(jsonlite)

html <- normalizePath("outputs/maps/umzimvubu_cra_indicators_leaflet.html", winslash = "/")
ptr  <- rast("data/processed/nbs/dem/d8_pointer_100m.tif")
acc  <- rast("data/processed/nbs/dem/d8_accumulation_100m.tif")
cnt  <- extend(rast("data/processed/vulnerability/alien_trees/alien_counts_100m.tif"), ptr)
set  <- read.csv("data/processed/risk/water_insecurity_risk_settings.csv", stringsAsFactors = FALSE)
pts  <- data.frame(name = c("Mount Frere", "Matatiele", "Mount Ayliff area", "Cedarville", "Tsitsa upper", "Kokstad"),
                   lat = c(-30.905, -30.335, -31.255, -30.385, -31.005, -30.545),
                   lon = c(28.985, 28.805, 29.385, 29.045, 28.455, 29.425))
mx  <- project(vect(xyFromCell(acc, which.max(values(acc, mat = FALSE))), crs = crs(acc)), "EPSG:4326")
pts <- rbind(pts, data.frame(name = "Catchment outlet (largest flow)", lat = crds(mx)[, 2], lon = crds(mx)[, 1]))

b <- ChromoteSession$new(width = 1200, height = 900)
b$Page$navigate(paste0("file:///", html))
for (i in 1:120) {
  ok <- tryCatch(b$Runtime$evaluate("!!(window.CRA && window.CRA.wp)")$result$value, error = function(e) FALSE)
  if (isTRUE(ok)) break
  Sys.sleep(1)
}
if (!isTRUE(ok)) stop("Map or water point data did not load: ", html)
js <- function(x) b$Runtime$evaluate(x, returnByValue = TRUE, awaitPromise = TRUE, timeout = 6e5)$result$value
js("CRA.wp.load().then(function() { return 1; })")

xy  <- crds(project(vect(pts, geom = c("lon", "lat"), crs = "EPSG:4326"), crs(ptr)))
nc  <- ncol(ptr)
cv  <- values(cnt, mat = TRUE)
av  <- values(acc, mat = FALSE)
cellR <- function(k) k + 1
res <- list()
for (i in seq_len(nrow(pts))) {
  q <- sprintf("(function(){ var w = CRA.wp, e = w.tm.fwd(%f, %f); w.opt.snap = true; w.opt.d = 5000; var o = w.ev(%f, %f), a = w.acc();
    var t0 = performance.now(), all = w.up(o.ks, Infinity).length, ms = performance.now() - t0, d = function(m) { return w.disc(o.k, m); };
    return JSON.stringify({e: e, k: o.k, ks: o.ks, acc: a[o.ks], all: all, up: o.up, r250: d(250), r500: d(500), r1000: d(1000),
      ms: ms, s: [d(250), d(500), d(1000), o.up].map(function(c) { return w.sum(c); }), risk: o.cell ? o.cell.r : null, p: o.cell ? o.cell.p : null, kc: o.cell ? o.cell.k : null}); })()",
    pts$lon[i], pts$lat[i], pts$lat[i], pts$lon[i])
  o <- fromJSON(js(q))
  sm <- function(ks) colSums(cv[cellR(ks), , drop = FALSE], na.rm = TRUE)
  rr <- lapply(list(r250 = o$r250, r500 = o$r500, r1000 = o$r1000, up5km = o$up), sm)
  js_s <- o$s
  dif <- max(sapply(seq_along(rr), function(j) max(abs(unlist(js_s[j, c("mapped", "alien", "alien_plant", "alien_riparian", "rip_plant", "rip_conv")]) -
                                                        rr[[j]][c("mapped", "alien", "alien_plant", "alien_riparian", "rip_plant", "rip_conv")]))))
  rk <- sapply(names(o$risk), function(s) {
    r <- rast(set$file[set$scenario == s])[[paste0(o$p, "_median")]]
    abs(o$risk[[s]] - values(r, mat = FALSE)[o$kc + 1])
  })
  res[[i]] <- data.frame(point = pts$name[i], utm_err_m = sqrt(sum((o$e - xy[i, ])^2)),
                         k_match = o$k + 1 == cellFromXY(ptr, xy[i, , drop = FALSE]),
                         snapped_m = 100 * sqrt(((o$ks %/% nc) - (o$k %/% nc))^2 + ((o$ks %% nc) - (o$k %% nc))^2),
                         acc_js = o$acc, acc_wbt = av[o$ks + 1], upslope_all = o$all,
                         upslope_5km_cells = length(o$up), trace_all_ms = round(o$ms), max_count_diff = dif,
                         max_risk_diff = if (length(o$risk)) max(unlist(rk), na.rm = TRUE) else NA,
                         period = if (length(o$p)) o$p else NA)
}
b$close()
res <- do.call(rbind, res)
print(res, row.names = FALSE)
dir.create("outputs/checks", showWarnings = FALSE)
write.csv(res, "outputs/checks/water_point_check.csv", row.names = FALSE)
