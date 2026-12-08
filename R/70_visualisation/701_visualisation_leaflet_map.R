# ============================================================================
# 701_visualisation_leaflet_map.R
#
# Interactive Leaflet map of the CRA layers: stage-30 indicators
# (data/processed/indicators/<component>/<id>_value|score.tif), organised by
# the framework hierarchy in CRA_data_sources_Claude.xlsx (sheet
# Indicators: Sub-risk > Component > Factor > Indicator), and the stage
# 40-50 composite indices (hazard, vulnerability, exposure, risk) with
# their GCM ensemble statistics.
#   1. Settings, boundaries and CRA extent.
#   2. Framework: xlsx hierarchy joined to the register on Register ID; rows
#      without stage-30 outputs are listed but disabled (register fallback).
#   3. Climate model data on the native NEX grid (201): per-GCM values of
#      every NEX indicator and period, per-GCM significance and the IPCC AR6
#      robustness class of the change (1 robust, 2 no robust signal,
#      3 conflicting). Used client-side for the change view (diverging
#      colours by change towards higher risk, hatching: none = robust,
#      / = no change or no robust signal, X = conflicting) and for the
#      location query.
#   4. Composite data: static indicator values on the 1 km template (Float32,
#      base64), incl. the invasives scenario layers (<id>_value_<scn>.tif),
#      normalisation bounds (stage 30 _bounds.csv), register weights and
#      risk settings (stages 40-50).
#   5. Rasters (PNG overlays): indicator values/scores per period (viridis
#      pooled across periods and scenarios; scores fixed 0-1 YlOrRd).
#   6. Map + panel (onRender JS): a composite engine reproduces stages
#      30-50 in the browser for any set of 1 km cells: every GCM's hazard
#      indicators are interpolated bilinearly from the native grid (as
#      terra::project does), scored with the shared bounds, combined into
#      hazard, V, E and risk per GCM with the current weights and invasives
#      scenario, and summarised (median, P10, P90, share of GCMs at or above
#      the high-risk threshold of the base scenario). The whole map is
#      recomputed when weights or scenario change (cached by period,
#      scenario and weights) and drawn on a Web Mercator canvas; the
#      location query runs the same engine on one cell. Panel: layer tree,
#      Values / Scores / Change from historical, period, emissions (SSP) and
#      invasives scenario selectors, ensemble statistic and difference from
#      the base scenario for composites, weights (sliders, reset, CSV
#      export; indicator weights within blocks and block weights within
#      components, as stages 40-50), hatching toggle, opacity, boundaries, basemaps, legend,
#      About & data sources, location query with a per-GCM chart.
#      URL hash: #<id>[&scn=<scenario>][&w=<id or block key>:<weight>,...],
#      block keys b.<component>.<block>. Rows of component nbs (SWSA
#      overlays for NbS targeting) are shown as layers, not in composites.
#      Saved to outputs/maps/umzimvubu_cra_indicators_leaflet.html.
# ============================================================================

library(sf)
library(terra)
library(leaflet)
library(htmlwidgets)
library(htmltools)
library(readxl)
library(jsonlite)

source("R/functions/pipeline_helpers.R")
source("R/functions/indicator_functions.R")
source("R/functions/composite_functions.R")

reg_csv  <- "R/30_indicators/indicator_register.csv"
blk_csv  <- "R/30_indicators/block_weights.csv"
fw_xlsx  <- "../CRA_data_sources_Claude.xlsx"
ind_dir  <- "data/processed/indicators"
cmp_dir  <- "data/processed/components"
rsk_dir  <- "data/processed/risk"
man_csv  <- "data/processed/hazard/manifests/nex_ensemble_models_used.csv"
stab_tif <- "outputs/maps/sensitivity_top20_frequency.tif"
stab_csv <- "outputs/tables/sensitivity_weights.csv"
out_html <- "outputs/maps/umzimvubu_cra_indicators_leaflet.html"
opac     <- 0.8
repo_url <- "https://github.com/vervis/Umzimvubu_CRA"
cat_url  <- "https://vervis.github.io/Umzimvubu_CRA/indicators.html"
about    <- paste(
  "Indicators and composite risk for SR1 of the Umzimvubu Climate Risk Assessment",
  "(ALBATROSS, Umzimvubu Hub), at 1 km resolution, for the Umzimvubu catchment (the area mapped by MapWAPS). Following the IPCC AR6 risk",
  "concept, risk combines hazard, vulnerability and exposure; scores are scaled",
  "0-1 (1 = higher risk) across all periods, GCMs and scenarios. Climate",
  "hazards come from the NEX-GDDP-CMIP6 ensemble (~25 km): maps show the",
  "ensemble median, the change view shows the median change with IPCC AR6",
  "robustness hatching, and the location query shows the spread across GCMs.",
  "Draft research output: indicative only, not for site-level decisions."
)
ssp_lab <- c(ssp126 = "SSP1-2.6", ssp245 = "SSP2-4.5", ssp370 = "SSP3-7.0",
             ssp585 = "SSP5-8.5")
scn_lab <- c(base = "Base (MapWAPS 2023)", rip_inv = "Riparian invaded",
             rip_clr = "Riparian cleared", all_clr = "All aliens cleared")
scn_note <- paste("Invasives scenarios act",
                  "only through the alien-tree vulnerability indicator; there is no",
                  "hydrological feedback.")
dir.create(dirname(out_html), recursive = TRUE, showWarnings = FALSE)

rd <- function(f) st_transform(st_zm(st_make_valid(st_read(f, quiet = TRUE))), 4326)
b64 <- function(x, size) base64_enc(writeBin(as.integer(x), raw(), size = size, endian = "little"))
f32 <- function(x) base64_enc(writeBin(as.numeric(ifelse(is.na(x), NaN, x)), raw(), size = 4,
                                       endian = "little"))

bnd <- list(
  list(g = "Umzimvubu catchment", f = CRA_BOUNDARIES[["catchment"]],
       col = "#1f78b4", wt = 3, dash = "", on = TRUE),
  list(g = "Alfred Nzo District Municipality", f = CRA_BOUNDARIES[["district"]],
       col = "#e66101", wt = 3, dash = "8 6", on = FALSE),
  list(g = "Matatiele Local Municipality", f = "data/raw/boundaries/Matatiele.shp",
       col = "#7b3294", wt = 2, dash = "2 5", on = FALSE)
)
bnd <- Filter(function(b) file.exists(b$f), bnd)

e   <- as.vector(cra_extent())
box <- st_as_sfc(st_bbox(c(xmin = e[[1]], xmax = e[[2]], ymin = e[[3]], ymax = e[[4]]),
                         crs = st_crs(CRA_CRS)))
box <- st_transform(st_segmentize(box, CRA_RES), 4326)
roi <- st_bbox(box)


# 2. Framework -----------------------------------------------------------------

reg <- as.data.frame(read_indicator_register(reg_csv, active_only = FALSE, syms = FALSE))

if (file.exists(fw_xlsx)) {
  x  <- as.data.frame(read_excel(fw_xlsx, sheet = "Indicators", skip = 1))
  x  <- x[!is.na(x[["Register ID"]]), ]
  fw <- data.frame(id = x[["Register ID"]], subrisk = x[["Sub-risk"]],
                   component = x[["Component"]], factor = x[["Factor"]],
                   q = x[["Question answered"]], role = x[["Role"]],
                   ds = x[["Dataset"]], pv = x[["Provider"]],
                   yr = x[["Data year / coverage"]], lic = x[["Access / licence"]],
                   url = x[["Data URL"]], cite = x[["Documentation / citation"]])
  lk  <- as.data.frame(read_excel(fw_xlsx, sheet = "Lookups", col_names = FALSE,
                                  .name_repair = "minimal"))
  lk  <- lk[grepl("^SR\\d", lk[[1]]), ]
  srl <- setNames(as.character(lk[[2]]), lk[[1]])
} else {
  fw <- data.frame(id = reg$id, subrisk = reg$subrisk,
                   component = tools::toTitleCase(reg$component),
                   factor = reg$label, q = NA, role = NA, ds = reg$source,
                   pv = NA, yr = NA, lic = NA, url = NA, cite = NA)
  srl <- character()
}

k  <- match(fw$id, reg$id)
fw <- fw[!is.na(k), ]
k  <- k[!is.na(k)]
ind <- cbind(fw, reg[k, c("label", "units", "temporal", "direction", "src")],
             cdir = tolower(reg$component[k]))
ind$label <- ifelse(is.na(ind$label), ind$id, ind$label)
ind$fv <- file.path(ind_dir, ind$cdir, paste0(ind$id, "_value.tif"))
ind$fs <- file.path(ind_dir, ind$cdir, paste0(ind$id, "_score.tif"))
ind$fb <- file.path(ind_dir, ind$cdir, paste0(ind$id, "_bounds.csv"))
ind$built <- file.exists(ind$fv) & file.exists(ind$fs) &
  ind$id %in% reg$id[reg$active | !is.na(reg$alt_of)]
if (!any(ind$built)) stop("No indicator outputs found in ", ind_dir)

pinfo <- function(p) {
  if (p == "baseline") return(list(hz = "baseline", ssp = ""))
  s <- regmatches(p, regexpr("ssp\\d{3}", p))
  if (!length(s)) return(list(hz = "hist", ssp = ""))
  list(hz = sub("_.*", "", p), ssp = s)
}
plab <- function(p) {
  if (p == "baseline") return("Baseline (static layer)")
  y <- sub("_", "-", regmatches(p, regexpr("\\d{4}_\\d{4}", p)))
  s <- regmatches(p, regexpr("ssp\\d{3}", p))
  if (!length(s)) return(paste("Historical", y))
  h <- c(near = "Near", mid = "Mid", late = "Late")[sub("_.*", "", p)]
  sprintf("%s %s, %s", h, y, ssp_lab[[s]])
}


# 3. Climate model data (native NEX grid) -------------------------------------

nexi <- ind[ind$built & ind$temporal == "nex", ]
nx <- NULL
if (nrow(nexi) && file.exists(man_csv)) {
  models <- sort(unique(read.csv(man_csv)$model))
  nper <- names(rast(nexi$fv[1]))
  g0 <- rast(gcm_sources(nexi$src[1], nper[1], models)[[1]][1])
  nx <- list(x0 = xmin(g0), y1 = ymax(g0), dx = res(g0)[1], dy = res(g0)[2],
             nc = ncol(g0), nr = nrow(g0), models = models, ind = list())
  for (i in seq_len(nrow(nexi))) {
    gs <- gcm_sources(nexi$src[i], nper, models)
    v <- lapply(gs, function(fs) f32(as.vector(values(rast(fs)))))
    sg <- cl <- list()
    for (p in nper[!grepl("^hist", nper)]) {
      fsg <- sub("ensemble_median", "significant", gsub("{period}", p, nexi$src[i], fixed = TRUE))
      fcl <- sub("ensemble_median", "robust_class", gsub("{period}", p, nexi$src[i], fixed = TRUE))
      if (file.exists(fsg)) {
        z <- as.vector(values(rast(fsg)[[models]]))
        sg[[p]] <- paste(ifelse(is.na(z), "-", z), collapse = "")
      }
      if (file.exists(fcl)) {
        z <- values(rast(fcl), mat = FALSE)
        cl[[p]] <- I(ifelse(is.na(z), 0L, as.integer(z)))
      }
    }
    nx$ind[[nexi$id[i]]] <- list(
      rel = grepl("annual_rainfall|pet_", nexi$src[i]), v = v, sig = sg, cls = cl
    )
  }
}


# 4. Location query data (1 km template) ------------------------------------

bnds <- lapply(setNames(ind$fb[ind$built], ind$id[ind$built]), function(f)
  if (file.exists(f)) as.list(read.csv(f)) else NULL)

rf   <- list.files(rsk_dir, "_risk_settings\\.csv$", full.names = TRUE)
rs   <- if (length(rf)) read.csv(rf[1], stringsAsFactors = FALSE) else NULL
scns <- if (!is.null(rs$scenario)) rs$scenario else "base"
scf  <- function(i, s, ty = "value") file.path(ind_dir, ind$cdir[i], paste0(ind$id[i], "_", ty, "_", s, ".tif"))
ind$scn <- vapply(seq_len(nrow(ind)), function(i)
  length(scns) > 1 && all(file.exists(scf(i, scns[-1]))), TRUE)

sti <- ind[ind$built & ind$temporal == "static", ]
t0  <- rast(sti$fv[1])
tm  <- !is.na(values(rast("data/processed/template/cra_template_1km.tif"), mat = FALSE))
qd  <- list(x0 = xmin(t0), y1 = ymax(t0), res = res(t0)[1], nc = ncol(t0), nr = nrow(t0),
            m = b64(as.integer(tm), 1), st = list())
for (i in seq_len(nrow(sti))) {
  b  <- bnds[[sti$id[i]]]
  z  <- list(v = f32(values(rast(sti$fv[i])[[1]], mat = FALSE)))
  if (sti$scn[i]) z$sv <- lapply(setNames(scns[-1], scns[-1]), function(s)
    f32(values(rast(scf(which(ind$id == sti$id[i]), s))[[1]], mat = FALSE)))
  if (is.null(b) || b$normalise != "minmax") {
    if (sti$scn[i]) stop(sti$id[i], ": scenario layers need minmax normalisation in the map.")
    s <- values(rast(sti$fs[i])[[1]], mat = FALSE)
    z$s <- b64(ifelse(is.na(s), 255L, round(s * 250)), 1)
  }
  qd$st[[sti$id[i]]] <- z
}
# hotspot stability (601): share of weighting variants with historical
# median risk in the top 20%
if (file.exists(stab_tif) && file.exists(stab_csv)) {
  sv <- read.csv(stab_csv, stringsAsFactors = FALSE)
  sv <- unique(sv$variant[sv$group != "threshold"])
  qd$stab <- list(v = f32(values(rast(stab_tif))[, 1]), n = length(sv), vars = I(sv))
}
pp <- regmatches(CRA_CRS, gregexpr("\\+(lat_0|lat_1|lat_2|lon_0)=[-0-9.]+", CRA_CRS))[[1]]
aea <- setNames(as.list(as.numeric(sub(".*=", "", pp))), sub("\\+(.*)=.*", "\\1", pp))

cmp <- NULL
cf  <- list.files(cmp_dir, "_components\\.csv$", full.names = TRUE)
if (length(cf) && !is.null(rs)) {
  ct <- read.csv(cf[1], stringsAsFactors = FALSE)
  ra <- reg[(reg$active | !is.na(reg$alt_of)) & reg$component %in% COMPONENTS & reg$id %in% ind$id[ind$built], ]
  ra$weight[!ra$active] <- 0
  bt <- read_blocks(blk_csv, ra)
  # slots: one per active indicator, with the alternatives that can replace
  # it (alt_of; a second id there is also switched off, e.g. stocking_pressure
  # replaces livestock_density and grazing_capacity)
  slots <- function(a) lapply(a$id[a$active], function(id) {
    al <- a[!is.na(a$alt_of) & sub(";.*", "", a$alt_of) == id, ]
    list(id = id, block = a$block[a$id == id], alts = I(al$id),
         rep = setNames(lapply(al$alt_of, function(z) I(strsplit(z, ";")[[1]][-1])), al$id))
  })
  cmp <- list(
    subrisk = ct$subrisk[1], method = rs$method[1], thr_r = rs$threshold[1],
    q_high = rs$q_high[1], min_w = ct$min_w[1],
    comps = lapply(setNames(nm = c("hazard", "vulnerability", "exposure")), function(cp) {
      a <- ra[ra$component == cp, ]
      b <- bt[bt$component == cp & bt$block %in% a$block, ]
      list(ids = I(a$id), w = I(a$weight), bk = I(match(a$block, b$block) - 1L),
           blocks = lapply(seq_len(nrow(b)), function(j) list(key = b$key[j], block = b$block[j],
                                                              label = b$label[j], w = b$weight[j])),
           dyn = any(a$temporal == "nex"), slots = slots(a))
    }),
    scn_ids = I(ind$id[ind$scn])
  )
}


# 5. Rasters + 6. Map ------------------------------------------------------------

bm <- c("Topographic (Esri)" = "Esri.WorldTopoMap",
        "Satellite (Esri)" = "Esri.WorldImagery")

m <- leaflet(options = leafletOptions(preferCanvas = TRUE))
for (b in names(bm)) m <- addProviderTiles(m, bm[[b]], group = b)

m <- addPolygons(m, data = box, group = "CRA extent", fill = FALSE,
                 color = "#555555", weight = 1.5, dashArray = "4 4")
for (b in bnd) {
  m <- addPolygons(m, data = rd(b$f), group = b$g, fill = FALSE, color = b$col,
                   weight = b$wt, opacity = 1, label = b$g,
                   dashArray = if (nzchar(b$dash)) b$dash else NULL)
}

lyr <- character()
leg <- list()
per <- list()
add_layers <- function(m, r, key, pal_name, rg) {
  if (!all(is.finite(rg))) return(m)
  if (diff(rg) == 0) rg <- rg + c(-0.5, 0.5)
  pal <- colorNumeric(pal_name, rg, na.color = "transparent")
  for (j in seq_len(nlyr(r))) {
    g <- paste(key, names(r)[j], sep = "|")
    m <- addRasterImage(m, r[[j]], colors = pal, opacity = opac,
                        project = TRUE, method = "ngb", group = g)
    lyr <<- c(lyr, g)
  }
  leg[[key]] <<- list(cols = pal(seq(rg[1], rg[2], length.out = 9)), min = rg[1], max = rg[2])
  m
}
rng <- function(r) range(values(r, mat = FALSE), na.rm = TRUE)

for (i in which(ind$built)) {
  for (ty in c("value", "score")) {
    r <- rast(ind[[if (ty == "value") "fv" else "fs"]][i])
    per[[ind$id[i]]] <- names(r)
    if (ind$scn[i]) {
      r <- c(r, rast(lapply(scns[-1], function(s) rast(scf(i, s, ty))[[1]])))
      names(r) <- c("baseline", paste0("baseline_", scns[-1]))
    }
    m <- add_layers(m, r, paste(ind$id[i], ty, sep = "|"),
                    if (ty == "score") "YlOrRd" else "viridis",
                    if (ty == "score") c(0, 1) else rng(r))
  }
}
ind$built <- ind$id %in% names(per)

# Composite indices are computed and drawn client-side (weights, invasives
# scenario); hazard and risk use the NEX periods, V and E are static.
citems <- list()
if (!is.null(cmp) && !is.null(nx)) {
  clab <- c(risk = "Climate risk (H x V x E)", hazard = "Hazard index",
            vulnerability = "Vulnerability index", exposure = "Exposure index")
  slab <- c(median = "Median of GCMs", p10 = "P10 of GCMs", p90 = "P90 of GCMs",
            high_share = "% of GCMs with high risk", index = "Index",
            diff = "Difference from base scenario")
  cst <- list(risk = c("median", "p10", "p90", "high_share", "diff"),
              hazard = c("median", "p10", "p90"), vulnerability = c("index", "diff"),
              exposure = "index")
  for (key in names(cst)) {
    if (key != "risk" && !length(cmp$comps[[key]]$ids)) next
    st <- if (length(scns) > 1) cst[[key]] else setdiff(cst[[key]], "diff")
    dyn <- key == "risk" || cmp$comps[[key]]$dyn
    citems[[length(citems) + 1]] <- list(key = key, label = clab[[key]], stats = I(st),
                                         slabs = as.list(slab[st]),
                                         periods = I(if (dyn) nper else "baseline"))
  }
  if (!is.null(qd$stab))
    citems[[length(citems) + 1]] <- list(key = "stability", label = "Hotspot stability (weights)", stats = I("index"),
                                         slabs = list(index = "Share of weighting variants"), periods = I("baseline"))
}

pers <- unique(c(unlist(per), unlist(lapply(citems, `[[`, "periods"))))
pers <- c(setdiff(pers, "baseline"), intersect(pers, "baseline"))
pk <- list()
for (p in pers) {
  z <- pinfo(p)
  if (z$hz == "hist") pk$hist <- p
  if (nzchar(z$ssp)) pk[[paste(z$hz, z$ssp, sep = "|")]] <- p
}
ssps <- intersect(names(ssp_lab), unique(unlist(lapply(pers, function(p) pinfo(p)$ssp))))
hzs  <- intersect(c("near", "mid", "late"), unique(unlist(lapply(pers, function(p) pinfo(p)$hz))))
hzl  <- vapply(hzs, function(h) {
  p <- pk[[paste(h, ssps[1], sep = "|")]]
  paste(tools::toTitleCase(h), sub("_", "-", regmatches(p, regexpr("\\d{4}_\\d{4}", p))))
}, "")
hl <- if (!is.null(pk$hist)) paste("Historical", sub("_", "-", regmatches(pk$hist, regexpr("\\d{4}_\\d{4}", pk$hist)))) else ""
dflt <- ind[ind$built, ][1, ]

urls <- function(u) {
  if (is.na(u)) return(character())
  u <- trimws(unlist(strsplit(u, "[;[:space:]]+")))
  u[grepl("^https?://", u)]
}

cmp_ord <- c("Hazard", "Vulnerability", "Exposure")
tree <- lapply(unique(ind$subrisk), function(s) {
  a  <- ind[ind$subrisk == s, ]
  cs <- unique(a$component)
  cs <- c(intersect(cmp_ord, cs), setdiff(cs, cmp_ord))
  list(code = s, desc = if (s %in% names(srl)) srl[[s]] else "",
       comps = lapply(cs, function(cc) {
         b <- a[a$component == cc, ]
         list(name = cc, factors = lapply(unique(b$factor), function(fc) {
           d <- b[b$factor == fc, ]
           list(name = fc, inds = lapply(seq_len(nrow(d)), function(j) list(
             id = d$id[j], label = d$label[j], q = d$q[j], role = d$role[j],
             units = d$units[j], dir = d$direction[j], built = d$built[j],
             comp = d$cdir[j], nex = d$temporal[j] == "nex", scn = d$scn[j],
             periods = I(if (d$built[j]) per[[d$id[j]]] else character()),
             src = list(ds = d$ds[j], pv = d$pv[j], yr = d$yr[j], lic = d$lic[j],
                        url = I(urls(d$url[j])), cite = d$cite[j])
           )))
         }))
       }))
})

cfg <- list(
  title = "Umzimvubu CRA indicators", tree = tree, layers = I(lyr), legends = leg,
  periods = I(pers), plabs = setNames(lapply(pers, plab), pers), pk = pk,
  ssps = I(ssps), ssplabs = as.list(ssp_lab[ssps]), hzs = I(hzs), hzlabs = as.list(hzl),
  histlab = hl, citems = citems,
  scns = I(scns), scnlabs = as.list(setNames(ifelse(scns %in% names(scn_lab), scn_lab[scns], scns), scns)),
  scn_note = scn_note,
  bases = I(names(bm)), opacity = opac, def_id = dflt$id,
  extent = "CRA extent", about = about, repo = repo_url, cat = cat_url,
  base_credit = paste("Basemaps: Esri World Topographic Map and World Imagery",
                      "(© Esri and its data providers)."),
  bounds = c(list(list(g = "CRA extent", col = "#555555", dash = "4 4", on = FALSE)),
             lapply(bnd, function(b) b[c("g", "col", "dash", "on")])),
  aea = aea,
  data = as.character(toJSON(list(nx = nx, qd = qd, bnds = bnds, cmp = cmp),
                             auto_unbox = TRUE, na = "null", digits = NA, null = "null"))
)

css <- r"---[
.cra-panel{background:#fff;padding:0;border-radius:6px;box-shadow:0 1px 6px rgba(0,0,0,.35);
  font:12px/1.35 system-ui,-apple-system,"Segoe UI",Roboto,sans-serif;width:320px;max-width:80vw;color:#222}
.cra-hd{display:flex;justify-content:space-between;align-items:center;padding:7px 10px;
  font-weight:600;font-size:13px;border-bottom:1px solid #e3e3e3}
.cra-tg{border:0;background:none;font-size:16px;cursor:pointer;line-height:1;padding:0 4px}
.cra-bd{max-height:calc(100vh - 120px);overflow-y:auto;padding:6px 10px 8px}
.cra-sec{margin:4px 0 8px}
.cra-h{font-weight:600;text-transform:uppercase;letter-spacing:.04em;font-size:11px;color:#666;margin:6px 0 4px}
.cra-row{margin:3px 0;display:flex;gap:10px;align-items:center;flex-wrap:wrap}
.cra-row select{max-width:210px;font-size:12px}
.cra-row label.dis{color:#aaa}
.cra-row input[type=range]{width:140px;vertical-align:middle}
.cra-sr{font-size:11px;color:#555;margin:6px 0 2px;font-style:italic}
.cra-panel details{margin:2px 0}
.cra-panel summary{cursor:pointer;padding:2px 0}
.cra-c>summary{font-weight:600}
.cra-c>details{margin-left:12px}
.cra-f>summary{color:#333}
.cra-ind{display:block;margin:2px 0 2px 16px;cursor:pointer}
.cra-ind.off{color:#aaa;cursor:not-allowed}
.cra-tag{font-size:10px;color:#777;border:1px solid #ccc;border-radius:3px;padding:0 3px;margin-left:3px}
.cra-sw{display:inline-block;width:22px;height:0;border-top-width:3px;border-top-style:solid;
  vertical-align:middle;margin-right:5px}
.cra-legend{background:#fff;padding:7px 10px;border-radius:6px;box-shadow:0 1px 6px rgba(0,0,0,.35);
  font:12px/1.3 system-ui,-apple-system,"Segoe UI",Roboto,sans-serif;width:260px}
.cra-legend .t{font-weight:600}
.cra-legend .s{color:#555;margin:2px 0 5px}
.cra-legend .bar{height:12px;border-radius:2px}
.cra-legend .ax{display:flex;justify-content:space-between;margin-top:2px}
.cra-legend .n{color:#777;font-size:11px;margin-top:3px}
.cra-legend .src{color:#555;font-size:11px;margin-top:5px;border-top:1px solid #eee;padding-top:4px}
.cra-legend .hk{display:flex;align-items:center;gap:6px;margin:3px 0;font-size:11px}
.cra-legend .hk canvas{border:1px solid #999;flex:none}
.cra-ab p{margin:3px 0 6px}
.cra-ab ul{margin:2px 0 6px;padding-left:16px}
.cra-ab li{margin:0 0 5px}
.cra-ab .m{color:#666;font-size:11px}
.cra-panel a,.cra-legend a,.cra-q a{color:#1f6fb4}
.cra-qbtn{background:#fff;width:34px;height:34px;border-radius:4px;border:2px solid rgba(0,0,0,.2);
  cursor:pointer;display:flex;align-items:center;justify-content:center;padding:0}
.cra-qbtn.on{background:#1f6fb4;border-color:#1f6fb4}
.cra-qbtn svg{width:20px;height:20px}
.leaflet-container.cra-qmode{cursor:crosshair}
.cra-q{background:#fff;border-radius:6px;box-shadow:0 1px 6px rgba(0,0,0,.35);
  font:12px/1.35 system-ui,-apple-system,"Segoe UI",Roboto,sans-serif;width:360px;max-width:85vw;color:#222}
.cra-q .qb{max-height:max(220px, calc(100vh - 470px));overflow-y:auto;padding:6px 10px 8px}
.cra-q table{border-collapse:collapse;width:100%;margin:2px 0 6px}
.cra-q td,.cra-q th{padding:2px 4px;border-bottom:1px solid #eee;text-align:left;vertical-align:top}
.cra-q th{font-weight:600;color:#555;font-size:11px}
.cra-q td.n{text-align:right;white-space:nowrap;font-variant-numeric:tabular-nums}
.cra-q .rg{color:#777;font-size:11px}
.cra-q .cl1{color:#1a7f37}.cra-q .cl2{color:#777}.cra-q .cl3{color:#b35806}
.cra-q .m{color:#666;font-size:11px}
.cra-q select{font-size:12px;max-width:220px}
.cra-q .chart text{font-size:10px;fill:#444}
.cra-wt .m,.cra-sec .m{color:#666;font-size:11px}
.cra-wc{margin:5px 0 2px;font-weight:600}
.cra-wr{display:grid;grid-template-columns:1fr 92px 26px 34px;gap:4px;align-items:center;margin:1px 0 1px 8px;font-size:11px}
.cra-wr span.l,.cra-wr select{overflow:hidden;text-overflow:ellipsis;white-space:nowrap;min-width:0;max-width:100%}
.cra-wr select{font-size:11px;padding:0}
.cra-wr input[type=range]{width:92px;margin:0}
.cra-wr .wv,.cra-wr .ws{text-align:right;font-variant-numeric:tabular-nums}
.cra-wr .ws{color:#777}
.cra-wr.z{color:#aaa}
.cra-wr.in{margin-left:18px}
.cra-wb{display:grid;grid-template-columns:1fr 92px 26px 34px;gap:4px;align-items:center;margin:3px 0 1px 8px;font-size:11px;font-weight:600}
.cra-wb span.l{overflow:hidden;text-overflow:ellipsis;white-space:nowrap;min-width:0}
.cra-wb input[type=range]{width:92px;margin:0}
.cra-wb .wv,.cra-wb .ws{text-align:right;font-variant-numeric:tabular-nums}
.cra-wb .ws{color:#777}
.cra-wb.z{color:#aaa}
.cra-wt button{font-size:11px;padding:2px 6px;cursor:pointer}
.cra-badge{display:inline-block;font-size:10px;font-weight:600;color:#fff;background:#b35806;border-radius:3px;padding:0 4px;margin-left:5px;vertical-align:middle}
.cra-legend .sn{color:#555;font-size:11px;margin-top:4px;font-style:italic}
]---"

js <- r"---[
function(el, x, cfg) {
  var map = this, lm = map.layerManager, idx = {}, D = JSON.parse(cfg.data);
  var N = D.nx, Q = D.qd, B = D.bnds || {}, C = D.cmp;
  var A = function(v) { return v == null ? [] : [].concat(v); };
  var G = function(g) { return lm.getLayerGroup(g, true); };
  var on = function(g, s) {
    var l = G(g);
    if (s && !map.hasLayer(l)) map.addLayer(l);
    if (!s && map.hasLayer(l)) map.removeLayer(l);
  };
  var each = function(sel, f) { Array.prototype.forEach.call(pd.querySelectorAll(sel), f); };
  var esc = function(s) {
    return String(s == null ? '' : s).replace(/[&<>"]/g, function(c) {
      return {'&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;'}[c];
    });
  };
  var fmt = function(v) {
    if (v == null || !isFinite(v)) return '&ndash;';
    var a = Math.abs(v);
    return a >= 100 ? v.toFixed(0) : a >= 10 ? v.toFixed(1) : a >= 1 ? v.toFixed(2) :
      a === 0 ? '0' : String(Number(v.toPrecision(2)));
  };
  var sfmt = function(v) { return v == null || !isFinite(v) ? '&ndash;' : v.toFixed(2); };
  var ok = function(v) { return v != null && isFinite(v); };
  var q7 = function(a, p) {
    var b = a.filter(ok).sort(function(x, y) { return x - y; }), n = b.length;
    if (!n) return null;
    var h = (n - 1) * p, lo = Math.floor(h);
    return b[lo] + (h - lo) * (b[Math.min(lo + 1, n - 1)] - b[lo]);
  };
  var link = function(u, t) { return '<a href="' + esc(u) + '" target="_blank" rel="noopener">' + esc(t || u) + '</a>'; };

  // ---- composite engine: stages 30-50 for any set of 1 km cells ----
  // Self-contained (runs in the map's Web Worker and, for the location query
  // and checks, on the main thread). Mirrors the pipeline: per-GCM hazard
  // indicators bilinear from the native grid and scored with the shared
  // bounds, rounded to 1e-4 as stored by stage 30; static scores and V/E as
  // float32; hazard per GCM rounded to 1e-4 before risk; type-7 quantiles;
  // high share NA when any GCM is NA; threshold = q_high quantile of the
  // historical median risk of the base scenario under the current weights.
  // ks = Int32Array of cells, or null for the whole map (cached by period,
  // scenario and weights).
  var ENGINE = function(D) {
    var N = D.N, Q = D.Q, B = D.B, C = D.C, NEX = D.nex, SID = D.sid, GS = 10000;
    var nm = N ? N.models.length : 0, ncell = N ? N.nc * N.nr : 0, NC1 = Q.nc * Q.nr, W = {};
    var AE = (function() {
      var a = 6378137, f = 1 / 298.257223563, e2 = 2 * f - f * f, e = Math.sqrt(e2), r = Math.PI / 180;
      var q = function(s) { return (1 - e2) * (s / (1 - e2 * s * s) - (1 / (2 * e)) * Math.log((1 - e * s) / (1 + e * s))); };
      var mm = function(p) { var s = Math.sin(p); return Math.cos(p) / Math.sqrt(1 - e2 * s * s); };
      var p1 = D.aea.lat_1 * r, p2 = D.aea.lat_2 * r, p0 = D.aea.lat_0 * r, l0 = D.aea.lon_0 * r;
      var m1 = mm(p1), m2 = mm(p2), q1 = q(Math.sin(p1)), q2 = q(Math.sin(p2)), q0 = q(Math.sin(p0));
      var n = (m1 * m1 - m2 * m2) / (q2 - q1), Cc = m1 * m1 + n * q1, r0 = a * Math.sqrt(Cc - n * q0) / n;
      return {
        fwd: function(lon, lat) {
          var rho = a * Math.sqrt(Cc - n * q(Math.sin(lat * r))) / n, th = n * (lon * r - l0);
          return [rho * Math.sin(th), r0 - rho * Math.cos(th)];
        },
        inv: function(x, y) {
          var sg = n < 0 ? -1 : 1, rho = sg * Math.sqrt(x * x + (r0 - y) * (r0 - y));
          var th = Math.atan2(sg * x, sg * (r0 - y)), qq = (Cc - rho * rho * n * n / (a * a)) / n;
          var p = Math.asin(qq / 2);
          for (var k = 0; k < 20; k++) {
            var s = Math.sin(p), c = Math.cos(p), w = 1 - e2 * s * s;
            var dp = w * w / (2 * c) * (qq / (1 - e2) - s / w + (1 / (2 * e)) * Math.log((1 - e * s) / (1 + e * s)));
            p += dp;
            if (Math.abs(dp) < 1e-12) break;
          }
          return [(l0 + th / n) / r, p / r];
        }
      };
    })();
    var bytes = function(b) {
      var bin = atob(b), by = new Uint8Array(bin.length);
      for (var i = 0; i < by.length; i++) by[i] = bin.charCodeAt(i);
      return by;
    };
    var f32 = function(b) { return new Float32Array(bytes(b).buffer); };
    var nv = function(id, p) {
      var d = N.ind[id];
      if (typeof d.v[p] === 'string') d.v[p] = f32(d.v[p]);
      return d.v[p];
    };
    var dec = {}, MK = Q.m ? bytes(Q.m) : null;
    var arr = function(id, scn) {
      var z = Q.st[id], sc = scn && scn !== 'base' && z.sv && z.sv[scn] ? scn : 'base', key = id + '|' + sc;
      if (dec[key]) return dec[key];
      return (dec[key] = {u: f32(sc === 'base' ? z.v : z.sv[sc]), s: z.s ? bytes(z.s) : null});
    };
    var score = function(id, v) {
      var b = B[id];
      if (v == null || !isFinite(v) || !b || b.normalise !== 'minmax') return null;
      var t = b.transform === 'log1p' ? Math.log1p(v) : b.transform === 'sqrt' ? Math.sqrt(v) : v;
      var s = Math.min(1, Math.max(0, (t - b.lo) / (b.hi - b.lo)));
      return b.direction == -1 ? 1 - s : s;
    };
    var stv = function(id, k, scn) { var u = arr(id, scn).u[k]; return isNaN(u) ? null : u; };
    var sts = function(id, k, scn) {
      var a = arr(id, scn);
      if (a.s) return a.s[k] === 255 ? null : a.s[k] / 250;
      return score(id, stv(id, k, scn));
    };
    // bilinear interpolation tables (1 km cell centre -> native cells), as terra::project
    var T = null;
    var tab = function() {
      if (T) return T;
      var ic = new Int32Array(NC1), nb = new Int32Array(NC1 * 4), wt = new Float64Array(NC1 * 4);
      for (var k = 0; k < NC1; k++) {
        var r = Math.floor(k / Q.nc), c = k - r * Q.nc;
        var ll = AE.inv(Q.x0 + (c + 0.5) * Q.res, Q.y1 - (r + 0.5) * Q.res);
        var px = (ll[0] - N.x0) / N.dx - 0.5, py = (N.y1 - ll[1]) / N.dy - 0.5;
        var i1 = Math.floor(px + 0.5), j1 = Math.floor(py + 0.5);
        ic[k] = i1 < 0 || j1 < 0 || i1 >= N.nc || j1 >= N.nr ? -1 : j1 * N.nc + i1;
        var i0 = Math.floor(px), j0 = Math.floor(py), fx = px - i0, fy = py - j0;
        var cs = [[0, 0, (1 - fx) * (1 - fy)], [1, 0, fx * (1 - fy)], [0, 1, (1 - fx) * fy], [1, 1, fx * fy]];
        for (var q = 0; q < 4; q++) {
          var i = i0 + cs[q][0], j = j0 + cs[q][1], w = cs[q][2];
          var bad = w <= 0 || i < 0 || j < 0 || i >= N.nc || j >= N.nr;
          nb[k * 4 + q] = bad ? -1 : j * N.nc + i;
          wt[k * 4 + q] = bad ? 0 : w;
        }
      }
      return (T = {ic: ic, nb: nb, wt: wt});
    };
    var interp = function(v, off, k) {
      var t = tab(), c = t.ic[k], b = k * 4;
      if (c < 0) return NaN;
      var z0 = v[off + c];
      if (z0 !== z0) return NaN;
      var s = 0, w = 0;
      for (var q = 0; q < 4; q++) {
        var j = t.nb[b + q];
        if (j < 0) continue;
        var z = v[off + j];
        if (z !== z) continue;
        s += z * t.wt[b + q]; w += t.wt[b + q];
      }
      return w > 0 ? Math.fround(s / w) : NaN;
    };
    var lru = function(n) {
      var o = {}, ks = [];
      return {get: function(k) { return o[k]; },
              set: function(k, v) { if (!(k in o)) { ks.push(k); if (ks.length > n) delete o[ks.shift()]; } o[k] = v; return v; }};
    };
    var HI = lru(24), SS = {}, HZ = lru(3), HQ = lru(3), CP = lru(12), RK = lru(4), TH = lru(8);
    // per-GCM arrays are cell-major: [cell * nm + model]; interpolated values
    // are rounded to float32, as terra::project returns them
    // per-GCM hazard indicator scores x GS (65535 = NA)
    var hind = function(id, p, ks) {
      var key = id + '|' + p, c = ks ? null : HI.get(key);
      if (c) return c;
      var v = nv(id, p), n = ks ? ks.length : NC1, out = new Uint16Array(nm * n), b = B[id];
      var lo = b.lo, rg = b.hi - b.lo, tf = b.transform === 'log1p' ? 1 : b.transform === 'sqrt' ? 2 : 0, neg = b.direction == -1;
      var t = tab(), ic = t.ic, nb = t.nb, wt = t.wt;
      for (var j = 0; j < n; j++) {
        var k = ks ? ks[j] : j, cc = MK && !MK[k] ? -1 : ic[k], b4 = k * 4, o = j * nm;
        for (var m = 0; m < nm; m++) {
          var off = m * ncell, x = NaN;
          if (cc >= 0 && v[off + cc] === v[off + cc]) {
            var s = 0, w = 0;
            for (var q = 0; q < 4; q++) {
              var jj = nb[b4 + q];
              if (jj < 0) continue;
              var z = v[off + jj];
              if (z !== z) continue;
              s += z * wt[b4 + q]; w += wt[b4 + q];
            }
            if (w > 0) x = Math.fround(s / w);
          }
          if (x !== x) { out[o + m] = 65535; continue; }
          if (tf === 1) x = Math.log1p(x); else if (tf === 2) x = Math.sqrt(x);
          var sc = Math.min(1, Math.max(0, (x - lo) / rg));
          out[o + m] = Math.round((neg ? 1 - sc : sc) * GS);
        }
      }
      return ks ? out : HI.set(key, out);
    };
    // static indicator scores (float32, as written by stage 30)
    var sind = function(id, scn, ks) {
      var sc = SID[id] ? scn : 'base', key = id + '|' + sc;
      if (!SS[key]) {
        var z = arr(id, sc), u = z.u, a = new Float64Array(NC1), b = B[id];
        if (z.s) {
          for (var k = 0; k < NC1; k++) a[k] = z.s[k] === 255 ? NaN : Math.fround(z.s[k] / 250);
        } else {
          var lo = b.lo, rg = b.hi - b.lo, tf = b.transform === 'log1p' ? 1 : b.transform === 'sqrt' ? 2 : 0, neg = b.direction == -1;
          for (var k2 = 0; k2 < NC1; k2++) {
            var x = u[k2];
            if (x !== x) { a[k2] = NaN; continue; }
            if (tf === 1) x = Math.log1p(x); else if (tf === 2) x = Math.sqrt(x);
            var s = Math.min(1, Math.max(0, (x - lo) / rg));
            a[k2] = Math.fround(neg ? 1 - s : s);
          }
        }
        SS[key] = a;
      }
      if (!ks) return SS[key];
      var o = new Float64Array(ks.length);
      for (var j = 0; j < ks.length; j++) o[j] = SS[key][ks[j]];
      return o;
    };
    var ws = function(cp) { return C.comps[cp].ids.map(function(id) { return W[id]; }); };
    var bws = function(cp) { return C.comps[cp].blocks.map(function(b) { return W[b.key]; }); };
    var wkey = function(cp) { return ws(cp).join(',') + '|' + bws(cp).join(','); };
    // block totals of indicator weights and the within-block limits
    var btot = function(cp, w) {
      var z = C.comps[cp], t = z.blocks.map(function() { return 0; });
      for (var i = 0; i < w.length; i++) if (w[i] > 0) t[z.bk[i]] += w[i];
      return t;
    };
    var wall = function() { return wkey('hazard') + '/' + wkey('vulnerability') + '/' + wkey('exposure'); };
    // two-level weighted mean of static scores, as cmean() in
    // composite_functions.R: blocks (min_w of the block weight), then the
    // available blocks
    var comp = function(cp, scn, ks) {
      var z = C.comps[cp], ids = z.ids, bk = z.bk, w = ws(cp), sc = ids.some(function(id) { return SID[id]; }) ? scn : 'base';
      var key = cp + '|' + sc + '|' + wkey(cp), c = ks ? null : CP.get(key);
      if (c) return c;
      var n = ks ? ks.length : NC1, a = ids.map(function(id, i) { return w[i] > 0 ? sind(id, sc, ks) : null; }), out = new Float64Array(n);
      var ni = w.length, tb = btot(cp, w), bw = bws(cp), nb = tb.length, bn = new Float64Array(nb), bd = new Float64Array(nb);
      for (var j = 0; j < n; j++) {
        for (var b = 0; b < nb; b++) { bn[b] = 0; bd[b] = 0; }
        for (var i2 = 0; i2 < ni; i2++) { if (!(w[i2] > 0)) continue; var x = a[i2][j]; if (x === x) { bn[bk[i2]] += w[i2] * x; bd[bk[i2]] += w[i2]; } }
        var num = 0, den = 0;
        for (var b2 = 0; b2 < nb; b2++) {
          if (!(tb[b2] > 0) || !(bw[b2] > 0) || !(bd[b2] > 0) || bd[b2] < C.min_w * tb[b2]) continue;
          num += bw[b2] * (bn[b2] / bd[b2]); den += bw[b2];
        }
        out[j] = den > 0 ? Math.fround(num / den) : NaN;
      }
      return ks ? out : CP.set(key, out);
    };
    // hazard index per GCM (unrounded)
    var haz = function(p, ks) {
      var key = p + '|' + wkey('hazard'), c = ks ? null : HZ.get(key);
      if (c) return c;
      var ids = C.comps.hazard.ids, bk = C.comps.hazard.bk, w = ws('hazard'), n = ks ? ks.length : NC1, ni = ids.length;
      var nx = ids.map(function(id) { return !!NEX[id]; });
      var a = ids.map(function(id, i) { return !(w[i] > 0) ? null : NEX[id] ? hind(id, p, ks) : sind(id, 'base', ks); });
      var out = new Float64Array(nm * n), tb = btot('hazard', w), bw = bws('hazard'), nb = tb.length;
      var bn = new Float64Array(nb), bd = new Float64Array(nb);
      for (var j = 0; j < n; j++) {
        var o = j * nm;
        for (var m = 0; m < nm; m++) {
          for (var b = 0; b < nb; b++) { bn[b] = 0; bd[b] = 0; }
          for (var i2 = 0; i2 < ni; i2++) {
            if (!(w[i2] > 0)) continue;
            var x;
            if (nx[i2]) { var u = a[i2][o + m]; if (u === 65535) continue; x = u / GS; } else { x = a[i2][j]; if (x !== x) continue; }
            bn[bk[i2]] += w[i2] * x; bd[bk[i2]] += w[i2];
          }
          var num = 0, den = 0;
          for (var b2 = 0; b2 < nb; b2++) {
            if (!(tb[b2] > 0) || !(bw[b2] > 0) || !(bd[b2] > 0) || bd[b2] < C.min_w * tb[b2]) continue;
            num += bw[b2] * (bn[b2] / bd[b2]); den += bw[b2];
          }
          out[o + m] = den > 0 ? num / den : NaN;
        }
      }
      return ks ? out : HZ.set(key, out);
    };
    // type-7 quantiles across GCMs per cell (probs: [0.5] or [0.5, 0.1, 0.9])
    var buf = new Float64Array(256);
    var stats = function(a, n, probs) {
      var np = probs.length, o = [];
      for (var q = 0; q < np; q++) o.push(new Float64Array(n));
      for (var j = 0; j < n; j++) {
        var cnt = 0, b = j * nm;
        for (var m = 0; m < nm; m++) {
          var x = a[b + m];
          if (x !== x) continue;
          var i = cnt++;
          while (i > 0 && buf[i - 1] > x) { buf[i] = buf[i - 1]; i--; }
          buf[i] = x;
        }
        for (var q2 = 0; q2 < np; q2++) {
          if (!cnt) { o[q2][j] = NaN; continue; }
          var h = (cnt - 1) * probs[q2], lo = Math.floor(h), hi = lo + 1 < cnt ? lo + 1 : cnt - 1;
          o[q2][j] = buf[lo] + (h - lo) * (buf[hi] - buf[lo]);
        }
      }
      return o;
    };
    var P3 = [0.5, 0.1, 0.9], P1 = [0.5];
    var geo = C.method === 'geomean', prod = C.method === 'product';
    var risk = function(hz, v, e, n) {
      var rg = new Float64Array(nm * n);
      for (var j = 0; j < n; j++) {
        var o = j * nm, vv = v[j], ee = e[j];
        for (var m = 0; m < nm; m++) {
          var h = hz[o + m];
          if (h !== h) { rg[o + m] = NaN; continue; }
          h = Math.round(h * GS) / GS;
          rg[o + m] = geo ? Math.cbrt(h * vv * ee) : prod ? h * vv * ee : (h + vv + ee) / 3;
        }
      }
      return rg;
    };
    // Risk is monotone in hazard for fixed V and E, and uses hazard rounded
    // to 1e-4 (as stage 40 stores it), so each cell's rounded per-GCM hazard
    // is sorted once per period and H weights; risk quantiles then need only
    // the bracketing order statistics and the high share a binary search.
    var HSo = lru(3);
    var hsort = function(p, ks) {
      var key = p + '|' + wkey('hazard'), c = ks ? null : HSo.get(key);
      if (c) return c;
      var hz = haz(p, ks), n = ks ? ks.length : NC1, s = new Uint16Array(nm * n), cn = new Uint8Array(n);
      for (var j = 0; j < n; j++) {
        var b = j * nm, cnt = 0;
        for (var m = 0; m < nm; m++) {
          var h = hz[b + m];
          if (h !== h) continue;
          var u = Math.round(h * GS), i = cnt++;
          while (i > 0 && s[b + i - 1] > u) { s[b + i] = s[b + i - 1]; i--; }
          s[b + i] = u;
        }
        cn[j] = cnt;
      }
      var o = {hz: hz, s: s, cn: cn};
      return ks ? o : HSo.set(key, o);
    };
    // quantiles of risk (probs) and share of GCMs >= t, from sorted hazard
    var rstats = function(hs, v, e, n, probs, t) {
      var np = probs.length, q = [], sh = t == null ? null : new Float64Array(n), s = hs.s, cn = hs.cn;
      for (var i = 0; i < np; i++) q.push(new Float64Array(n));
      for (var j = 0; j < n; j++) {
        var vv = v[j], ee = e[j], c = cn[j], b = j * nm;
        if (vv !== vv || ee !== ee || !c) {
          for (var i2 = 0; i2 < np; i2++) q[i2][j] = NaN;
          if (sh) sh[j] = NaN;
          continue;
        }
        for (var i3 = 0; i3 < np; i3++) {
          var h = (c - 1) * probs[i3], lo = Math.floor(h), hi = lo + 1 < c ? lo + 1 : c - 1;
          var hl = s[b + lo] / GS, hh = s[b + hi] / GS;
          var a = geo ? Math.cbrt(hl * vv * ee) : prod ? hl * vv * ee : (hl + vv + ee) / 3;
          var a2 = hi === lo ? a : geo ? Math.cbrt(hh * vv * ee) : prod ? hh * vv * ee : (hh + vv + ee) / 3;
          q[i3][j] = a + (h - lo) * (a2 - a);
        }
        if (sh) {
          if (c < nm) { sh[j] = NaN; continue; }
          var L0 = 0, H0 = c;
          while (L0 < H0) {
            var md = (L0 + H0) >> 1, hm = s[b + md] / GS;
            var r = geo ? Math.cbrt(hm * vv * ee) : prod ? hm * vv * ee : (hm + vv + ee) / 3;
            if (r >= t) H0 = md; else L0 = md + 1;
          }
          sh[j] = 100 * (c - L0) / nm;
        }
      }
      return {q: q, sh: sh};
    };
    var thr = function() {
      var key = wall(), c = TH.get(key);
      if (c != null) return c;
      var md = rstats(hsort(D.hist, null), comp('vulnerability', 'base', null), comp('exposure', 'base', null), NC1, P1, null).q[0];
      var med = new Float64Array(NC1), nq = 0;
      for (var j = 0; j < NC1; j++) if (md[j] === md[j]) med[nq++] = md[j];
      med = med.subarray(0, nq).sort();
      var h = (nq - 1) * C.q_high, lo = Math.floor(h);
      return TH.set(key, nq ? med[lo] + (h - lo) * (med[Math.min(lo + 1, nq - 1)] - med[lo]) : NaN);
    };
    var run = function(p, scn, ks, t) {
      var key = p + '|' + scn + '|' + wall(), c = ks ? null : RK.get(key);
      if (c) return c;
      var n = ks ? ks.length : NC1, hs = hsort(p, ks), v = comp('vulnerability', scn, ks), e = comp('exposure', scn, ks);
      if (t == null) t = thr();
      var r = rstats(hs, v, e, n, P3, t);
      var o = {n: n, hz: hs.hz, v: v, e: e, rq: r.q, hs: r.sh, thr: t, hq: null, p: p,
               rg: ks ? risk(hs.hz, v, e, n) : null};
      return ks ? o : RK.set(key, o);
    };
    var hstat = function(o) {
      if (o.hq) return o.hq;
      if (o.n !== NC1) return (o.hq = stats(o.hz, o.n, P3));
      var k = o.p + '|' + wkey('hazard'), c = HQ.get(k);
      o.hq = c || HQ.set(k, stats(o.hz, o.n, P3));
      return o.hq;
    };
    // one composite layer for the map: {a, thr, diff}
    var layer = function(m) {
      var key = m.key, stat = m.stat, i = {median: 0, p10: 1, p90: 2}[stat], a, diff = stat === 'diff';
      if (key === 'vulnerability' || key === 'exposure') {
        a = comp(key, m.scn, null);
        if (diff) { var b0 = comp(key, 'base', null), d = new Float64Array(NC1); for (var j = 0; j < NC1; j++) d[j] = a[j] - b0[j]; a = d; }
      } else {
        var r = run(m.p, m.scn, null);
        if (key === 'hazard') a = hstat(r)[i];
        else if (stat === 'high_share') a = r.hs;
        else if (!diff) a = r.rq[i];
        else { var r0 = run(m.p, 'base', null), d2 = new Float64Array(NC1); for (var j2 = 0; j2 < NC1; j2++) d2[j2] = r.rq[0][j2] - r0.rq[0][j2]; a = d2; }
      }
      return {a: new Float64Array(a), thr: thr(), diff: diff};
    };
    var setW = function(w) { for (var k in w) W[k] = w[k]; };
    var clear = function() { T = null; HI = lru(24); SS = {}; HZ = lru(3); HQ = lru(3); HSo = lru(3); CP = lru(12); RK = lru(4); TH = lru(8); };
    return {AE: AE, f32: f32, nv: nv, arr: arr, score: score, stv: stv, sts: sts, interp: interp, run: run, thr: thr,
            comp: comp, haz: haz, layer: layer, setW: setW, hstat: hstat, W: W, wall: wall, clear: clear, inside: function(k) { return !MK || !!MK[k]; }, peek: function() { return TH.get(wall()); }};
  };
  var SCN = A(cfg.scns), SID = {}, NEX = {};
  if (C) A(C.scn_ids).forEach(function(id) { SID[id] = true; });
  if (N) Object.keys(N.ind).forEach(function(id) { NEX[id] = true; });
  if (C) Object.keys(C.comps).forEach(function(cp) { var z = C.comps[cp]; z.ids = A(z.ids); z.w = A(z.w); z.bk = A(z.bk); z.blocks = A(z.blocks); });
  var ED = {N: N, Q: Q, B: B, C: C, aea: cfg.aea, nex: NEX, sid: SID, hist: cfg.pk.hist};
  var EN = ENGINE(ED), AE = EN.AE, nv = EN.nv, score = EN.score, stv = EN.stv, sts = EN.sts, W = EN.W, RW = {};
  var nm = N ? N.models.length : 0, ncell = N ? N.nc * N.nr : 0;
  var cell = function(ll) {
    var xy = AE.fwd(ll.lng, ll.lat), c = Math.floor((xy[0] - Q.x0) / Q.res), r = Math.floor((Q.y1 - xy[1]) / Q.res);
    if (c < 0 || r < 0 || c >= Q.nc || r >= Q.nr || !EN.inside(r * Q.nc + c)) return null;
    var ctr = AE.inv(Q.x0 + (c + 0.5) * Q.res, Q.y1 - (r + 0.5) * Q.res);
    return {k: r * Q.nc + c, lon: ctr[0], lat: ctr[1]};
  };
  var nul = function(x) { return x === x ? x : null; };
  var gcmv = function(id, p, k) {
    var v = nv(id, p), o = [];
    for (var m = 0; m < nm; m++) o.push(nul(EN.interp(v, m * ncell, k)));
    return o;
  };
  var mcache = {};
  var nmed = function(id, p) {
    var key = id + '|' + p;
    if (mcache[key]) return mcache[key];
    var v = nv(id, p), o = new Float64Array(ncell);
    for (var c = 0; c < ncell; c++) {
      var z = [];
      for (var m = 0; m < nm; m++) z.push(v[m * ncell + c]);
      var q = q7(z, 0.5);
      o[c] = q == null ? NaN : q;
    }
    return (mcache[key] = o);
  };
  // map worker: full-map layers off the main thread (falls back to the main thread)
  var WK = null, wreq = 0, wcb = {}, wmsg = {};
  if (C && N && window.Worker) {
    try {
      var wsrc = 'var ENGINE = ' + ENGINE.toString() + ';\nvar E = null;\n' +
        'onmessage = function(ev) { var m = ev.data; if (m.op === "init") { E = ENGINE(m.D); return; }\n' +
        '  E.setW(m.W); var t0 = performance.now(), o = E.layer(m);\n' +
        '  postMessage({id: m.id, a: o.a, thr: o.thr, diff: o.diff, ms: performance.now() - t0}, [o.a.buffer]); };';
      WK = new Worker(URL.createObjectURL(new Blob([wsrc], {type: 'text/javascript'})));
      WK.onmessage = function(ev) { var f = wcb[ev.data.id]; delete wcb[ev.data.id]; delete wmsg[ev.data.id]; if (f) f(ev.data); };
      WK.onerror = function() { WK = null; Object.keys(wcb).forEach(function(id) { var o = EN.layer(wmsg[id]); o.id = +id; wcb[id](o); }); wcb = {}; };
      WK.postMessage({op: 'init', D: ED});
    } catch (err) { WK = null; }
  }
  var wlayer = function(m, cb) {
    m.id = ++wreq; m.W = {};
    for (var k in W) m.W[k] = W[k];
    if (WK) { wcb[m.id] = cb; wmsg[m.id] = m; WK.postMessage(m); return m.id; }
    var t0 = performance.now(), o = EN.layer(m);
    o.ms = performance.now() - t0;
    cb(o);
    return m.id;
  };

  // ---- state and layer index ----
  var st = {id: cfg.def_id, kind: 'ind', view: 'value', ssp: A(cfg.ssps)[0], hz: 'hist', stat: 'median',
            op: cfg.opacity, hatch: true, cur: null, q: null, chartv: null, scn: 'base'};
  var CIDS = [];
  if (C) ['hazard', 'vulnerability', 'exposure'].forEach(function(cp) {
    var z = C.comps[cp];
    if (z) A(z.ids).forEach(function(id, j) { RW[id] = W[id] = A(z.w)[j]; CIDS.push(id); });
    if (z) A(z.blocks).forEach(function(b) { RW[b.key] = W[b.key] = b.w; CIDS.push(b.key); });
  });
  var custom = function() { return CIDS.some(function(id) { return W[id] !== RW[id]; }); };
  // slots: primary indicator + alternatives (SL = selected id per slot; an
  // alternative in REP also switches off other slots, e.g. stocking_pressure)
  var SLOTS = {}, SL = {}, REP = {}, OFF = {};
  if (C) ['hazard', 'vulnerability', 'exposure'].forEach(function(cp) {
    A((C.comps[cp] || {}).slots).forEach(function(s) {
      SLOTS[s.id] = [s.id].concat(A(s.alts));
      A(s.alts).forEach(function(a) { REP[a] = A((s.rep || {})[a]); });
    });
  });
  var selsync = function() {
    OFF = {};
    Object.keys(SLOTS).forEach(function(s) {
      var c = SLOTS[s], k = c.filter(function(id) { return W[id] > 0; });
      SL[s] = k.length ? k[k.length - 1] : s;
    });
    Object.keys(SLOTS).forEach(function(s) { REP[SL[s]] && A(REP[SL[s]]).forEach(function(r) { OFF[r] = SL[s]; }); });
  };
  var select = function(s, id) {
    var old = SL[s], w = W[old] > 0 ? W[old] : RW[s] || 1;
    SLOTS[s].forEach(function(x) { W[x] = 0; });
    W[id] = w;
    A(REP[old]).forEach(function(r) { if (OFF[r] === old) { SLOTS[r].forEach(function(x) { W[x] = 0; }); W[r] = RW[r]; } });
    A(REP[id]).forEach(function(r) { SLOTS[r].forEach(function(x) { W[x] = 0; }); });
    selsync();
  };
  // URL hash: #<layer id>[&scn=<scenario>][&w=<id>:<weight>,...] (weights that differ from the register)
  var hparse = function() {
    var a = decodeURIComponent(location.hash.replace(/^#/, '')).split('&'), o = {id: a[0], scn: null, w: null};
    a.slice(1).forEach(function(s) {
      var kv = s.split('=');
      if (kv[0] === 'scn' && SCN.indexOf(kv[1]) >= 0) o.scn = kv[1];
      if (kv[0] === 'w') {
        o.w = {};
        String(kv[1] || '').split(',').forEach(function(x) {
          var b = x.split(':');
          if (b.length === 2 && b[0] in RW && isFinite(+b[1])) o.w[b[0]] = Math.max(0, Math.min(5, +b[1]));
        });
      }
    });
    return o;
  };
  var hid = function() { return hparse().id; };
  var happly = function(o) {
    st.scn = o.scn || 'base';
    CIDS.forEach(function(id) { W[id] = o.w && id in o.w ? o.w[id] : RW[id]; });
  };
  var hwrite = function() {
    var s = st.id || '', d = CIDS.filter(function(id) { return W[id] !== RW[id]; });
    if (st.scn !== 'base') s += '&scn=' + st.scn;
    if (d.length) s += '&w=' + d.map(function(id) { return id + ':' + W[id]; }).join(',');
    if (decodeURIComponent(location.hash.replace(/^#/, '')) === s) return;
    try { history.replaceState(null, '', s ? '#' + s : location.pathname + location.search); } catch (err) {}
  };
  happly(hparse());
  selsync();
  A(cfg.tree).forEach(function(sr) { A(sr.comps).forEach(function(c) { A(c.factors).forEach(function(f) {
    A(f.inds).forEach(function(i) { if (i.built) idx[i.id] = i; if (i.built && i.id === hid()) st.id = i.id; });
  }); }); });
  var cidx = {};
  A(cfg.citems).forEach(function(c) { cidx['cmp:' + c.key] = c; });
  if (cidx[hid()]) { st.id = hid(); st.kind = 'cmp'; }
  var period = function() {
    if (st.hz === 'hist') return cfg.pk.hist;
    return cfg.pk[st.hz + '|' + st.ssp];
  };

  A(cfg.layers).forEach(function(g) { on(g, false); });

  // ---- panel ----
  var opt = function(v, t, sel) { return '<option value="' + esc(v) + '"' + (sel ? ' selected' : '') + '>' + esc(t) + '</option>'; };
  var h = '<div class="cra-hd"><span>' + esc(cfg.title) +
    '</span><button type="button" class="cra-tg" title="Collapse">&#8722;</button></div><div class="cra-bd">';
  h += '<div class="cra-sec"><div class="cra-h">Display</div>' +
    '<div class="cra-row cra-vw"><label><input type="radio" name="cra-ty" value="value" checked> Values</label>' +
    '<label><input type="radio" name="cra-ty" value="score"> Scores (0&ndash;1)</label>' +
    '<label title="Median change of the GCMs from their own historical run, with IPCC AR6 robustness hatching">' +
    '<input type="radio" name="cra-ty" value="change"> Change from historical</label></div>' +
    '<div class="cra-row cra-strow" style="display:none"><label>Ensemble <select class="cra-stat"></select></label></div>' +
    '<div class="cra-row"><label>Period <select class="cra-hz">' + opt('hist', cfg.histlab, true) +
    A(cfg.hzs).map(function(z) { return opt(z, cfg.hzlabs[z], false); }).join('') + '</select></label></div>' +
    '<div class="cra-row"><label>Emissions (SSP) <select class="cra-ssp">' +
    A(cfg.ssps).map(function(s, j) { return opt(s, cfg.ssplabs[s], j === 0); }).join('') + '</select></label></div>' +
    (SCN.length > 1 ? '<div class="cra-row"><label title="' + esc(cfg.scn_note) + '">Invasives scenario <select class="cra-scn">' +
      SCN.map(function(s) { return opt(s, cfg.scnlabs[s], s === st.scn); }).join('') + '</select></label></div>' : '') +
    '<div class="cra-row cra-htrow"><label><input type="checkbox" class="cra-hatch" checked> Model agreement hatching</label></div>' +
    '<div class="cra-row"><label>Opacity <input type="range" class="cra-op" min="0" max="1" step="0.05" value="' +
    st.op + '"></label></div>' +
    '<div class="cra-row m" style="color:#666">Click the map (query tool on, top left) for values at a location.</div></div>';
  if (C && N) {
    var CPL = {hazard: 'Hazard (H)', vulnerability: 'Vulnerability (V)', exposure: 'Exposure (E)'};
    h += '<details class="cra-sec cra-wt"><summary class="cra-h" style="display:list-item">Weights</summary>' +
      '<div class="m">Each component is the weighted mean of its blocks (bold rows), each block the weighted mean of its indicators ' +
      '(0 = off); shares are of the block or component total. A block with no data in a cell (e.g. household indicators outside settlements) is left out there. ' +
      'Where a drop-down is shown, an alternative indicator can replace the primary one. ' +
      'Composite layers and the location query are recomputed in the browser.</div>' +
      '<div class="cra-sr">' + esc(A(cfg.tree).length ? A(cfg.tree)[0].code : C.subrisk) + '</div>';
    ['hazard', 'vulnerability', 'exposure'].forEach(function(cp) {
      var z = C.comps[cp];
      if (!z || !A(z.ids).length) return;
      h += '<div class="cra-wc">' + CPL[cp] + '</div>';
      A(z.blocks).forEach(function(bb, bi) {
        if (A(z.blocks).length > 1) h += '<div class="cra-wb" data-key="' + esc(bb.key) + '" data-cp="' + cp + '"><span class="l" title="' + esc(bb.label) + '">' + esc(bb.label) + '</span>' +
          '<input type="range" min="0" max="5" step="0.5" value="' + W[bb.key] + '"><span class="wv"></span><span class="ws"></span></div>';
      A(z.slots).filter(function(s) { return s.block === bb.block; }).forEach(function(s) {
        var lab = function(id) { return idx[id] ? idx[id].label : id; }, al = A(s.alts);
        var nm0 = al.length ? '<select class="cra-wsel" title="Primary indicator or an alternative; composites use the one selected">' +
          [s.id].concat(al).map(function(id, j) { return opt(id, lab(id) + (j ? ' (alternative)' : ''), id === SL[s.id]); }).join('') + '</select>' :
          '<span class="l" title="' + esc(lab(s.id)) + '">' + esc(lab(s.id)) + '</span>';
        h += '<div class="cra-wr' + (A(z.blocks).length > 1 ? ' in' : '') + '" data-slot="' + esc(s.id) + '" data-cp="' + cp + '" data-bk="' + esc(bb.key) + '">' + nm0 +
          '<input type="range" min="0" max="5" step="0.5" value="' + W[SL[s.id]] + '">' +
          '<span class="wv"></span><span class="ws"></span></div>';
      });
      });
    });
    h += '<div class="m" style="margin-top:6px">Risk = ' + esc(C.method === 'geomean' ? 'geometric mean of H, V and E' : C.method) +
      ' per GCM (fixed). High risk = at or above the ' + Math.round(C.q_high * 100) + 'th percentile (RISK_Q_HIGH = ' + C.q_high +
      ') of historical median risk, base invasives scenario, current weights: <span class="cra-thr"></span>.</div>' +
      '<div class="cra-row" style="margin-top:4px"><button type="button" class="cra-wreset">Reset to register</button>' +
      '<button type="button" class="cra-wexp">Export CSV</button></div></details>';
  }
  h += '<div class="cra-sec"><div class="cra-h">Layer</div>';
  h += '<label class="cra-ind" style="margin-left:0"><input type="radio" name="cra-ind" value=""> None</label>';
  if (A(cfg.citems).length) {
    h += '<details class="cra-c" open><summary>Composite indices (GCM ensemble)</summary>';
    A(cfg.citems).forEach(function(c) {
      var id = 'cmp:' + c.key;
      h += '<label class="cra-ind"><input type="radio" name="cra-ind" value="' + esc(id) + '"' +
        (id === st.id ? ' checked' : '') + '> ' + esc(c.label) + '</label>';
    });
    h += '</details>';
  }
  A(cfg.tree).forEach(function(sr) {
    h += '<div class="cra-sr" title="' + esc(sr.desc) + '">' + esc(sr.code) +
      (sr.desc ? ': ' + esc(sr.desc) : '') + '</div>';
    A(sr.comps).forEach(function(c) {
      h += '<details class="cra-c" open><summary>' + esc(c.name) + '</summary>';
      A(c.factors).forEach(function(f) {
        var fi = A(f.inds), op = fi.some(function(i) { return i.id === st.id; });
        h += '<details class="cra-f"' + (op ? ' open' : '') + '><summary>' + esc(f.name) + '</summary>';
        fi.forEach(function(i) {
          var tag = i.role && i.role !== 'Primary' ? '<span class="cra-tag">' + esc(String(i.role).toLowerCase()) + '</span>' : '';
          h += '<label class="cra-ind' + (i.built ? '' : ' off') + '" title="' +
            esc(i.built ? i.q : 'Not built yet (inactive in the indicator register)') + '">' +
            '<input type="radio" name="cra-ind" value="' + esc(i.id) + '"' + (i.built ? '' : ' disabled') +
            (i.id === st.id ? ' checked' : '') + '> ' + esc(i.label) + tag + '</label>';
        });
        h += '</details>';
      });
      h += '</details>';
    });
  });
  h += '</div><div class="cra-sec"><div class="cra-h">Boundaries</div>';
  A(cfg.bounds).forEach(function(b) {
    h += '<label class="cra-ind" style="margin-left:0"><input type="checkbox" class="cra-b" value="' + esc(b.g) + '"' +
      (b.on ? ' checked' : '') + '> <span class="cra-sw" style="border-top-color:' + b.col +
      (b.dash ? ';border-top-style:dashed' : '') + '"></span>' + esc(b.g) + '</label>';
  });
  h += '</div><div class="cra-sec"><div class="cra-h">Basemap</div>';
  A(cfg.bases).forEach(function(b, j) {
    h += '<label class="cra-ind" style="margin-left:0"><input type="radio" name="cra-bm" value="' + esc(b) + '"' +
      (j === 0 ? ' checked' : '') + '> ' + esc(b) + '</label>';
  });
  var seen = {}, srcs = [];
  A(cfg.tree).forEach(function(sr) { A(sr.comps).forEach(function(c) { A(c.factors).forEach(function(f) {
    A(f.inds).forEach(function(i) {
      var s = i.src || {}, k = (s.ds || '') + '|' + (s.pv || '');
      if (!i.built || !s.ds) return;
      if (!seen[k]) { seen[k] = {s: s, ids: []}; srcs.push(seen[k]); }
      seen[k].ids.push(i.label);
    });
  }); }); });
  h += '</div><details class="cra-sec cra-ab"><summary class="cra-h" style="display:list-item">About &amp; data sources</summary>' +
    '<p>' + esc(cfg.about) + '</p>' +
    (C ? '<p class="m">Composite: component index = weighted mean of indicator scores; risk = ' +
      esc(C.method === 'geomean' ? 'geometric mean of hazard, vulnerability and exposure' : C.method) +
      ', computed per GCM. &ldquo;High risk&rdquo; = at or above the ' + Math.round(C.q_high * 100) +
      'th percentile of historical median risk (<span class="cra-thr">' + sfmt(C.thr_r) + '</span>; base invasives scenario, current weights). ' +
      'Composite layers are computed in the browser from the indicator scores, with the weights under Weights.</p>' +
      (SCN.length > 1 ? '<p class="m">Invasives scenarios: riparian invaded = every grassland, bare, indigenous bush, burnt or ' +
        'wetland pixel within 100 m of an NFEPA river becomes alien; riparian cleared = aliens within that zone removed; ' +
        'all aliens cleared = every alien pixel removed. Plantation pine and gum (SANLC 2022 planted forest) are kept when clearing. ' +
        'Scores use the base normalisation bounds. ' + esc(cfg.scn_note) + '</p>' : '') : '') +
    '<p class="m">Hatching (IPCC AR6 advanced method): a GCM&rsquo;s change is significant when it exceeds ' +
    '1.645 &times; its interannual standard deviation &times; &radic;(1/n<sub>hist</sub> + 1/n<sub>future</sub>) ' +
    '(rainfall CV: permutation test). No hatching = robust signal (&ge;66% of GCMs significant and &ge;80% agree on the sign); ' +
    'single lines = no change or no robust signal (&lt;66% significant); crossed lines = conflicting signals (&ge;66% significant, &lt;80% agree).</p>' +
    '<p><b>' + link(cfg.cat, 'Indicator catalogue') +
    '</b>: definitions, data sources, processing and status of every layer.</p><ul>';
  srcs.forEach(function(x) {
    var s = x.s, u = A(s.url);
    h += '<li><b>' + esc(s.pv || '') + '</b>' + (s.pv ? ': ' : '') + esc(s.ds) + (s.yr ? ' (' + esc(s.yr) + ')' : '') +
      '<div class="m">Used for: ' + esc(x.ids.join('; ')) + '</div>' +
      (s.lic ? '<div class="m">Access / licence: ' + esc(s.lic) + '</div>' : '') +
      (s.cite ? '<div class="m">Cite: ' + esc(s.cite) + '</div>' : '') +
      (u.length ? '<div class="m">' + u.map(function(v) { return link(v, 'Data link'); }).join(' &middot; ') + '</div>' : '') + '</li>';
  });
  h += '</ul><p class="m">' + esc(cfg.base_credit) + '</p><p class="m">Code and methods: ' + link(cfg.repo) + '</p></details></div>';

  var panel = L.control({position: 'topright'});
  panel.onAdd = function() {
    var d = L.DomUtil.create('div', 'cra-panel');
    d.innerHTML = h;
    L.DomEvent.disableClickPropagation(d);
    L.DomEvent.disableScrollPropagation(d);
    return d;
  };
  panel.addTo(map);
  var pd = panel.getContainer(), hzSel = pd.querySelector('.cra-hz'), sspSel = pd.querySelector('.cra-ssp'),
      statSel = pd.querySelector('.cra-stat');

  var legend = L.control({position: 'bottomleft'});
  legend.onAdd = function() { return L.DomUtil.create('div', 'cra-legend'); };
  legend.addTo(map);
  var ld = legend.getContainer();

  // ---- change layer (native grid, drawn client-side) ----
  map.createPane('craCmp');
  map.getPane('craCmp').style.zIndex = 395;
  map.createPane('craChg');
  map.getPane('craChg').style.zIndex = 390;
  var chg = {vals: null, cls: null, max: 1, worse: 1};
  var DIV = ['#2166ac', '#4393c3', '#92c5de', '#d1e5f0', '#f7f7f7', '#fddbc7', '#f4a582', '#d6604d', '#b2182b'];
  var hex = function(c) { return [1, 3, 5].map(function(i) { return parseInt(c.substr(i, 2), 16); }); };
  var divcol = function(t) {
    t = Math.max(0, Math.min(1, t)) * (DIV.length - 1);
    var i = Math.min(Math.floor(t), DIV.length - 2), f = t - i, a = hex(DIV[i]), b = hex(DIV[i + 1]);
    return 'rgb(' + a.map(function(v, k) { return Math.round(v + f * (b[k] - v)); }).join(',') + ')';
  };
  var chgCol = function(v) { return divcol(0.5 + 0.5 * chg.worse * v / chg.max); };
  var hatch = function(ctx, x0, y0, w, hh, ox, oy, cl) {
    var sp = 7;
    ctx.save(); ctx.beginPath(); ctx.rect(x0, y0, w, hh); ctx.clip();
    ctx.strokeStyle = 'rgba(0,0,0,0.55)'; ctx.lineWidth = 1; ctx.beginPath();
    var o1 = (((-ox - oy) % sp) + sp) % sp;
    for (var t = o1; t <= 512; t += sp) { ctx.moveTo(t, 0); ctx.lineTo(t - 256, 256); }
    if (cl === 3) {
      var o2 = (((oy - ox) % sp) + sp) % sp;
      for (var u = o2 - 256; u <= 256; u += sp) { ctx.moveTo(u, 0); ctx.lineTo(u + 256, 256); }
    }
    ctx.stroke(); ctx.restore();
  };
  var ChgLayer = L.GridLayer.extend({
    createTile: function(c) {
      var t = L.DomUtil.create('canvas'), sz = this.getTileSize();
      t.width = sz.x; t.height = sz.y;
      if (!chg.vals) return t;
      var ctx = t.getContext('2d'), z = c.z, ox = c.x * sz.x, oy = c.y * sz.y;
      for (var j = 0; j < N.nr; j++) for (var i = 0; i < N.nc; i++) {
        var k = j * N.nc + i, v = chg.vals[k];
        if (!ok(v)) continue;
        var p1 = map.project([N.y1 - j * N.dy, N.x0 + i * N.dx], z), p2 = map.project([N.y1 - (j + 1) * N.dy, N.x0 + (i + 1) * N.dx], z);
        var x0 = p1.x - ox, y0 = p1.y - oy, w = p2.x - p1.x, hh = p2.y - p1.y;
        if (x0 > sz.x || y0 > sz.y || x0 + w < 0 || y0 + hh < 0) continue;
        ctx.globalAlpha = st.op; ctx.fillStyle = chgCol(v); ctx.fillRect(x0, y0, w, hh);
        ctx.globalAlpha = 1;
        var cl = chg.cls ? chg.cls[k] : 0;
        if (st.hatch && (cl === 2 || cl === 3)) hatch(ctx, x0, y0, w, hh, ox, oy, cl);
      }
      return t;
    }
  });
  var chgL = new ChgLayer({pane: 'craChg', tileSize: 256});
  var chgOn = false;
  var swatch = function(cl) {
    var c = document.createElement('canvas'); c.width = 26; c.height = 14;
    var x = c.getContext('2d'); x.fillStyle = '#f7f7f7'; x.fillRect(0, 0, 26, 14);
    if (cl > 1) hatch(x, 0, 0, 26, 14, 0, 0, cl);
    return c.toDataURL();
  };
  var SW = {1: swatch(1), 2: swatch(2), 3: swatch(3)};
  var CLS = {1: 'Robust signal', 2: 'No change or no robust signal', 3: 'Conflicting signals'};

  // per-GCM change at native cells for indicator id, period p
  var nchg = function(id, p) {
    var d = N.ind[id], fv = nv(id, p), hv = nv(id, cfg.pk.hist), out = [];
    for (var k = 0; k < ncell; k++) {
      var dd = [];
      for (var m = 0; m < nm; m++) {
        var a = fv[m * ncell + k], b = hv[m * ncell + k];
        if (ok(a) && ok(b)) dd.push(d.rel ? (b > 0 ? 100 * (a - b) / b : null) : a - b);
      }
      out.push(q7(dd, 0.5));
    }
    return out;
  };
  var chgMax = {};
  var maxAbs = function(id) {
    if (chgMax[id]) return chgMax[id];
    var mx = 0;
    A(cfg.periods).forEach(function(p) {
      if (p === cfg.pk.hist || !(p in N.ind[id].v)) return;
      nchg(id, p).forEach(function(v) { if (ok(v)) mx = Math.max(mx, Math.abs(v)); });
    });
    return (chgMax[id] = mx || 1);
  };

  // ---- composite overlay: 1 km grid resampled (nearest) to a Web Mercator canvas ----
  var PAL = {
    YlOrRd: ['#ffffcc', '#ffeda0', '#fed976', '#feb24c', '#fd8d3c', '#fc4e2a', '#e31a1c', '#bd0026', '#800026'],
    Purples: ['#fcfbfd', '#efedf5', '#dadaeb', '#bcbddc', '#9e9ac8', '#807dba', '#6a51a3', '#54278f', '#3f007d'],
    Div: DIV
  };
  var lut = function(cols) {
    var o = new Uint8ClampedArray(256 * 3), n = cols.length - 1;
    for (var i = 0; i < 256; i++) {
      var t = i / 255 * n, k = Math.min(Math.floor(t), n - 1), f = t - k, a = hex(cols[k]), b = hex(cols[k + 1]);
      for (var c = 0; c < 3; c++) o[i * 3 + c] = Math.round(a[c] + f * (b[c] - a[c]));
    }
    return o;
  };
  var LUT = {YlOrRd: lut(PAL.YlOrRd), Purples: lut(PAL.Purples), Div: lut(PAL.Div)};
  var MG = null;
  var mgrid = function() {
    if (MG) return MG;
    var lon0 = Infinity, lon1 = -Infinity, lat0 = Infinity, lat1 = -Infinity, R0 = 6378137, d2r = Math.PI / 180;
    var edge = function(x, y) {
      var ll = AE.inv(x, y);
      lon0 = Math.min(lon0, ll[0]); lon1 = Math.max(lon1, ll[0]); lat0 = Math.min(lat0, ll[1]); lat1 = Math.max(lat1, ll[1]);
    };
    for (var c = 0; c <= Q.nc; c++) { edge(Q.x0 + c * Q.res, Q.y1); edge(Q.x0 + c * Q.res, Q.y1 - Q.nr * Q.res); }
    for (var r = 0; r <= Q.nr; r++) { edge(Q.x0, Q.y1 - r * Q.res); edge(Q.x0 + Q.nc * Q.res, Q.y1 - r * Q.res); }
    var my = function(lat) { return R0 * Math.log(Math.tan(Math.PI / 4 + lat * d2r / 2)); };
    var X0 = R0 * lon0 * d2r, X1 = R0 * lon1 * d2r, Y0 = my(lat0), Y1 = my(lat1);
    var w = Q.nc * 3, h = Math.round(w * (Y1 - Y0) / (X1 - X0)), ix = new Int32Array(w * h);
    for (var py = 0; py < h; py++) {
      var lat = (2 * Math.atan(Math.exp((Y1 - (py + 0.5) * (Y1 - Y0) / h) / R0)) - Math.PI / 2) / d2r;
      for (var px = 0; px < w; px++) {
        var xy = AE.fwd((X0 + (px + 0.5) * (X1 - X0) / w) / R0 / d2r, lat);
        var cc = Math.floor((xy[0] - Q.x0) / Q.res), rr = Math.floor((Q.y1 - xy[1]) / Q.res);
        ix[py * w + px] = cc < 0 || rr < 0 || cc >= Q.nc || rr >= Q.nr ? -1 : rr * Q.nc + cc;
      }
    }
    return (MG = {w: w, h: h, ix: ix, b: [[lat0, lon0], [lat1, lon1]]});
  };
  // canvas element used directly as an image overlay (no PNG encoding)
  var CanvasOverlay = L.ImageOverlay.extend({
    _initImage: function() {
      var c = this._image = this._url;
      L.DomUtil.addClass(c, 'leaflet-image-layer');
      if (this._zoomAnimated) L.DomUtil.addClass(c, 'leaflet-zoom-animated');
      c.style.imageRendering = 'pixelated';
      c.onselectstart = L.Util.falseFn; c.onmousemove = L.Util.falseFn;
    }
  });
  var cvs = document.createElement('canvas'), ov = null;
  var paint = function(a, pal, lo, hi) {
    var g = mgrid(), L3 = LUT[pal];
    if (cvs.width !== g.w) { cvs.width = g.w; cvs.height = g.h; }
    var ctx = cvs.getContext('2d'), im = ctx.createImageData(g.w, g.h), d = im.data;
    for (var i = 0; i < g.ix.length; i++) {
      var k = g.ix[i], v = k < 0 ? NaN : a[k];
      if (v !== v) continue;
      var t = Math.round(Math.max(0, Math.min(1, (v - lo) / (hi - lo))) * 255) * 3;
      d[i * 4] = L3[t]; d[i * 4 + 1] = L3[t + 1]; d[i * 4 + 2] = L3[t + 2]; d[i * 4 + 3] = 255;
    }
    ctx.putImageData(im, 0, 0);
    if (!ov) ov = new CanvasOverlay(cvs, g.b, {opacity: st.op, interactive: false, pane: 'craCmp'});
    if (!map.hasLayer(ov)) map.addLayer(ov);
    ov.setOpacity(st.op);
  };
  var unpaint = function() { if (ov && map.hasLayer(ov)) map.removeLayer(ov); };
  var THW = {};
  var thrKnown = function() { var k = EN.wall(); return k in THW ? THW[k] : EN.peek() != null ? EN.peek() : null; };
  var thrNow = function() { var t = thrKnown(); return t != null ? t : EN.thr(); };

  var front = function() { if (st.cur) G(st.cur).eachLayer(function(l) { if (l.bringToFront) l.bringToFront(); }); };
  var setOp = function() {
    if (st.cur) G(st.cur).eachLayer(function(l) { if (l.setOpacity) l.setOpacity(st.op); });
    if (ov) ov.setOpacity(st.op);
    if (chgOn) chgL.redraw();
  };
  var srcLine = function(i) {
    var s = i.src || {}, u = A(s.url);
    if (!s.ds) return '';
    var t = 'Source: ' + (s.pv ? s.pv + ', ' : '') + s.ds;
    return '<div class="src">' + (u.length ? link(u[0], t) : esc(t)) + (s.lic ? '<br>' + esc(s.lic) : '') + '</div>';
  };
  var catLine = function(i) {
    return '<div class="src"><a href="' + esc(cfg.cat) + '#' + encodeURIComponent(i.id) +
      '" target="_blank" rel="noopener">Layer details in the indicator catalogue &rarr;</a></div>';
  };
  if (map.attributionControl) map.attributionControl.addAttribution(
    'CRA layers: ' + link(cfg.repo, 'Umzimvubu CRA') + ' (sources under About)');

  var setDis = function(sel, d) { sel.disabled = d; sel.parentNode.className = d ? 'dis' : ''; };

  function draw() {
    if (st.cur) on(st.cur, false);
    st.cur = null;
    if (chgOn) { map.removeLayer(chgL); chgOn = false; }
    if (st.kind !== 'cmp') unpaint();
    st.pend = null;
    hwrite();
    wsync();
    var vw = pd.querySelector('.cra-vw'), sr = pd.querySelector('.cra-strow'), hr = pd.querySelector('.cra-htrow');
    var i = st.kind === 'cmp' ? cidx[st.id] : idx[st.id];
    if (!i) { ld.style.display = 'none'; setDis(hzSel, true); setDis(sspSel, true); renderQ(); return; }
    var ps = A(i.periods), stat = st.kind === 'cmp';
    var dynamic = ps.indexOf('baseline') < 0;
    var canChg = !stat && i.nex && N && N.ind[i.id];
    vw.style.display = stat ? 'none' : '';
    sr.style.display = stat ? '' : 'none';
    each('input[name=cra-ty]', function(e) {
      if (e.value === 'change') { e.disabled = !canChg; e.parentNode.className = canChg ? '' : 'dis'; }
    });
    if (st.view === 'change' && !canChg) {
      st.view = 'value';
      each('input[name=cra-ty]', function(e) { e.checked = e.value === 'value'; });
    }
    var isChg = !stat && st.view === 'change';
    if (isChg && st.hz === 'hist') { st.hz = A(cfg.hzs)[A(cfg.hzs).length - 1]; hzSel.value = st.hz; }
    hzSel.options[0].disabled = isChg;
    setDis(hzSel, !dynamic);
    setDis(sspSel, !dynamic || st.hz === 'hist');
    hr.style.display = isChg ? '' : 'none';
    if (stat) {
      if (A(i.stats).indexOf(st.stat) < 0) st.stat = A(i.stats)[0];
      statSel.innerHTML = A(i.stats).map(function(s) { return opt(s, i.slabs[s], s === st.stat); }).join('');
    }
    var p = dynamic ? period() : 'baseline';
    if (ps.indexOf(p) < 0) p = ps[0];
    ld.style.display = '';
    if (isChg) {
      var d = N.ind[i.id];
      chg.vals = nchg(i.id, p); chg.cls = d.cls[p] ? A(d.cls[p]) : null;
      chg.max = maxAbs(i.id); chg.worse = i.dir == -1 ? -1 : 1;
      map.addLayer(chgL); chgOn = true; chgL.redraw();
      var u = d.rel ? '%' : (i.units || '');
      var cols = []; for (var c = 0; c <= 8; c++) cols.push(chgCol(chg.max * (c / 4 - 1)));
      var hk = chg.cls ? [1, 2, 3].map(function(k) {
        return '<div class="hk"><img src="' + SW[k] + '" width="26" height="14" style="border:1px solid #999"> ' + CLS[k] + '</div>';
      }).join('') : '<div class="n">Robustness hatching not available (re-run 201).</div>';
      ld.innerHTML = '<div class="t">' + esc(i.label) + '</div><div class="s">Median change of ' + nm + ' GCMs from historical' +
        (u ? ' (' + esc(u) + ')' : '') + '<br>' + esc(cfg.plabs[p] || p) + '</div>' +
        '<div class="bar" style="background:linear-gradient(to right,' + cols.join(',') + ')"></div>' +
        '<div class="ax"><span>' + fmt(-chg.max) + '</span><span>0</span><span>+' + fmt(chg.max) + '</span></div>' +
        '<div class="n">Red = change towards higher risk. Native ~25 km climate grid.</div>' + hk +
        '<div class="n">IPCC AR6 method; see About.</div>' + srcLine(i) + catLine(i);
    } else if (stat && i.key === 'stability') {
      if (!Q.stab.a) Q.stab.a = EN.f32(Q.stab.v);
      paint(Q.stab.a, 'Purples', 0, 1);
      ld.innerHTML = '<div class="t">' + esc(i.label) + '</div><div class="s">Share of ' + Q.stab.n +
        ' weighting variants in which the cell is in the top 20% of historical median risk</div>' +
        '<div class="bar" style="background:linear-gradient(to right,' + PAL.Purples.join(',') + ')"></div>' +
        '<div class="ax"><span>0</span><span>1</span></div>' +
        '<div class="n">1 = a hotspot under every variant; 0 = never. Variants: block shares 0.3&ndash;0.7 in V and E, each alternative indicator, ' +
        'blocks rescaled to 0&ndash;1. Fixed layer (base invasives scenario, register weights as reference): it does not change with the Weights panel.</div>' +
        '<div class="n" title="' + esc(A(Q.stab.vars).join('; ')) + '">Hover for the list of variants.</div>';
    } else if (stat) {
      var dyn = ps.indexOf('baseline') < 0, sn = i.key === 'risk' || i.key === 'vulnerability', wk = EN.wall();
      var head = '<div class="t">' + esc(i.label) + (custom() ? '<span class="cra-badge" title="Weights or indicators differ from the indicator register">Custom weights</span>' : '') + '</div>';
      var busy = setTimeout(function() { ld.innerHTML = head + '<div class="n">Computing&hellip;</div>'; }, 150);
      var stat0 = st.stat, scn0 = st.scn, t0 = performance.now();
      st.pend = wlayer({op: 'layer', key: i.key, stat: stat0, p: p, scn: scn0}, function(o) {
        clearTimeout(busy);
        THW[wk] = o.thr;
        if (o.id !== st.pend && o.id != null) return;
        var a = o.a, pal = i.key === 'risk' && stat0 === 'high_share' ? 'Purples' : o.diff ? 'Div' : 'YlOrRd';
        var lo = 0, hi = pal === 'Purples' ? 100 : 1;
        if (o.diff) {
          var mx = 0;
          for (var k = 0; k < a.length; k++) if (a[k] === a[k]) mx = Math.max(mx, Math.abs(a[k]));
          hi = Math.max(mx, 0.01); lo = -hi;
        }
        paint(a, pal, lo, hi);
        st.ms = performance.now() - t0;
        var sub = stat0 === 'high_share' ? '% of GCMs at or above the high-risk threshold (' + sfmt(o.thr) + ')' :
          stat0 === 'index' ? 'Index: 0 = lowest, 1 = highest' :
          stat0 === 'diff' ? (i.key === 'risk' ? 'Median risk' : 'Index') + ', ' + cfg.scnlabs[scn0] + ' minus base' :
          i.slabs[stat0] + ' (0 = lowest, 1 = highest)';
        ld.innerHTML = head + '<div class="s">' + esc(sub) + '<br>' + (dyn ? esc(cfg.plabs[p] || p) + '<br>' : '') +
          (SCN.length > 1 && sn ? 'Invasives: ' + esc(cfg.scnlabs[scn0]) : '') + '</div>' +
          '<div class="bar" style="background:linear-gradient(to right,' + PAL[pal].join(',') + ')"></div><div class="ax"><span>' +
          (o.diff ? fmt(lo) + '</span><span>0</span><span>+' + fmt(hi) : fmt(lo) + '</span><span>' + fmt(hi)) + '</span></div>' +
          (o.diff ? '<div class="n">Red = higher ' + (i.key === 'risk' ? 'risk' : 'vulnerability') + ' than the base scenario.' +
            (scn0 === 'base' ? ' Choose an invasives scenario to compare.' : '') + '</div>' : '') +
          (SCN.length > 1 && sn && (scn0 !== 'base' || o.diff) ? '<div class="sn">' + esc(cfg.scn_note) + '</div>' : '') +
          '<div class="n">Computed in the browser from the indicator scores (' + Math.round(st.ms) + ' ms' +
          (WK ? ', background worker' : '') + ').</div>';
        wsync();
      });
    } else {
      var key = [st.id, st.view].join('|'), ps2 = p;
      if (i.scn && st.scn !== 'base') ps2 = p + '_' + st.scn;
      st.cur = key + '|' + ps2;
      on(st.cur, true);
      setOp();
      front();
      var lg = cfg.legends[key];
      var sub2 = st.view === 'score' ? 'Score: 0 = lowest, 1 = highest risk' : 'Value' + (i.units ? ' (' + i.units + ')' : '') +
        (i.nex ? ': median of ' + nm + ' GCMs' : '');
      var note = st.view === 'value' ? (i.dir == -1 ? 'Lower values = higher risk' : 'Higher values = higher risk') : '';
      ld.innerHTML = '<div class="t">' + esc(i.label) + '</div><div class="s">' + esc(sub2) + '<br>' +
        esc(cfg.plabs[p] || p) + (i.scn ? '<br>Invasives: ' + esc(cfg.scnlabs[st.scn]) : '') +
        '</div><div class="bar" style="background:linear-gradient(to right,' +
        A(lg.cols).join(',') + ')"></div><div class="ax"><span>' + fmt(lg.min) + '</span><span>' +
        fmt(lg.max) + '</span></div>' + (note ? '<div class="n">' + note + '</div>' : '') +
        (i.scn && st.scn !== 'base' ? '<div class="sn">' + esc(cfg.scn_note) + '</div>' : '') +
        srcLine(i) + catLine(i);
    }
    renderQ();
  }

  // ---- location query ----
  var qmode = true, qmk = null;
  var qbtn = L.control({position: 'topleft'});
  qbtn.onAdd = function() {
    var b = L.DomUtil.create('button', 'cra-qbtn on');
    b.type = 'button'; b.title = 'Query a location (click the map)';
    b.innerHTML = '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2"><circle cx="12" cy="12" r="7"/>' +
      '<path d="M12 2v5M12 17v5M2 12h5M17 12h5"/></svg>';
    L.DomEvent.disableClickPropagation(b);
    L.DomEvent.on(b, 'click', function() {
      qmode = !qmode;
      b.className = 'cra-qbtn' + (qmode ? ' on' : '');
      b.style.color = qmode ? '#fff' : '#333';
      map.getContainer().classList.toggle('cra-qmode', qmode);
    });
    b.style.color = '#fff';
    return b;
  };
  qbtn.addTo(map);
  map.getContainer().classList.add('cra-qmode');
  var qc = L.control({position: 'topleft'});
  qc.onAdd = function() {
    var d = L.DomUtil.create('div', 'cra-q');
    d.style.display = 'none';
    L.DomEvent.disableClickPropagation(d);
    L.DomEvent.disableScrollPropagation(d);
    return d;
  };
  qc.addTo(map);
  var qd = qc.getContainer();

  var compute = function(cl, p) {
    var o = {ind: {}, cmp: null};
    Object.keys(idx).forEach(function(id) {
      var i = idx[id];
      if (i.nex && N && N.ind[id] && N.ind[id].v[p]) {
        var g = gcmv(id, p, cl.k);
        var med = nul(EN.interp(nmed(id, p), 0, cl.k));
        o.ind[id] = {g: g, v: med, p10: q7(g, 0.1), p90: q7(g, 0.9), sc: score(id, med)};
      } else if (!i.nex && Q.st[id]) {
        o.ind[id] = {v: stv(id, cl.k, st.scn), sc: sts(id, cl.k, st.scn)};
      }
    });
    if (C && N) {
      var r = EN.run(p, st.scn, new Int32Array([cl.k]), thrNow()), hm = [], rm = [];
      for (var m = 0; m < nm; m++) { hm.push(nul(r.hz[m])); rm.push(nul(r.rg[m])); }
      o.cmp = {h: hm, r: rm, v: nul(r.v[0]), e: nul(r.e[0]),
               hq: EN.hstat(r).map(function(a) { return nul(a[0]); }), rq: r.rq.map(function(a) { return nul(a[0]); }),
               hs: nul(r.hs[0]), thr: r.thr};
    }
    return o;
  };
  var gcmChg = function(id, p, cl) {
    var d = N.ind[id], f = gcmv(id, p, cl.k), b = gcmv(id, cfg.pk.hist, cl.k);
    return f.map(function(v, m) { return ok(v) && ok(b[m]) ? (d.rel ? (b[m] > 0 ? 100 * (v - b[m]) / b[m] : null) : v - b[m]) : null; });
  };
  var ncellAt = function(lon, lat) {
    var i = Math.floor((lon - N.x0) / N.dx), j = Math.floor((N.y1 - lat) / N.dy);
    return i < 0 || j < 0 || i >= N.nc || j >= N.nr ? -1 : j * N.nc + i;
  };
  var chart = function(rows, xl, thr) {
    var W = 330, rh = 22, top = 6, lw = 70, H = top + rows.length * rh + 26, all = [];
    rows.forEach(function(r) { r.v.forEach(function(v) { if (ok(v)) all.push(v); }); });
    if (thr != null) all.push(thr);
    if (!all.length) return '<div class="m">No GCM values at this location.</div>';
    var lo = Math.min.apply(null, all), hi = Math.max.apply(null, all);
    if (hi === lo) { lo -= 0.5; hi += 0.5; }
    var pad = (hi - lo) * 0.05; lo -= pad; hi += pad;
    var X = function(v) { return lw + (v - lo) / (hi - lo) * (W - lw - 8); };
    var s = '<svg class="chart" width="' + W + '" height="' + H + '" viewBox="0 0 ' + W + ' ' + H + '">';
    if (thr != null) s += '<line x1="' + X(thr) + '" x2="' + X(thr) + '" y1="' + top + '" y2="' + (top + rows.length * rh) +
      '" stroke="#b2182b" stroke-dasharray="3 3"><title>High-risk threshold ' + sfmt(thr) + '</title></line>';
    if (lo < 0 && hi > 0 && thr == null) s += '<line x1="' + X(0) + '" x2="' + X(0) + '" y1="' + top + '" y2="' + (top + rows.length * rh) + '" stroke="#999"/>';
    rows.forEach(function(r, j) {
      var y = top + j * rh + rh / 2, v = r.v.filter(ok);
      s += '<text x="0" y="' + (y + 3) + '">' + esc(r.lab) + '</text>';
      if (!v.length) return;
      var a = q7(v, 0.1), b = q7(v, 0.9), md = q7(v, 0.5);
      s += '<line x1="' + X(a) + '" x2="' + X(b) + '" y1="' + y + '" y2="' + y + '" stroke="#bbb" stroke-width="6" stroke-linecap="round"><title>P10&ndash;P90: ' +
        fmt(a) + ' to ' + fmt(b) + '</title></line>';
      r.v.forEach(function(z, m) {
        if (!ok(z)) return;
        var f = r.f ? r.f[m] : true;
        s += '<circle cx="' + X(z).toFixed(1) + '" cy="' + (y + ((m % 3) - 1) * 3) + '" r="2.6" fill="' + (f ? r.col : '#fff') +
          '" stroke="' + r.col + '" stroke-width="1"><title>' + esc(N.models[m]) + ': ' + fmt(z) +
          (r.f ? (f ? ' (significant change)' : ' (not significant)') : '') + '</title></circle>';
      });
      s += '<line x1="' + X(md) + '" x2="' + X(md) + '" y1="' + (y - 7) + '" y2="' + (y + 7) + '" stroke="#111" stroke-width="2"><title>Median ' + fmt(md) + '</title></line>';
    });
    var yb = top + rows.length * rh + 4;
    s += '<line x1="' + lw + '" x2="' + (W - 8) + '" y1="' + yb + '" y2="' + yb + '" stroke="#999"/>';
    [lo + pad, (lo + hi) / 2, hi - pad].forEach(function(v) {
      s += '<text x="' + X(v) + '" y="' + (yb + 12) + '" text-anchor="middle">' + fmt(v) + '</text>';
    });
    s += '<text x="' + ((lw + W) / 2) + '" y="' + (yb + 22) + '" text-anchor="middle">' + esc(xl) + '</text></svg>';
    return s;
  };
  var SCOL = {hist: '#555', ssp126: '#1a9850', ssp245: '#2c7bb6', ssp370: '#f46d43', ssp585: '#a50026'};

  function renderQ() {
    if (!st.q) { qd.style.display = 'none'; return; }
    var cl = st.q, p = period() || cfg.pk.hist, hz = st.hz === 'hist' ? A(cfg.hzs)[A(cfg.hzs).length - 1] : st.hz;
    var o = compute(cl, p), s = '';
    s += '<div class="cra-hd"><span>Location ' + cl.lat.toFixed(4) + ', ' + cl.lon.toFixed(4) +
      '</span><button type="button" class="cra-tg cra-qx" title="Close">&times;</button></div><div class="qb">';
    s += '<div class="m">1 km cell centre; climate values interpolated from the ~25 km GCM grid as in the pipeline. ' +
      esc(cfg.plabs[p] || p) + '.</div>';
    if (o.cmp) {
      var c = o.cmp, rg = function(q) { return '<span class="rg">[' + sfmt(q[1]) + '&ndash;' + sfmt(q[2]) + ']</span>'; };
      s += '<div class="cra-h">Composite (median of ' + nm + ' GCMs [P10&ndash;P90])' +
        (custom() ? '<span class="cra-badge">Custom weights</span>' : '') + '</div>' +
        (SCN.length > 1 ? '<div class="m">Invasives scenario: ' + esc(cfg.scnlabs[st.scn]) + '</div>' : '') + '<table>' +
        '<tr><td><b>Climate risk</b></td><td class="n"><b>' + sfmt(c.rq[0]) + '</b> ' + rg(c.rq) + '</td></tr>' +
        '<tr><td>GCMs with high risk</td><td class="n">' + (ok(c.hs) ? Math.round(c.hs) + '%' : '&ndash;') + '</td></tr>' +
        '<tr><td>Hazard index</td><td class="n">' + sfmt(c.hq[0]) + ' ' + rg(c.hq) + '</td></tr>' +
        '<tr><td>Vulnerability index</td><td class="n">' + sfmt(c.v) + '</td></tr>' +
        '<tr><td>Exposure index</td><td class="n">' + sfmt(c.e) + '</td></tr>' +
        (Q.stab ? '<tr><td title="Share of ' + Q.stab.n + ' weighting variants with this cell in the top 20% of historical risk (register weights, base scenario)">Hotspot stability</td><td class="n">' +
          (function() { if (!Q.stab.a) Q.stab.a = EN.f32(Q.stab.v); var z = Q.stab.a[cl.k]; return z === z ? Math.round(z * Q.stab.n) + ' of ' + Q.stab.n : '&ndash;'; })() + '</td></tr>' : '') +
        '</table>';
    }
    var nk = N ? ncellAt(cl.lon, cl.lat) : -1;
    if (N) {
      var opts = [];
      if (C) { opts.push(['risk', 'Climate risk']); opts.push(['hazard', 'Hazard index']); }
      Object.keys(idx).forEach(function(id) { if (idx[id].nex && N.ind[id]) { opts.push([id, idx[id].label]); opts.push([id + '|chg', idx[id].label + ' (change)']); } });
      if (!st.chartv || !opts.some(function(z) { return z[0] === st.chartv; }))
        st.chartv = st.kind === 'ind' && idx[st.id] && idx[st.id].nex ? st.id + (st.view === 'change' ? '|chg' : '') : opts[0][0];
      s += '<div class="cra-h">Spread across GCMs (' + esc(cfg.hzlabs[hz] || hz) + ')</div>' +
        '<div class="cra-row"><select class="cra-chv">' + opts.map(function(z) { return opt(z[0], z[1], z[0] === st.chartv); }).join('') + '</select></div>';
      var cv = st.chartv, isC = /\|chg$/.test(cv), id = cv.replace(/\|chg$/, ''), rows2 = [], thr = null, xl = '';
      var pl = [];
      if (!isC) pl.push(['hist', cfg.pk.hist]);
      A(cfg.ssps).forEach(function(sp) { var q = cfg.pk[hz + '|' + sp]; if (q) pl.push([sp, q]); });
      pl.forEach(function(z) {
        var lab = z[0] === 'hist' ? 'Historical' : cfg.ssplabs[z[0]], v, f = null;
        if (cv === 'risk' || cv === 'hazard') {
          var oo = compute(cl, z[1]);
          v = cv === 'risk' ? oo.cmp.r : oo.cmp.h;
          if (cv === 'risk') f = v.map(function(x) { return ok(x) && x >= thrNow(); });
        } else if (isC) {
          v = gcmChg(id, z[1], cl);
          var sg = N.ind[id].sig[z[1]];
          if (sg && nk >= 0) f = N.models.map(function(m, j) { return sg.charAt(j * ncell + nk) === '1'; });
        } else {
          v = gcmv(id, z[1], cl.k);
        }
        rows2.push({lab: lab, v: v, f: f, col: SCOL[z[0]] || '#333'});
      });
      var nt = '';
      if (cv === 'risk') { thr = thrNow(); xl = 'Risk (0-1)'; nt = ' Dashed line = high-risk threshold; filled dot = GCM with high risk.'; }
      else if (cv === 'hazard') xl = 'Hazard index (0-1)';
      else if (isC) { xl = 'Change from historical' + (N.ind[id].rel ? ' (%)' : idx[id].units ? ' (' + idx[id].units + ')' : '');
        nt = ' Filled dot = change significant against that GCM&rsquo;s own variability (climate cell containing the point).'; }
      else xl = idx[id].units || idx[id].label;
      s += chart(rows2, xl, thr) + '<div class="m">Dots = GCMs, grey bar = P10&ndash;P90, black tick = median; hover for model names.' + nt + '</div>';
    }
    A(cfg.tree).forEach(function(sr) { A(sr.comps).forEach(function(cc) {
      var rows = '';
      A(cc.factors).forEach(function(f) { A(f.inds).forEach(function(i) {
        var x = o.ind[i.id];
        if (!i.built || !x) return;
        var u = i.units ? ' ' + esc(i.units) : '', extra = '';
        if (i.nex && st.hz !== 'hist') {
          var d = N.ind[i.id], ch = q7(gcmChg(i.id, p, cl), 0.5), k = d.cls[p] && nk >= 0 ? A(d.cls[p])[nk] : 0;
          extra = '<div class="rg">change ' + (ok(ch) && ch > 0 ? '+' : '') + fmt(ch) + (d.rel ? '%' : u) +
            (k ? ' &middot; <span class="cl' + k + '">' + CLS[k] + '</span>' : '') + '</div>';
        }
        rows += '<tr><td>' + esc(i.label) + extra + '</td><td class="n">' + fmt(x.v) + u +
          (i.nex ? '<div class="rg">[' + fmt(x.p10) + '&ndash;' + fmt(x.p90) + ']</div>' : '') +
          '</td><td class="n">' + sfmt(x.sc) + '</td></tr>';
      }); });
      if (rows) s += '<div class="cra-h">' + esc(cc.name) + '</div><table><tr><th>Indicator</th><th>Value</th><th>Score</th></tr>' + rows + '</table>';
    }); });
    s += '</div>';
    qd.innerHTML = s;
    qd.style.display = '';
    qd.querySelector('.cra-qx').addEventListener('click', function() {
      st.q = null; qd.style.display = 'none';
      if (qmk) { map.removeLayer(qmk); qmk = null; }
    });
    var cs = qd.querySelector('.cra-chv');
    if (cs) cs.addEventListener('change', function() { st.chartv = this.value; renderQ(); });
  }
  map.on('click', function(ev) {
    if (!qmode) return;
    var cl = cell(ev.latlng);
    if (!cl) return;
    st.q = cl;
    if (qmk) map.removeLayer(qmk);
    qmk = L.circleMarker([cl.lat, cl.lon], {radius: 6, color: '#111', weight: 2, fillColor: '#ffeb3b', fillOpacity: 1}).addTo(map);
    renderQ();
  });

  // ---- events ----
  each('input[name=cra-ind]', function(e) { e.addEventListener('change', function() {
    st.id = this.value; st.kind = /^cmp:/.test(st.id) ? 'cmp' : 'ind'; draw();
  }); });
  each('input[name=cra-ty]', function(e) { e.addEventListener('change', function() { st.view = this.value; draw(); }); });
  hzSel.addEventListener('change', function() { st.hz = this.value; draw(); });
  sspSel.addEventListener('change', function() { st.ssp = this.value; draw(); });
  var scnSel = pd.querySelector('.cra-scn');
  if (scnSel) scnSel.addEventListener('change', function() { st.scn = this.value; draw(); });

  // ---- weights ----
  var wsync = function() {
    if (scnSel) scnSel.value = st.scn;
    if (!C || !N) return;
    var tot = {}, btt = {};
    each('.cra-wr', function(e) { if (!OFF[e.dataset.slot]) tot[e.dataset.bk] = (tot[e.dataset.bk] || 0) + (W[SL[e.dataset.slot]] || 0); });
    each('.cra-wb', function(e) { if (tot[e.dataset.key] > 0) btt[e.dataset.cp] = (btt[e.dataset.cp] || 0) + (W[e.dataset.key] || 0); });
    each('.cra-wb', function(e) {
      var k = e.dataset.key, w = W[k] || 0, t = btt[e.dataset.cp], r = e.querySelector('input'), live = tot[k] > 0;
      if (+r.value !== w) r.value = w;
      e.querySelector('.wv').textContent = w;
      e.querySelector('.ws').textContent = !live ? 'off' : t > 0 ? Math.round(100 * w / t) + '%' : '-';
      e.className = 'cra-wb' + (w === 0 || !live ? ' z' : '') + (w !== RW[k] ? ' c' : '');
    });
    each('.cra-wr', function(e) {
      var s = e.dataset.slot, id = SL[s], w = W[id] || 0, t = tot[e.dataset.bk], r = e.querySelector('input'), sel = e.querySelector('select');
      var off = OFF[s];
      if (sel && sel.value !== id) sel.value = id;
      r.disabled = !!off;
      if (+r.value !== w) r.value = w;
      e.querySelector('.wv').textContent = off ? '' : w;
      e.querySelector('.ws').textContent = off ? 'off' : t > 0 ? Math.round(100 * w / t) + '%' : '-';
      e.title = off ? 'Replaced by ' + (idx[off] ? idx[off].label : off) : '';
      e.className = 'cra-wr' + (e.classList.contains('in') ? ' in' : '') + (w === 0 || off ? ' z' : '') + (id !== s || w !== RW[s] ? ' c' : '');
    });
    var th = thrKnown();
    each('.cra-thr', function(e) { e.textContent = th != null ? sfmt(th) : '(computed when a composite layer is shown)'; });
  };
  var wtimer = null;
  var wchange = function() {
    wsync();
    clearTimeout(wtimer);
    wtimer = setTimeout(function() { draw(); }, 200);
  };
  each('.cra-wr input', function(e) {
    e.addEventListener('input', function() { W[SL[this.parentNode.dataset.slot]] = +this.value; wchange(); });
  });
  each('.cra-wb input', function(e) {
    e.addEventListener('input', function() { W[this.parentNode.dataset.key] = +this.value; wchange(); });
  });
  each('.cra-wr select', function(e) {
    e.addEventListener('change', function() { select(this.parentNode.dataset.slot, this.value); wsync(); draw(); });
  });
  var wr = pd.querySelector('.cra-wreset');
  if (wr) wr.addEventListener('click', function() { CIDS.forEach(function(id) { W[id] = RW[id]; }); selsync(); wsync(); draw(); });
  var wx = pd.querySelector('.cra-wexp');
  if (wx) wx.addEventListener('click', function() {
    var csv = 'id,weight\n' + CIDS.map(function(id) { return id + ',' + W[id]; }).join('\n') + '\n';
    var a = document.createElement('a');
    a.href = URL.createObjectURL(new Blob([csv], {type: 'text/csv'}));
    a.download = 'cra_weights.csv';
    document.body.appendChild(a); a.click(); a.remove();
  });
  statSel.addEventListener('change', function() { st.stat = this.value; draw(); });
  pd.querySelector('.cra-hatch').addEventListener('change', function() { st.hatch = this.checked; if (chgOn) chgL.redraw(); });
  pd.querySelector('.cra-op').addEventListener('input', function() { st.op = +this.value; setOp(); });
  each('input.cra-b', function(e) {
    on(e.value, e.checked);
    e.addEventListener('change', function() { on(this.value, this.checked); });
  });
  var base = function(b) {
    A(cfg.bases).forEach(function(x) { on(x, x === b); });
    G(b).eachLayer(function(l) { if (l.bringToBack) l.bringToBack(); });
    front();
  };
  each('input[name=cra-bm]', function(e) { e.addEventListener('change', function() { base(this.value); }); });
  var tg = pd.querySelector('.cra-tg'), bd = pd.querySelector('.cra-bd');
  tg.addEventListener('click', function() {
    var c = bd.style.display !== 'none';
    bd.style.display = c ? 'none' : '';
    tg.innerHTML = c ? '&#43;' : '&#8722;';
    tg.title = c ? 'Expand' : 'Collapse';
  });

  window.addEventListener('hashchange', function() {
    var o = hparse(), k = o.id;
    happly(o);
    selsync();
    if (idx[k] || cidx[k]) {
      st.id = k; st.kind = cidx[k] ? 'cmp' : 'ind';
      each('input[name=cra-ind]', function(e) {
        e.checked = e.value === k;
        if (e.checked && e.closest('details.cra-f')) e.closest('details.cra-f').open = true;
      });
    }
    draw();
  });

  // test hook: full-map composite arrays (Float64, base64) for period p and scenario scn
  var e64 = function(a) {
    var by = new Uint8Array(new Float64Array(a).buffer), s = '';
    for (var i = 0; i < by.length; i += 8192) s += String.fromCharCode.apply(null, by.subarray(i, i + 8192));
    return btoa(s);
  };
  var dump = function(p, scn, w) {
    if (w) CIDS.forEach(function(id) { W[id] = id in w ? w[id] : RW[id]; });
    var t0 = performance.now(), r = EN.run(p, scn, null), hq = EN.hstat(r), ms = performance.now() - t0;
    return {ms: ms, thr: EN.thr(), h_median: e64(hq[0]), h_p10: e64(hq[1]), h_p90: e64(hq[2]),
            v: e64(r.v), e: e64(r.e), median: e64(r.rq[0]), p10: e64(r.rq[1]), p90: e64(r.rq[2]),
            high_share: e64(r.hs)};
  };
  var wtime = function(m) {
    return new Promise(function(res) { var t0 = performance.now(); wlayer(m, function(o) { res({ms: performance.now() - t0, worker: !!WK, inner: o.ms}); }); });
  };
  window.CRA = {st: st, compute: compute, cell: cell, AE: AE, draw: draw, period: period, EN: EN, W: W,
                RW: RW, dump: dump, wtime: wtime};
  base(A(cfg.bases)[0]);
  draw();
}
]---"

m <- m |>
  hideGroup(c(lyr, names(bm)[-1], "CRA extent")) |>
  fitBounds(roi[["xmin"]], roi[["ymin"]], roi[["xmax"]], roi[["ymax"]]) |>
  addScaleBar(position = "bottomleft", options = scaleBarOptions(imperial = FALSE)) |>
  prependContent(tags$style(HTML(css))) |>
  onRender(js, data = cfg)

saveWidget(m, out_html, selfcontained = FALSE, title = cfg$title)
