# ============================================================================
# 214_prepare_nbs_dem_flow.R
#
# NbS support layer: 100 m flow direction from the Copernicus DEM GLO-30
# (downloaded by 114), aligned with the MapWAPS 100 m aggregation grid, for
# the map's water point check (alien cover upslope of a spring or borehole).
#   1. prepare_dem_flow(): mean elevation at 100 m, WhiteboxTools breaching,
#      D8 pointer and flow accumulation (data/processed/nbs/dem/).
#   2. QA: largest contributing area vs the catchment area; share of NFEPA
#      river vertices within 200 m of a derived stream (accumulation >= 1
#      km2); elevation range in the catchment.
# ============================================================================

library(terra)

source("R/functions/pipeline_helpers.R")
source("R/functions/dem_functions.R")

out <- prepare_dem_flow(
  dem_tifs = list.files("data/raw/copernicus_dem", "_DEM\\.tif$", full.names = TRUE),
  ref_tif  = "data/raw/mapwaps/MAPWAPS_uMzimvubu_19082025.tif",
  out_dir  = "data/processed/nbs/dem"
)

dem <- rast(out[["dem"]])
acc <- rast(out[["acc"]])
ca  <- project(vect(CRA_BOUNDARIES[["catchment"]]), crs(dem))
km2 <- prod(res(acc)) / 1e6
cat("Catchment area (polygon):", round(expanse(ca, unit = "km")), "km2 | largest contributing area:",
    round(global(acc, "max", na.rm = TRUE)[[1]] * km2), "km2\n")
print(global(mask(dem, ca), c("min", "max", "mean"), na.rm = TRUE))

st <- acc * km2 >= 1
rv <- project(vect("data/raw/rivers/nfepa_rivers_cra.gpkg"), crs(dem))
rv <- crop(rv, ca)
pt <- as.points(rv)
ds <- distance(classify(st, cbind(0, NA)))
d  <- extract(ds, pt)[, 2]
cat("NFEPA river vertices within 200 m of a derived stream:", round(100 * mean(d <= 200, na.rm = TRUE), 1),
    "% (n =", sum(!is.na(d)), ")\n")
