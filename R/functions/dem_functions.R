# ============================================================================
# R/functions/dem_functions.R
#
# NbS support layer: flow direction for the map's water point check (alien
# cover upslope of a spring or borehole). Functions used by
# 114_download_nbs_dem_copernicus.R, 214_prepare_nbs_dem_flow.R and
# _targets.R (targets raw_dem and dem_flow).
#
# Source: Copernicus DEM GLO-30 (30 m surface model, so tree canopy raises
# plantations and dense alien stands by a few metres).
#
# Functions
#   flow_grid()        100 m grid aligned with the MapWAPS 10 m raster
#                      (factor 10, UTM 35S), extended by a buffer, so flow
#                      cells match the 100 m alien-cover counts exactly
#   prepare_dem_flow() DEM tiles -> mean elevation on the 100 m grid ->
#                      WhiteboxTools least-cost breaching (remaining pits
#                      filled) -> D8 pointer and D8 flow accumulation.
#                      Pointer codes (WhiteboxTools): 1 NE, 2 E, 4 SE, 8 S,
#                      16 SW, 32 W, 64 NW, 128 N; 0 = no outflow.
# ============================================================================


# same geometry as terra::aggregate(ref, fact): origin at xmin/ymax, partial
# cells at the right and bottom edges
flow_grid <- function(ref_tif, fact = 10, buffer = 2000) {
  r <- terra::rast(ref_tif)
  e <- as.vector(terra::ext(r))
  d <- terra::res(r) * fact
  nc <- ceiling(terra::ncol(r) / fact)
  nr <- ceiling(terra::nrow(r) / fact)
  g <- terra::rast(xmin = e[[1]], xmax = e[[1]] + nc * d[1], ymin = e[[4]] - nr * d[2], ymax = e[[4]],
                   ncols = nc, nrows = nr, crs = terra::crs(r))
  terra::extend(g, ceiling(buffer / d[1]))
}


prepare_dem_flow <- function(dem_tifs, ref_tif, out_dir, fact = 10, buffer = 2000,
                             breach_dist = 100) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_dir <- normalizePath(out_dir, winslash = "/")
  f <- file.path(out_dir, c(dem = "dem_copernicus_100m.tif", brc = "dem_breached_100m.tif",
                            d8 = "d8_pointer_100m.tif", acc = "d8_accumulation_100m.tif"))
  names(f) <- c("dem", "brc", "d8", "acc")

  g   <- flow_grid(ref_tif, fact, buffer)
  dem <- terra::project(terra::vrt(dem_tifs), g, method = "average")
  names(dem) <- "elevation_m"
  terra::writeRaster(dem, f[["dem"]], overwrite = TRUE, datatype = "FLT4S",
                     gdal = c("COMPRESS=DEFLATE", "TILED=YES"))

  whitebox::wbt_breach_depressions_least_cost(f[["dem"]], f[["brc"]], dist = breach_dist,
                                              fill = TRUE, verbose_mode = FALSE)
  whitebox::wbt_d8_pointer(f[["brc"]], f[["d8"]], verbose_mode = FALSE)
  whitebox::wbt_d8_flow_accumulation(f[["d8"]], f[["acc"]], out_type = "cells",
                                     pntr = TRUE, verbose_mode = FALSE)

  d8 <- terra::rast(f[["d8"]])
  d8 <- terra::ifel(is.na(dem), NA, d8)
  names(d8) <- "d8_pointer"
  tmp <- tempfile(fileext = ".tif")
  terra::writeRaster(d8, tmp, datatype = "INT1U", NAflag = 255,
                     gdal = c("COMPRESS=DEFLATE", "TILED=YES"))
  file.copy(tmp, f[["d8"]], overwrite = TRUE)
  unlink(f[["brc"]])
  f[c("dem", "d8", "acc")]
}
