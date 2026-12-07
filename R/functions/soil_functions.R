# ============================================================================
# R/functions/soil_functions.R
#
# Vulnerability 213 "Root-zone plant-available water holding capacity":
# functions used by 113_download_vulnerability_soil_pawhc.R,
# 213_prepare_vulnerability_soil_pawhc.R and _targets.R (targets raw_gyga
# and rz_pawhc).
#
# Source: AfSIS-GYGA RZ-PAWHC SSA v1.0 (Leenaars et al. 2015, ISRIC Report
# 2015/02; Leenaars et al. 2018, Geoderma 324: 18-36), 1 km, Lambert
# azimuthal equal area (lat_0 5, lon_0 20), INT1U:
#   gyga_af_agg_erzd_tawcpf23mm__m_1km.tif  plant-available water (pF 2.3 to
#     4.2) over the effective root zone depth, mm
#   gyga_af_erzd__m_1km.tif                 effective root zone depth, cm
#
# Functions
#   prepare_rz_pawhc()  crops both layers to the study area (plus a buffer for
#                       bilinear resampling) on their own grid, 255 -> NA;
#                       stage 30 resamples to the template
# ============================================================================


prepare_rz_pawhc <- function(pawhc_tif, depth_tif, study_shp, out, out_depth,
                             buffer = 5000, nodata = 255) {
  r  <- terra::rast(pawhc_tif)[[1]]
  st <- terra::project(terra::vect(study_shp), terra::crs(r))
  e  <- terra::ext(st) + buffer
  wr <- function(f, o, nm) {
    x <- terra::crop(terra::rast(f)[[1]], e, snap = "out")
    x <- terra::classify(x, cbind(nodata, NA))
    names(x) <- nm
    dir.create(dirname(o), recursive = TRUE, showWarnings = FALSE)
    terra::writeRaster(x, o, overwrite = TRUE, datatype = "INT2S",
                       gdal = c("COMPRESS=DEFLATE", "TILED=YES"))
    o
  }
  c(pawhc = wr(pawhc_tif, out, "rz_pawhc_mm"), depth = wr(depth_tif, out_depth, "rz_depth_cm"))
}
