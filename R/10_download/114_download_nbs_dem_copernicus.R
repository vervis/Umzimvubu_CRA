# ============================================================================
# 114_download_nbs_dem_copernicus.R
#
# Copernicus DEM GLO-30 (30 m surface model) for the study area, used for flow
# direction in the map's water point check (alien cover upslope of a spring or
# borehole). Source: ESA / Airbus, Copernicus DEM GLO-30 Public, cloud-
# optimised GeoTIFF tiles of 1 x 1 degree on AWS Open Data
# (s3://copernicus-dem-30m, no login). Licence: free of charge for any use,
# including commercial, with the attribution "© DLR e.V. 2010-2014 and ©
# Airbus Defence and Space GmbH 2014-2018 provided under COPERNICUS by the
# European Union and ESA; all rights reserved".
#
# Structure
#   1. Tiles intersecting cra_roi() (the catchment, WGS84 bbox) plus a 0.05
#      degree buffer; tile names give the south-west corner.
#   2. Download each tile (skipped when present; tiles that do not exist,
#      e.g. open sea, are recorded as missing).
#   3. Write a manifest (tile, bytes, sha256, url, date, licence) and a .url
#      file. Mosaic, crop and flow direction are in stage 20.
# ============================================================================

library(httr2)

source("R/functions/pipeline_helpers.R")

base <- "https://copernicus-dem-30m.s3.amazonaws.com/"
dir  <- "data/raw/copernicus_dem"
dir.create(dir, recursive = TRUE, showWarnings = FALSE)

bb  <- cra_roi()
buf <- 0.05
lat <- seq(floor(bb[["ymin"]] - buf), floor(bb[["ymax"]] + buf))
lon <- seq(floor(bb[["xmin"]] - buf), floor(bb[["xmax"]] + buf))
g   <- expand.grid(lat = lat, lon = lon)
nm  <- sprintf("Copernicus_DSM_COG_10_%s%02d_00_%s%03d_00_DEM",
               ifelse(g$lat < 0, "S", "N"), abs(g$lat), ifelse(g$lon < 0, "W", "E"), abs(g$lon))
url <- paste0(base, nm, "/", nm, ".tif")
dst <- file.path(dir, paste0(nm, ".tif"))

ok <- vapply(seq_along(url), function(i) {
  if (file.exists(dst[i])) return(TRUE)
  r <- tryCatch(request(url[i]) |> req_retry(max_tries = 3) |> req_perform(path = dst[i]),
                error = function(e) NULL)
  if (is.null(r) && file.exists(dst[i])) unlink(dst[i])
  !is.null(r)
}, logical(1))

utils::write.csv(data.frame(
  tile = nm, lat_sw = g$lat, lon_sw = g$lon, present = ok,
  bytes = ifelse(ok, file.size(dst), NA),
  sha256 = ifelse(ok, vapply(dst, function(f) if (file.exists(f)) digest::digest(file = f, algo = "sha256") else NA_character_, ""), NA),
  url = url, downloaded = format(Sys.Date()),
  licence = "Copernicus DEM GLO-30 Public licence: free use incl. commercial, with attribution",
  attribution = paste("© DLR e.V. 2010-2014 and © Airbus Defence and Space GmbH 2014-2018 provided",
                      "under COPERNICUS by the European Union and ESA; all rights reserved")
), file.path(dir, "copernicus_dem_manifest.csv"), row.names = FALSE)
writeLines(c("[InternetShortcut]", "URL=https://registry.opendata.aws/copernicus-dem/"),
           file.path(dir, "copernicus_dem.url"))
