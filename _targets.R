# ============================================================================
# _targets.R: Umzimvubu Climate Risk Assessment pipeline
#
# Stages follow the R/ folder numbering:
#   00 inputs > 10 download > 20 prepare > 30 indicators > 40 components >
#   50 risk > 60 validation > 70 visualisation > 80 export
#
# GCM uncertainty: NEX indicators are scored per GCM in stage 30 (shared
# bounds), and stages 40-50 combine them per GCM into hazard and risk, then
# summarise across GCMs (median, P10, P90, share of GCMs with high risk).
#
# Every layer uses one extent: the CRA rectangle (cra_extent() / cra_roi() in
# R/functions/pipeline_helpers.R), the bounding box of the study area (the
# Umzimvubu catchment, where MapWAPS exists) snapped to the 1 km template;
# template cells less than half inside the catchment are NA.
#
# Everyday use (from the project root):
#   targets::tar_visnetwork()   # see the pipeline and what is out of date
#   targets::tar_make()         # run only the steps that are out of date
#   targets::tar_read(roi)      # load a target's value
#
# Downloads are not re-run unless RUN_DOWNLOADS is TRUE: with FALSE the raw
# files are tracked, so run the 10_download scripts by hand first.
# ============================================================================

library(targets)
library(tarchetypes)

tar_option_set(
  packages = c("sf", "terra", "dplyr", "purrr", "stringr", "readr", "haven", "readxl"),
  format   = "rds"
)

tar_source("R/functions")

RUN_DOWNLOADS <- FALSE

download_target <- function(name, script, outputs) {
  command <- if (RUN_DOWNLOADS) {
    bquote(run_script(.(script), .(outputs)))
  } else {
    as.call(c(quote(c), as.list(outputs)))
  }
  tar_target_raw(name, command, format = "file")
}

script_target <- function(name, path) {
  tar_target_raw(name, as.call(list(quote(c), path)), format = "file")
}

# NEX-GDDP periods built in stage 30; each must exist as "{period}" in the
# file names written by 201. Keep NEX_SSPS equal to use_ssps in 201.
NEX_SSPS <- c("ssp126", "ssp245", "ssp370", "ssp585")
NEX_PERIODS <- c(
  "hist_1981_2014",
  as.vector(outer(c("near_2021_2040_", "mid_2041_2070_", "late_2071_2100_"),
                  NEX_SSPS, paste0))
)

# Stage 40-50 settings: risk = geometric mean of hazard, vulnerability and
# exposure; "high" = at or above the RISK_Q_HIGH quantile of historical
# median risk; a block needs >= COMP_MIN_W of its indicator weight, and a
# component is the weighted mean of the available blocks (block_weights.csv).
RISK_METHOD <- "geomean"
RISK_Q_HIGH <- 0.8
COMP_MIN_W  <- 0.5

# Invasives scenarios (209): base = MapWAPS as mapped; rip_inv = riparian
# zone invaded; rip_clr = riparian aliens cleared; all_clr = all aliens
# cleared (plantations kept). Register rows with "{scn}" in src vary by
# scenario and are scored with the base bounds; base keeps the unsuffixed
# file names.
ALIEN_SCN <- c("base", "rip_inv", "rip_clr", "all_clr")

INDICATOR_REGISTER <- "R/30_indicators/indicator_register.csv"
indicator_register <- read_indicator_register(INDICATOR_REGISTER, alternatives = TRUE)

indicator_targets <- tar_map(
  values = indicator_register,
  names  = "id",
  tar_target(
    indicator,
    make_indicator(
      id = id, component = component, src = src,
      temporal = temporal, periods = NEX_PERIODS,
      template = template_grid, resample = resample,
      direction = direction, normalise = normalise, trim = trim,
      lower = lower, upper = upper, na_fill = na_fill,
      transform = transform, models = nex_models, scns = ALIEN_SCN,
      upstream = upstream
    ),
    format = "file"
  )
)

SANLC <- "data/processed/landcover/sanlc2022/sanlc2022_umzimvubu_alfred_nzo_extent.tif"
VUL   <- "data/processed/vulnerability"
EXP   <- "data/processed/exposure"


list(

  # ==========================================================================
  # 00 Inputs
  # ==========================================================================
  tar_target(catchment_shp, CRA_BOUNDARIES[["catchment"]], format = "file"),
  tar_target(district_shp, CRA_BOUNDARIES[["district"]], format = "file"),
  tar_target(roi, cra_roi(catchment_shp)),
  tar_target(
    template_grid,
    make_template_grid(catchment_shp,
                       out = "data/processed/template/cra_template_1km.tif"),
    format = "file"
  ),

  # ==========================================================================
  # 10 Download
  # ==========================================================================
  download_target("raw_nex_gddp",
                  "R/10_download/101_download_hazards_all_ssps_common_ensemble.R",
                  "data/raw/nex_gddp_cmip6"),
  download_target("sanlc_cra",
                  "R/10_download/102_download_vulnerability_agriculture_layers.R",
                  SANLC),
  download_target("raw_grazing",
                  "R/10_download/103_download_vulnerability_grazing_capacity.R",
                  "data/raw/grazing_capacity/grazing_capacity_2016_sa.gpkg"),
  download_target("rwi",
                  "R/10_download/104_download_vulnerability_meta_rwi.R",
                  file.path(VUL, "meta_rwi/meta_relative_wealth_index_roi.tif")),
  download_target("raw_swsa",
                  "R/10_download/105_download_exposure_swsa.R",
                  "data/raw/swsa/Strategic_Water_Source_Areas_CRA.gpkg"),
  download_target("raw_glw4",
                  "R/10_download/109_download_vulnerability_livestock_glw4.R",
                  file.path("data/raw/livestock/glw4_2020",
                            sprintf("GLW4-2020.D-DA.%s.tif", c("CTL", "SHP", "GTS")))),
  download_target("raw_mapwaps",
                  "R/10_download/110_download_vulnerability_mapwaps.R",
                  c("data/raw/mapwaps/MAPWAPS_uMzimvubu_19082025.tif",
                    "data/raw/mapwaps/mapwaps_class_lookup.csv")),
  download_target("raw_rivers",
                  "R/10_download/111_download_vulnerability_rivers.R",
                  "data/raw/rivers/nfepa_rivers_cra.gpkg"),
  download_target("raw_gyga",
                  "R/10_download/113_download_vulnerability_soil_pawhc.R",
                  c("data/raw/gyga/gyga_af_agg_erzd_tawcpf23mm__m_1km.tif",
                    "data/raw/gyga/gyga_af_erzd__m_1km.tif")),
  download_target("raw_dem",
                  "R/10_download/114_download_nbs_dem_copernicus.R",
                  list.files("data/raw/copernicus_dem", "_DEM[.]tif$", full.names = TRUE)),
  download_target("raw_gpp",
                  "R/10_download/112_download_vulnerability_gpp.R",
                  sprintf("data/raw/gpp/gpw_grassland_gpp_%d_cra.tif", 2022:2024)),

  # Census and boundary files downloaded by hand
  tar_target(raw_census2011_sal_zip, "data/raw/census2011/mapdata-sa.zip", format = "file"),
  tar_target(raw_census2011_water_source, "data/raw/census2011/source-of-water.dta",
             format = "file"),
  tar_target(raw_census2011_piped_water, "data/raw/census2011/piped-water.dta",
             format = "file"),
  tar_target(raw_census2011_income, "data/raw/census2011/annual-household-income.dta",
             format = "file"),
  tar_target(raw_census2011_activity_union,
             "data/raw/census2011/Census2011_Ward2016_ActivityUnion_HH.csv", format = "file"),
  tar_target(raw_census2011_agric_sample,
             "data/raw/census2011/sa-census-2011-agricultural-households-v1-20151104-stata.zip",
             format = "file"),
  tar_target(raw_census2022_water_source,
             "data/raw/census2022/police-district-v1/Police-District/casd-2022-policedist-stata/c2022-watersource-policedist-v1.dta",
             format = "file"),
  tar_target(raw_census2022_piped_water,
             "data/raw/census2022/police-district-v1/Police-District/casd-2022-policedist-stata/c2022-pipedwater-policedist-v1.dta",
             format = "file"),
  tar_target(raw_police_districts, "data/raw/boundaries/police_districts/PoliceDistrict.zip",
             format = "file"),
  tar_target(raw_wards_2016, "data/raw/boundaries/mdb_wards_2016/mdb_wards_2016_cra.gpkg",
             format = "file"),
  tar_target(raw_dws_settlements, "data/raw/dws/Umzimvubu_Settlements.gdb", format = "file"),

  # ==========================================================================
  # 20 Prepare
  # ==========================================================================

  # 201 NEX-GDDP hazards, tracked through the ensemble manifest
  script_target("script_201", "R/20_prepare/201_prepare_hazards_nex_gddp.R"),
  tar_target(
    hazards_nex,
    run_script(script_201, "data/processed/hazard/manifests/nex_ensemble_models_used.csv",
               raw_nex_gddp),
    format = "file"
  ),
  tar_target(nex_models, sort(unique(utils::read.csv(hazards_nex)$model))),

  # 202 Smallholder presence (SANLC class 41, 20 m)
  script_target("script_202", "R/20_prepare/202_prepare_vulnerability_smallholder_presence.R"),
  tar_target(
    smallholder_presence,
    run_script(script_202,
               file.path(VUL, "smallholder_presence/smallholder_presence_SANLC2022_20m.tif"),
               sanlc_cra),
    format = "file"
  ),

  # 202 alternative: class 41 cropland per household (5 km neighbourhood)
  tar_target(
    rainfed_crop_reliance,
    prepare_cropland_per_household(
      mapdata_zip    = raw_census2011_sal_zip,
      households_dta = raw_census2011_water_source,
      sanlc_file     = sanlc_cra,
      roi            = roi,
      template       = template_grid,
      out_tif        = file.path(VUL, "subsistence_cropland_per_household_1km.tif"),
      out_gpkg_wards = file.path(VUL, "subsistence_cropland_per_household_wards2011.gpkg"),
      out_tif_wards  = file.path(VUL, "subsistence_cropland_per_household_wards2011_1km.tif"),
      crop_classes   = 41,
      radius_m       = 5000,
      min_hh_nbhd    = 50
    ),
    format = "file"
  ),

  # 203 Reliance on agriculture (Census 2011 H14 by 2016 ward)
  tar_target(
    agriculture_reliance,
    prepare_agriculture_reliance(
      union_file     = raw_census2011_activity_union,
      wards_gpkg     = raw_wards_2016,
      sanlc_file     = sanlc_cra,
      template       = template_grid,
      out_gpkg       = file.path(VUL, "agriculture_reliance_census2011_wards2016.gpkg"),
      out_tif        = file.path(VUL, "agriculture_reliance_census2011_1km.tif"),
      out_tif_shares = file.path(VUL, "agriculture_activity_shares_census2011_1km.tif"),
      denominator    = "census2011_sal",
      mapdata_zip    = raw_census2011_sal_zip,
      households_dta = raw_census2011_water_source,
      lm_check_zip   = raw_census2011_agric_sample
    ),
    format = "file"
  ),

  # 204 Grazing capacity
  script_target("script_204", "R/20_prepare/204_prepare_vulnerability_grazing_capacity.R"),
  tar_target(
    grazing_capacity,
    run_script(script_204, file.path(VUL, "grazing_capacity_2016_cra.tif"), raw_grazing),
    format = "file"
  ),

  # 205 Water sources: Census 2022 police districts (rainfall-dependent =
  # primary, unimproved = sensitivity), Census 2011 SALs (unimproved)
  tar_target(
    unimproved_water_2022,
    prepare_unimproved_water_2022(
      source_dta    = raw_census2022_water_source,
      piped_dta     = raw_census2022_piped_water,
      police_zip    = raw_police_districts,
      sanlc_file    = sanlc_cra,
      template      = template_grid,
      out_gpkg      = file.path(VUL, "unimproved_water_police2022.gpkg"),
      out_tif       = file.path(VUL, "unimproved_water_share_census2022_1km.tif"),
      out_tif_rain  = file.path(VUL, "rainfall_dependent_water_share_census2022_1km.tif"),
      out_tif_piped = file.path(VUL, "below_basic_piped_water_census2022_1km.tif")
    ),
    format = "file"
  ),
  tar_target(
    unimproved_water_2011,
    prepare_unimproved_water(
      mapdata_zip   = raw_census2011_sal_zip,
      source_dta    = raw_census2011_water_source,
      piped_dta     = raw_census2011_piped_water,
      sanlc_file    = sanlc_cra,
      roi           = roi,
      template      = template_grid,
      out_gpkg      = file.path(VUL, "unimproved_water_sal2011.gpkg"),
      out_tif       = file.path(VUL, "unimproved_water_share_census2011_1km.tif"),
      out_tif_piped = file.path(VUL, "below_basic_piped_water_census2011_1km.tif"),
      min_hh        = 30
    ),
    format = "file"
  ),

  # 206 Livestock density (GLW4 2020) and stocking pressure
  tar_target(
    livestock_density,
    prepare_livestock_density(
      glw_files    = raw_glw4,
      roi          = roi,
      template     = template_grid,
      grazing      = grazing_capacity,
      out_tlu      = file.path(VUL, "livestock/glw4_2020_tlu_per_km2.tif"),
      out_species  = file.path(VUL, "livestock/glw4_2020_heads_per_km2_species.tif"),
      out_stocking = file.path(VUL, "livestock/stocking_pressure_glw4_2020_daff2016_1km.tif")
    ),
    format = "file"
  ),

  # 207 Old fields: land in lower ecological condition
  tar_target(
    old_fields,
    prepare_old_fields(
      sanlc_file  = sanlc_cra,
      template    = template_grid,
      out_share   = file.path(VUL, "old_fields/old_fields_share_SANLC2022_1km.tif"),
      out_classes = file.path(VUL, "old_fields/old_fields_classes_SANLC2022_20m.tif")
    ),
    format = "file"
  ),

  # 208 Biomass availability (grassland GPP 2022-2024)
  tar_target(
    biomass_gpp,
    prepare_biomass_gpp(raw_gpp, file.path(VUL, "biomass_gpp/grassland_gpp_mean_2022_2024_30m.tif")),
    format = "file"
  ),

  # 209 Alien tree cover (MapWAPS 2025 10 m raster -> 1 km shares) and the
  # invasives scenarios (alien_tree_cover_MapWAPS2023_1km_<scn>.tif)
  tar_target(
    alien_trees,
    prepare_alien_trees(
      mapwaps_tif  = raw_mapwaps[grepl("\\.tif$", raw_mapwaps)],
      lookup       = raw_mapwaps[grepl("lookup", raw_mapwaps)],
      template     = template_grid,
      sanlc_file   = sanlc_cra,
      rivers       = raw_rivers,
      out_cover    = file.path(VUL, "alien_trees/alien_tree_cover_MapWAPS2023_1km.tif"),
      out_invasive = file.path(VUL, "alien_trees/alien_invasive_only_MapWAPS2023_1km.tif"),
      out_riparian = file.path(VUL, "alien_trees/alien_riparian_MapWAPS2023_1km.tif"),
      out_taxa     = file.path(VUL, "alien_trees/alien_taxa_share_MapWAPS2023_1km.tif"),
      out_coverage = file.path(VUL, "alien_trees/mapwaps_coverage_1km.tif"),
      scns         = ALIEN_SCN,
      out_counts   = file.path(VUL, "alien_trees/alien_counts_100m.tif")
    ),
    format = "file"
  ),

  # 209 Upstream alien trees: alien share of the area draining to each cell
  # (100 m counts accumulated along the 214 flow grid), base and scenarios
  tar_target(
    alien_upstream,
    prepare_alien_upstream(
      counts_tif  = alien_trees[grepl("alien_counts_100m[.]tif$", alien_trees)],
      pointer_tif = dem_flow[grepl("d8_pointer", dem_flow)],
      template    = template_grid,
      out         = file.path(VUL, "alien_trees/alien_upstream_share_1km.tif"),
      out_area    = file.path(VUL, "alien_trees/upstream_area_km2_1km.tif"),
      scns        = ALIEN_SCN
    ),
    format = "file"
  ),

  # 210 Lower-income areas (Census 2011 income by SAL)
  tar_target(
    low_income_2011,
    prepare_low_income_2011(
      mapdata_zip = raw_census2011_sal_zip,
      income_dta  = raw_census2011_income,
      sanlc_file  = sanlc_cra,
      template    = template_grid,
      out_share   = file.path(VUL, "lower_income/low_income_share_census2011_1km.tif"),
      out_gpkg    = file.path(VUL, "lower_income/low_income_sal2011.gpkg")
    ),
    format = "file"
  ),

  # 213 Root-zone plant-available water holding capacity (AfSIS-GYGA, 1 km)
  tar_target(
    rz_pawhc,
    prepare_rz_pawhc(
      pawhc_tif = raw_gyga[grepl("tawcpf23mm", raw_gyga)],
      depth_tif = raw_gyga[grepl("_erzd__m", raw_gyga)],
      study_shp = catchment_shp,
      out       = file.path(VUL, "soil/rz_pawhc_gyga_cra.tif"),
      out_depth = file.path(VUL, "soil/rz_depth_gyga_cra.tif")
    ),
    format = "file"
  ),

  # 214 NbS support: 100 m D8 flow direction (Copernicus DEM, WhiteboxTools)
  # aligned with the MapWAPS 100 m grid, for the map's water point check
  tar_target(
    dem_flow,
    prepare_dem_flow(
      dem_tifs = raw_dem,
      ref_tif  = raw_mapwaps[grepl("[.]tif$", raw_mapwaps)],
      out_dir  = "data/processed/nbs/dem"
    ),
    format = "file"
  ),

  # 211 Settlements: DWS rural households per km2
  tar_target(
    settlement_households,
    prepare_settlement_households(
      dws_gdb     = raw_dws_settlements,
      sanlc_file  = sanlc_cra,
      template    = template_grid,
      out_tif     = file.path(EXP, "settlements/dws_rural_households_per_km2_1km.tif"),
      out_tif_all = file.path(EXP, "settlements/dws_all_households_per_km2_1km.tif"),
      out_gpkg    = file.path(EXP, "settlements/dws_settlements_cra.gpkg"),
      categories  = "Rural"
    ),
    format = "file"
  ),

  # 211 People exposed: agricultural households per km2 (DWS rural households
  # x Census 2011 ward agriculture share, 203)
  tar_target(
    agricultural_households,
    prepare_agricultural_households(
      households_tif = settlement_households[1],
      share_tif      = agriculture_reliance[grepl("agriculture_reliance_census2011_1km[.]tif$", agriculture_reliance)],
      template       = template_grid,
      out_tif        = file.path(EXP, "settlements/agricultural_households_per_km2_1km.tif")
    ),
    format = "file"
  ),

  # 212 Strategic Water Source Areas, and SWSA degradation for NbS targeting
  tar_target(
    swsa,
    prepare_swsa(
      gpkg         = raw_swsa,
      template     = template_grid,
      out_combined = file.path(EXP, "swsa/swsa_combined_1km.tif"),
      out_surface  = file.path(EXP, "swsa/swsa_surface_1km.tif"),
      out_ground   = file.path(EXP, "swsa/swsa_ground_1km.tif"),
      w_sw         = 0.5
    ),
    format = "file"
  ),
  tar_target(
    swsa_degradation,
    prepare_swsa_degradation(
      surface     = swsa[grepl("swsa_surface", swsa)],
      ground      = swsa[grepl("swsa_ground", swsa)],
      alien       = alien_trees[grepl("alien_tree_cover_MapWAPS2023_1km\\.tif$", alien_trees)],
      gw_pressure = old_fields[grepl("old_fields_share", old_fields)],
      template    = template_grid,
      out_surface = "data/processed/nbs/swsa_degradation/swsa_surface_alien_pressure_1km.tif",
      out_ground  = "data/processed/nbs/swsa_degradation/swsa_ground_oldfields_pressure_1km.tif"
    ),
    format = "file"
  ),

  # ==========================================================================
  # 30 Indicators: one target per active register row (indicator_<id>),
  # written to data/processed/indicators/<component>/<id>_value|score.tif
  # ==========================================================================
  indicator_targets,
  tar_combine(indicator_files, indicator_targets, command = c(!!!.x), format = "file"),
  tar_target(
    indicator_summary,
    summarise_indicators(indicator_files, template_grid,
                         out = "outputs/tables/indicator_summary.csv"),
    format = "file"
  ),

  # ==========================================================================
  # 40 Components and 50 Risk: per GCM and invasives scenario, then ensemble
  # statistics and the scenario summary table
  # ==========================================================================
  tar_target(indicator_register_csv, INDICATOR_REGISTER, format = "file"),
  tar_target(block_weights_csv, "R/30_indicators/block_weights.csv", format = "file"),
  tar_target(
    components,
    make_components(indicator_register_csv, indicator_files, NEX_PERIODS, nex_models,
                    scns = ALIEN_SCN, min_w = COMP_MIN_W, blocks = block_weights_csv),
    format = "file"
  ),
  tar_target(
    risk,
    make_risk(components, NEX_PERIODS, nex_models, method = RISK_METHOD,
              q_high = RISK_Q_HIGH),
    format = "file"
  ),
  tar_target(
    scenario_summary,
    summarise_scenarios(
      components, risk,
      alien_file = alien_trees[grepl("alien_tree_cover_MapWAPS2023_1km\\.tif$", alien_trees)],
      households = settlement_households[1],
      out = "outputs/tables/scenario_summary.csv"
    ),
    format = "file"
  ),

  tar_target(
    indicator_influence,
    indicator_influence(indicator_register_csv, components, out = "outputs/tables/indicator_influence.csv",
                        min_w = COMP_MIN_W, blocks = block_weights_csv),
    format = "file"
  ),

  # ==========================================================================
  # 60 Validation: sensitivity of risk to weights, alternatives and thresholds
  # ==========================================================================
  script_target("script_601", "R/60_validation/601_sensitivity_weights.R"),
  tar_target(
    sensitivity_weights,
    run_script(script_601, c("outputs/tables/sensitivity_weights.csv",
                             "outputs/maps/sensitivity_top20_frequency.tif",
                             "outputs/maps/sensitivity_top20_frequency.png"),
               indicator_files, indicator_register_csv, block_weights_csv, components, risk),
    format = "file"
  ),

  # ==========================================================================
  # 70 Visualisation
  # ==========================================================================
  script_target("script_701", "R/70_visualisation/701_visualisation_leaflet_map.R"),
  tar_target(framework_xlsx, "../CRA_data_sources_Claude.xlsx", format = "file"),
  tar_target(
    indicator_map,
    run_script(script_701, "outputs/maps/umzimvubu_cra_indicators_leaflet.html",
               indicator_files, indicator_register_csv, block_weights_csv, framework_xlsx,
               catchment_shp, district_shp, hazards_nex, components, risk, sensitivity_weights,
               alien_trees, dem_flow),
    format = "file"
  ),

  # ==========================================================================
  # 80 Export: map and indicator catalogue published to docs/ for GitHub Pages
  # ==========================================================================
  tar_target(pages_map, export_pages(indicator_map[1]), format = "file"),
  tar_target(
    pages_catalogue,
    export_catalogue(framework_xlsx, indicator_register_csv, indicator_summary),
    format = "file"
  )
)
