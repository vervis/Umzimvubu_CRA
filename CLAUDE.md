# Umzimvubu_CRA: repo guide for Claude Code

Climate Risk Assessment pipeline for the Umzimvubu River Catchment (South Africa; until 7 Dec 2026 the extent also covered Alfred Nzo District), built with {targets}. It produces 1 km indicator layers, hazard / vulnerability / exposure component indices, a risk index with GCM uncertainty, an interactive Leaflet map and an indicator catalogue. Published at https://vervis.github.io/Umzimvubu_CRA/ (GitHub Pages from `docs/`). This repo is **public**: keep internal notes, credentials, data and anything not cleared for release out of it.

Workspace-level guidance (user preferences, workbook workflow, notes) is in `../CLAUDE.md`; status and decision log are in `../notes/`.

## Commands (run from this folder)
```
Rscript -e "targets::tar_outdated()"            # what is out of date
Rscript -e "targets::tar_make()"                # run what is out of date
Rscript -e "targets::tar_make(names = indicator_map)"
Rscript -e "targets::tar_read(roi)"
Rscript -e "targets::tar_visnetwork()"          # interactive; ask the user to run it
```
- Downloads are not re-run by the pipeline: `RUN_DOWNLOADS <- FALSE` in `_targets.R` makes the raw files tracked file targets. Run the `R/10_download/` scripts by hand.
- `renv.lock` (8 Dec 2026) records the package versions of the user's working library; renv is **not activated** here (no `.Rprofile` or `renv/`), so the pipeline runs on the user library, and the repo does not keep a project library in Dropbox. After installing or updating packages, refresh the lockfile with `Rscript -e "renv::snapshot(project = '.', library = .libPaths(), type = 'implicit', prompt = FALSE, force = TRUE)"`. Do not run `renv::init()` or `renv::activate()` without asking.
- `tar_make()` of everything is slow. The 29 Oct 2026 run took about 14 min for 201 (hazards), about 13 min for alien trees, about 3.5 min for components and about 1.5 min for risk. Build single targets while developing.

## Pipeline stages (folders under `R/`)
| Stage | Folder | What it does |
|---|---|---|
| 00 | `00_setup/` | `000_create_directories.R` creates the folder tree |
| 10 | `10_download/` | 101–114 raw data downloads, run by hand (101b–d check/repair NEX downloads) |
| 20 | `20_prepare/` | 201–214, **source-specific**: read, crop, reproject, derive one physical variable in real units on the source's own grid |
| 30 | `30_indicators/` + `functions/indicator_functions.R` | **generic**: resample to the template grid, normalise to 0–1 (1 = worse), per-GCM scores for NEX indicators |
| 40 | `functions/composite_functions.R` `make_components()` | component index = weighted mean of block indices, block = weighted mean of indicator scores (`block_weights.csv`); `indicator_influence()` writes `outputs/tables/indicator_influence.csv` |
| 50 | same file, `make_risk()` | risk per GCM, then ensemble median / P10 / P90 / share of GCMs "high" |
| 60 | `60_validation/` | `601_sensitivity_weights.R` (target `sensitivity_weights`, about 2 min): risk under block shares 0.3–0.7, each alternative, rescaled blocks and thresholds, computed in memory from the stage-30 scores (checked against the pipeline); writes `outputs/tables/sensitivity_weights.csv` and `outputs/maps/sensitivity_top20_frequency.tif/.png`, shown on the map as "Hotspot stability (weights)" |
| 70 | `70_visualisation/701_visualisation_leaflet_map.R` | single-file Leaflet map (data embedded as JSON/base64); composite indices are computed in the browser (Web Worker engine reproducing stages 40–50, with weights, alternatives and invasives scenarios); `702_check_visualisation_map_engine.R` checks the engine against R in headless Chrome (chromote); the water point check (100 m D8 flow from 214 and MapWAPS 100 m counts from 209, embedded zlib-compressed and decoded with DecompressionStream) is checked by `703_check_visualisation_water_points.R` |
| 80 | `functions/export_functions.R` | `export_pages()` and `export_catalogue()` write `docs/` |

Shared code is in `R/functions/*_functions.R` (loaded by `tar_source("R/functions")`). Stage scripts are thin and call those functions; newer indicators are function targets in `_targets.R`, older ones are scripts run through `run_script(script, outputs, ...)`, which sources the script in a fresh environment and checks the declared outputs exist (extra `...` arguments exist only to track dependencies).

## Core design
- **One extent, catchment only** (since 7 Dec 2026, branch `scenarios-weights`): the study area is the Umzimvubu catchment, where MapWAPS exists (`CRA_STUDY_AREA`). `cra_extent()` is its bounding box in SA Albers (`CRA_CRS`), snapped out to 1 km; `cra_roi()` gives the enclosing WGS84 bbox for downloads and crops. Both accept other boundary files (old download scripts pass catchment + Alfred Nzo, which only widens their crop). The template (`data/processed/template/cra_template_1km.tif`) is 1 where at least half of the cell is in the catchment and NA elsewhere, so stage 30 masks every indicator to the catchment. Before 7 Dec the extent was catchment ∪ Alfred Nzo (217 × 194 cells, all 1). The NEX native files still cover the old rectangle; 201 does not depend on the template.
- **The register is the single source of truth** for indicator processing: `R/30_indicators/indicator_register.csv`, one row per indicator. Columns: `id, active, component, subrisk, label, units, src` (`{period}` placeholder for NEX rows), `temporal` (static | nex), `resample, direction` (1 = higher is worse, −1 = higher is better), `normalise, transform` (log1p | sqrt), `trim` (quantile trim), `lower, upper` (fixed bounds), `na_fill, upstream` (the stage-20 target), `source, notes`, `alt_of`, `block` (group within the component; weights in `R/30_indicators/block_weights.csv`), and an optional `weight` (default 1, within the block). Component `nbs` rows (SWSA overlays for NbS targeting) are built and mapped but not in the composites. `read_indicator_register()` keeps active rows only; `tar_map()` makes one target `indicator_<id>` per row. Adding or changing an indicator is mostly a register edit.
- **Normalisation is pooled across periods** (and across GCMs and SSPs for NEX rows) so change over time stays visible. The same bounds are applied to the ensemble median and to every GCM. Bounds are written to `<id>_bounds.csv`. Adding SSPs or periods shifts all scores.
- **Stage-30 outputs**: `data/processed/indicators/<component>/<id>_value.tif` and `<id>_score.tif` (one layer per period), `<id>_bounds.csv`, and `<component>/gcm/<id>_score_<period>.tif` (INT2U, score × 10000 = `GCM_SCALE`; read with `read_gcm_scores()`). `outputs/tables/indicator_summary.csv` summarises every layer.
- **Climate hazard**: NASA NEX-GDDP-CMIP6 v2, 25 GCMs, hist 1981–2014, near 2021–2040, mid 2041–2070 and late 2071–2100 for SSP1-2.6, 2-4.5, 3-7.0 and 5-8.5 (13 periods; `NEX_PERIODS`, `NEX_SSPS` in `_targets.R`; keep them equal to `use_ssps` in 201). Hazards: annual_rainfall, rainfall_cv, cdd, aridity_index (P/PET, Hargreaves PET). Native grid 0.25°, bilinear to 1 km. NEX-GDDP was chosen over CHELSA climatologies (1 km long-term means) because the hazards need daily, monthly and annual time series. SSPs are never pooled.
- **Uncertainty**: IPCC AR6 advanced scheme on per-model paired changes (robust = ≥66% of GCMs significant and ≥80% agree on sign; 2 = no robust signal; 3 = conflicting), computed in 201 and shown as hatching in the map.
- **Risk**: `RISK_METHOD = "geomean"` = (H·V·E)^(1/3); "high" = at or above the `RISK_Q_HIGH` (0.8) quantile of historical median risk. Components have two levels (since 8 Dec 2026): a block is NA when less than `COMP_MIN_W` (0.5) of its indicator weight is available, and a component is the weighted mean of the available blocks (NA only if none). The household block of V is NA outside settlements (no zero fill), so V there is the land block. Exposure includes livestock (GLW4, every cell), so risk is no longer 0 where nobody lives.
- **Settlement-based layers** (203, 205, 210, 211): census or DWS households are spread over SANLC 2022 settlement classes 47–60 at 100 m inside each polygon, then summed to 1 km.

## Indicator codes (framework codes = script numbers)
| Code | Component (block) | Active register id | Alternatives (selectable) / off |
|---|---|---|---|
| 201 | hazard (drought) | rainfall_cv, cdd, aridity_index | annual_rainfall (alt of aridity_index) |
| 202 | exposure (assets) | smallholder_presence | off: rainfed_crop_reliance (dependence, not presence) |
| 203 | (share used in agricultural_households) | | off: agriculture_reliance (never with agricultural_households) |
| 204 | vulnerability (land) | | grazing_capacity (alt of stocking_pressure) |
| 205 | vulnerability (household) | rainfall_dependent_water_2022 | unimproved_water_2011; off: unimproved_water_2022 (rho 0.97) |
| 206 | exposure (assets) / vulnerability (land) | livestock_density (E), stocking_pressure (V) | |
| 207 | vulnerability (land) | old_fields | |
| 208 | vulnerability (land) | | biomass_gpp (alt of stocking_pressure) |
| 209 | vulnerability (land) | alien_tree_cover, alien_upstream (share of the area draining to the cell: 100 m counts accumulated on the 214 flow grid, main stream per 1 km cell) | alien_riparian; off: alien_invasive_only (rho 0.99) |
| 210 | vulnerability (household) | low_income_share_2011 | off: financial_capacity (Meta RWI: CC BY-NC, ~50% coverage) |
| 211 | exposure (people) | agricultural_households (DWS households x 203 share) | settlement_households (all rural households) |
| 212 | nbs (overlay, not in the composite) | swsa, swsa_surface, swsa_ground, swsa_alien_pressure, swsa_oldfields_pressure | |
| 213 | vulnerability (land) | rz_pawhc (AfSIS-GYGA root-zone PAWHC, 113 download) | |
| 214 | nbs (map tool, not an indicator) | dem_flow: Copernicus GLO-30 DEM (114 download) -> 100 m D8 pointer aligned with the MapWAPS 100 m counts (`flow_grid()` = aggregate geometry + 2 km), for the water point check | |

Do not combine two layers of the same concept (the register notes mark these "do not use both"). Register column `alt_of` names the active indicator an alternative replaces. Alternatives are built in stage 30 and selectable in the map's Weights panel; stages 40–50 use the active rows unless `make_components(w = ...)` switches alternatives on (`w` also takes block keys `b.<component>.<block>`). Invasives scenarios (`ALIEN_SCN`, `{scn}` in `src`) apply to alien_tree_cover, alien_upstream, alien_invasive_only and alien_riparian. The 8 Dec 2026 restructure (blocks, cropland and livestock in E, agricultural households, SWSA as overlay) is explained in `../notes/indicator-redundancy.md`.

## Adding or changing an indicator
1. Download script in `10_download/` if needed (small provenance files go in `manifests/`, `*_manifest.csv`, `*_lookup.csv`, `*.url`).
2. A prepare function in `R/functions/<topic>_functions.R` and a stage script `R/20_prepare/2NN_prepare_<component>_<topic>.R`, with a target in `_targets.R` (`format = "file"`).
3. A register row (set `upstream` to that target), then update the workbook row and the Pipeline to-do sheet.
4. `tar_make()` the indicator target, check `indicator_summary.csv` coverage and the value range, then rebuild the map and catalogue.
5. Update the matching note in `../notes/`.

## Conventions and gotchas
- Script naming: `NNN_<verb>_<component>_<topic>.R`. Retired scripts go to a `deprecated/` subfolder, not deleted.
- Data layout: `data/raw/<source>/`, `data/processed/{template,hazard,vulnerability,exposure,nbs,indicators,components,risk}/`, `outputs/{tables,maps,checks}/`. `.gitignore` excludes data, outputs, `_targets/`, `.Rhistory` and all common geodata extensions.
- `framework_xlsx` is `../CRA_data_sources_Claude.xlsx`, outside the repo. The map layer tree and the catalogue are built from it, so the repo alone does not rebuild stages 70–80.
- Publishing: `pages_map` and `pages_catalogue` write `docs/index.html`, `docs/indicators.html` and `docs/indicators.csv`; publishing means committing and pushing `docs/`. Before a public release, check licences (DWS settlements are by request, Census tables come via DataFirst login, Meta RWI is CC BY-NC and currently off, MapWAPS is CC BY 4.0 and its authors expect a co-authorship offer).
- Map basemaps are Esri only: CARTO needs an API key and OSM tiles refuse `file://` pages (no Referer).
- MapWAPS: use the Aug 2025 `.tif` only. The 2026 shapefile (2 GB, 15 multipolygons) could not be rasterised in practice and is not used. Figshare no longer hosts the 2025 raster, so the local copy is the only one: never delete or move it.
- Census 2011 SAL polygons cover only about 65% of the study area (the gaps hold most of the cropland), so use wards for area totals and allocate SAL households to wards by settlement pixels.
- The WSKS/DWS settlement population and growth fields are unreliable; do not use them.
- Do not hard-code absolute paths. Known leftovers are listed in `../notes/STATUS.md`.
- Git: remote `origin` = https://github.com/vervis/Umzimvubu_CRA.git, branch `main`. Commit only when asked, with small commits that do not include data or outputs.
