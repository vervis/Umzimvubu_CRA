# Umzimvubu_CRA

Climate Risk Assessment (CRA) for the Umzimvubu River Catchment, South Africa. The study area is the catchment, the area mapped by the MapWAPS invasive alien plant map; until December 2026 it also included the rest of Alfred Nzo District.

**Interactive map:** <https://vervis.github.io/Umzimvubu_CRA/>

**Indicator catalogue:** <https://vervis.github.io/Umzimvubu_CRA/indicators.html> (definitions, data sources, licences, processing and status of every layer; also available as a [CSV table](https://vervis.github.io/Umzimvubu_CRA/indicators.csv))

The tool maps the risk that agricultural livelihoods will be lost to water insecurity as climate change shifts rainfall patterns and increases meteorological drought (sub-risk SR1). It is meant to help decide where nature-based solutions should be implemented, particularly invasive alien plant management. It was developed for the Umzimvubu Hub of the ALBATROSS project.

The tool builds on the climate risk assessment of the GCF-funded project [*Nature-based solutions for transforming smallholder farming systems*](https://www.greenclimate.fund/document/nature-based-solutions-transforming-smallholder-farming-systems-are-vulnerable-impacts), which covered eastern South Africa at coarse resolution. This tool improves on that assessment in two ways:

- It produces risk layers at 1 km resolution.
- It adapts the indicators to the local context, using input from Umzimvubu Hub stakeholders and finer, more recent local datasets where they are available.

> **Status:** draft research output. The layers are indicative and are not intended for site-level decisions.

## Approach

The tool follows the IPCC AR6 risk concept: **risk = hazard × vulnerability × exposure**. Each component is built from spatial indicators. Each indicator is scaled from 0 to 1, where 1 means higher risk. Scaling spans all time periods, so projected change stays visible. Indicators are grouped into blocks: a block is the weighted mean of its indicators, a component the weighted mean of its blocks (equal weights by default, `R/30_indicators/block_weights.csv`), and risk per climate model is the geometric mean of the three components. `outputs/tables/indicator_influence.csv` reports how much each indicator actually drives its component.

| Component | Block | Indicators (active) | Main sources |
|---|---|---|---|
| Hazard | Drought hazard | Inter-annual rainfall variability; consecutive dry days; aridity index (P/PET, Hargreaves); mean annual rainfall is an alternative to the aridity index | NASA NEX-GDDP-CMIP6 v2: median of a 25-model ensemble, 1981–2014 baseline, SSP1-2.6, SSP2-4.5, SSP3-7.0 and SSP5-8.5 for 2021–2040, 2041–2070 and 2071–2100 |
| Vulnerability | Land and water sensitivity | Stocking pressure (livestock relative to grazing capacity); old fields; invasive alien trees in the cell and in the area draining to it; root-zone plant-available water holding capacity | SANLC 2022 (DFFE); DAFF 2016 grazing capacity; FAO GLW4; MapWAPS (Stellenbosch University); AfSIS-GYGA RZ-PAWHC (ISRIC) |
| Vulnerability | Household sensitivity and adaptive capacity | Reliance on rainfall-dependent water sources; lower-income households (both only where people live) | Census 2011 and 2022 (Stats SA via DataFirst) |
| Exposure | People | Agricultural households (DWS rural households × Census 2011 share of households that farm) | DWS WSKS settlements; Census 2011 |
| Exposure | Agricultural assets | Smallholder cropland; livestock density | SANLC 2022; FAO GLW4 |

Strategic Water Source Areas (SWSA) and SWSA × alien-tree or old-field pressure are shown as **NbS targeting** layers next to the risk map; they are not part of the composite.

The [indicator catalogue](https://vervis.github.io/Umzimvubu_CRA/indicators.html) has one entry per indicator: its definition, risk direction, data source, licence, citation, processing scripts, outputs, coverage and layer statistics, plus a link to the layer on the map. The map's legend links back to the catalogue entry of the layer on screen. The catalogue is generated from `CRA_data_sources_Claude.xlsx` (internal working columns removed), the indicator register and `outputs/tables/indicator_summary.csv` by `export_catalogue()` each time the pipeline runs, so it always matches the published map. The processing settings are in `R/30_indicators/indicator_register.csv`.

### Invasives scenarios and indicator weights

To show where managing invasive alien plants changes risk, the alien-tree indicator (209, MapWAPS) has four scenarios, applied to the 10 m classes before aggregation so that cover stays the alien share of the mapped area:

| Scenario | Change at 10 m |
|---|---|
| `base` | MapWAPS as mapped (Sentinel-2, May 2023) |
| `rip_inv` | every bare, grassland, indigenous bush, burnt or wetland pixel within 100 m of an NFEPA river becomes alien (agriculture, urban and water unchanged) |
| `rip_clr` | alien pixels within 100 m of a river are cleared, except pine and gum on SANLC 2022 planted forest |
| `all_clr` | all alien pixels are cleared, except pine and gum on SANLC 2022 planted forest |

Scenario layers are scored with the base normalisation bounds, and risk is computed per scenario (`ALIEN_SCN` in `_targets.R`; files with a `_<scn>` suffix, base keeps the original names). "High risk" is fixed at the 80th percentile of historical median risk in the base scenario. `outputs/tables/scenario_summary.csv` gives mean vulnerability, mean risk and the share of cells and households at high risk per scenario, SSP and period for the study area. The scenarios act through two vulnerability indicators: alien cover in the cell and alien cover in the area that drains to it (the 100 m counts accumulated along the D8 flow grid of 214), so clearing upstream also lowers vulnerability downstream. This is a cover-based proxy, not a water balance.

On the map, an **Invasives scenario** selector switches the scenario, **Difference from base scenario** shows the change in risk or vulnerability, and the **Weights** panel sets the weight of each block within its component and of each indicator within its block (0–5; defaults from `block_weights.csv` and the register). The composite layers and the location query are recomputed in the browser with the same steps as stages 40–50 (checked against the R output by `R/70_visualisation/702_check_visualisation_map_engine.R`). The URL keeps the layer, scenario and any changed weights, e.g. `index.html#cmp:risk&scn=all_clr&w=aridity_index:0,b.vulnerability.household:2`.

Indicators that have alternatives (for example grazing capacity instead of stocking pressure, riparian alien trees instead of all alien trees, or all rural households instead of agricultural households) show a drop-down in the Weights panel; the composite layers then use the selected indicator. Alternatives are listed in the register column `alt_of` and built in stage 30; the R composites (stages 40–50) use the primary indicators. In the indicator catalogue, risk direction is shown as **+** (higher values mean higher risk) or **−** (higher values mean lower risk).

### Water point check

The drop button on the map opens the **water point check**: click a spring, borehole or river intake you know (or import a CSV with name, lat, lon) and the map reports the alien tree cover around it (250 m, 500 m, 1 km) and in the area that drains to it, split into invasive, plantation and riparian aliens, the alien share under each invasives scenario, and the risk and vulnerability of its 1 km cell per scenario. The upslope area is traced in the browser on a 100 m D8 flow grid from the Copernicus GLO-30 DEM (`114`, `214`), optionally within a flow-path distance and snapped to the largest flow within 200 m. Points stay in the browser (nothing is stored or sent) and can be exported as CSV. The check reports alien cover, not the water lost.

## Repository structure

```
_targets.R                  pipeline definition ({targets})
R/
  00_setup/                 project folders
  10_download/              raw data downloads (101-114)
  20_prepare/               source-specific preparation (201-214)
  30_indicators/            indicator_register.csv (one row per indicator), block_weights.csv
  40_components/            component scores (functions/composite_functions.R)
  50_risk/                  risk scores (functions/composite_functions.R)
  60_validation/            601: sensitivity of risk to weights, alternatives and thresholds
  70_visualisation/         701: interactive Leaflet map; 702, 703: checks of the map against R
  80_export/                exports
  functions/                shared functions loaded by tar_source()
docs/                       GitHub Pages site: map (index.html) and
                            indicator catalogue (indicators.html, .csv)
```

**Pipeline stages:**

- **10 download:** fetches the raw data.
- **20 prepare:** reads, crops, reprojects and derives one physical variable per source, on the source's own grid.
- **30 indicators:** a generic function resamples every layer to the 1 km template grid (SA Albers Equal Area), masks it to the catchment, and normalises it to 0–1.
- **70 visualisation:** builds the interactive map.
- **80 export:** copies the map to `docs/` and builds the indicator catalogue there; commit and push `docs/` to update the website.

## Reproducing the analysis

The pipeline uses [{targets}](https://docs.ropensci.org/targets/). Package versions are recorded with [{renv}](https://rstudio.github.io/renv/) in `renv.lock` (R 4.4.0, 129 packages from CRAN and one from GitHub). To install them in a project library:

```r
install.packages("renv")
renv::activate()   # sets up the project library (renv/library, not in git)
renv::restore()    # installs the versions in renv.lock
targets::tar_visnetwork()
targets::tar_make()
```

Some stages need tools outside R: WhiteboxTools for the flow grid (214; `whitebox::install_whitebox()`) and Google Chrome or Chromium for the map checks (702, 703).

The data (about 2 GB of rasters, NetCDF and shapefiles) are **not** in this repository. Only small provenance files are tracked: manifests, lookups and `.url` files. Run the scripts in `R/10_download/` to fetch the open datasets. Some inputs are not openly downloadable:

- Census tables via DataFirst, which need a login.
- DWS settlement data, which are available on request from DWS.

## Data use and citation

Each data source keeps its own licence. See the map's "About & data sources" section, and cite the original sources when you use derived layers. Basemaps are © CARTO / OpenStreetMap contributors and © Esri and its data providers.

## Licence

Code: MIT (see `LICENSE`). Third-party data remain under their original licences.
