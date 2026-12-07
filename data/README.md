# Input data

The scripts expect the files below in `data/raw/`. None of them is tracked by git.

| File | Contents | Source | Access |
|---|---|---|---|
| `clinic_monthly_diagnoses.feather` | Monthly diagnosis counts per public primary care clinic (CSB1/CSB2), 2016-2024. MFP (ICAM) diagnoses are in columns `V410`-`V423`. | Madagascar Ministry of Public Health | Restricted |
| `healthsheds2022.shp` (+ `.shx`, `.dbf`, `.prj`) | Healthshed (clinic catchment) polygons with clinic ID (`fs_uid`), clinic type, district and region | Built with the Madagascar Ministry of Public Health | Restricted |
| `external_event_reports.xlsx` | Structured review of MFP events reported in research studies, reports, the HAEDAT database and news articles: date, location, people affected, deaths | This study | Available on request |
| `chlorophyll_monthly.nc` | Monthly chlorophyll-a around Madagascar, 2016-2024 | Copernicus Marine Service, Global Ocean Colour multi-sensor Level 4 product | Public |
| `era5_monthly.grib` | Monthly 2 m air temperature, sea surface temperature and total precipitation, 2016-2024 | ERA5 monthly averaged reanalysis, Copernicus Climate Data Store | Public |
| `healthshed_population.csv` | Annual population by healthshed (`worldpop100m_biascorr_change`) | 2018 census, updated yearly with WorldPop change rates | Derived from public data |
| `healthshed_wealth_index.csv` | International Wealth Index by healthshed | 2021 update of the Lee and Braithwaite (2022) poverty-mapping method | Derived from public data |
| `madagascar_coastline.shp` (+ `.shx`, `.dbf`, `.prj`, `.cpg`) | Madagascar coastline, extracted from OpenStreetMap coastline data | osmdata.openstreetmap.de, © OpenStreetMap contributors (ODbL) | Public |

The monthly rasters (chlorophyll-a and ERA5) must contain exactly one layer per month from January 2016 to December 2024, in order. `02_build_analysis_data.R` stops if the number of layers does not match.

## Derived data

`data/derived/` is written by the scripts and can be deleted at any time to rebuild everything:

- `icam_cases_augmented.gpkg`, `external_event_match_table.csv`, `unmatched_external_events*.csv` from `01_prepare_outcomes.R`
- `analysis_bundle.rds` and `main_model.rds` from `02_build_analysis_data.R`
- `sensitivity_fits/` and `district_month_panel.csv` from `05_sensitivity_analyses.R`

These files contain clinic-level data and must not be shared publicly.
