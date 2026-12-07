# Satellite-detected coastal bloom conditions and marine food poisoning in Madagascar

Analysis code for:

> De Nicola G., Hülsdünker K. S., Childs M. L., *et al.* Satellite-detected coastal bloom conditions inform marine food poisoning events in Madagascar. (Submitted; preprint link to follow.)

The study links nine years (2016-2024) of monthly marine food poisoning (MFP) records from public primary care clinics across Madagascar with satellite-derived coastal chlorophyll-a and sea surface temperature (SST). It uses generalized additive models to estimate how these marine conditions relate to recorded MFP events, adjusting for climate, population, wealth and clinic type.

## Data availability

The routine clinic data were provided by the Madagascar Ministry of Public Health under data-sharing agreements and are **not included in this repository**. Access is subject to approval by the data custodians. All other inputs are public or derived from public sources. [`data/README.md`](data/README.md) lists every input file, what it contains, where it comes from and where it goes.

Nothing under `data/` or `output/` is tracked by git.

## Requirements

R (>= 4.4) with the following packages:

```r
install.packages(c(
  "tidyverse", "sf", "raster", "terra", "mgcv", "lubridate", "feather",
  "readxl", "cowplot", "scales", "viridis", "ggspatial", "ggrepel", "rstudioapi"
))
```

The results in the paper were produced with R 4.4.3, mgcv 1.9-1, sf 1.0-21, raster 3.6-31, terra 1.8-54, dplyr 1.1.4 and tidyr 1.3.1.

## How to run

1. Open `habs-mfp-madagascar.Rproj` in RStudio, so that the project root is the working directory.
2. Put the input files in `data/raw/` with the names listed in [`data/README.md`](data/README.md).
3. Run the scripts in order, either with *Source* in RStudio or with `Rscript scripts/<name>.R` from the project root:

| Script | What it does | Main outputs |
|---|---|---|
| `01_prepare_outcomes.R` | Builds the healthshed-month MFP outcome from clinic diagnoses and adds external reports with no matching clinic record | `data/derived/icam_cases_augmented.gpkg`, external event match table |
| `02_build_analysis_data.R` | Links marine, climate, population and wealth data to each healthshed-month, defines coastal healthsheds and fits the main GAM | `data/derived/analysis_bundle.rds`, `data/derived/main_model.rds` |
| `03_figures_and_tables.R` | Figures 2-4, Supplementary Figures S1, S3 and S4, descriptive and main-model tables | `output/figures/`, `output/supplementary/`, `output/tables/` |
| `04_figure_s2_external_events.R` | Supplementary Figure S2 (external reports and their match status) | `output/supplementary/` |
| `05_sensitivity_analyses.R` | Percentile contrasts and all sensitivity analyses (Supplementary Tables S2-S5, Supplementary Figure S5) | `output/tables/`, `output/supplementary/` |

`scripts/00_setup.R` defines all file paths and is sourced by every script.

`02_build_analysis_data.R` and `05_sensitivity_analyses.R` take the longest. `05` caches its model fits in `data/derived/sensitivity_fits/` and reuses them when the inputs have not changed. Delete that folder to refit from scratch.

## Outputs and the manuscript

| Manuscript item | File |
|---|---|
| Figure 1 | Conceptual illustration (not produced by this code) |
| Figure 2 | `output/figures/figure2_mfp_surveillance_record` |
| Figure 3 | `output/figures/figure3_environmental_context` |
| Figure 4 | `output/figures/figure4_model_results` |
| Supplementary Table S1 | `output/tables/main_model_parametric_terms.csv`, `main_model_smooth_terms.csv` |
| Supplementary Table S2 | `output/tables/table_s2_prior_month_exposures.csv` |
| Supplementary Table S3 | `output/tables/table_s3_clinic_type.csv` |
| Supplementary Tables S4, S5 | `output/tables/table_s4_s5_seasonal_routine_district.csv` |
| Supplementary Figure S1 | `output/supplementary/figure_s1_smooth_terms` |
| Supplementary Figure S2 | `output/supplementary/figure_s2_external_events` |
| Supplementary Figure S3 | `output/supplementary/figure_s3_coastal_buffer` |
| Supplementary Figure S4 | `output/supplementary/figure_s4_coastal_inland_event_rates` |
| Supplementary Figure S5 | `output/supplementary/figure_s5_chla_smooth` |
| 5th-95th percentile odds contrasts (Results) | `output/tables/percentile_contrasts.csv` |

## Repository structure

```
habs-mfp-madagascar/
├── habs-mfp-madagascar.Rproj
├── scripts/            analysis scripts, run in numerical order
├── data/
│   ├── README.md       description of all input files
│   ├── raw/            input data (not tracked)
│   └── derived/        intermediate data written by the scripts (not tracked)
└── output/             figures and tables (not tracked)
```

## License

MIT, see [`LICENSE`](LICENSE).

## Contact

Giacomo De Nicola, Department of Nutrition, Harvard T.H. Chan School of Public Health (gdenicola@hsph.harvard.edu).
