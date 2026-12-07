################################################################################
# 00_setup.R
#
# File locations shared by all scripts. Sourced at the top of each script;
# not meant to be run on its own. Scripts run from the project root, which is
# the working directory when habs-mfp-madagascar.Rproj is open in RStudio.
################################################################################

if (!file.exists("habs-mfp-madagascar.Rproj")) {
  stop("Run the scripts from the project root (open habs-mfp-madagascar.Rproj in RStudio).")
}

paths <- list(
  # Raw inputs (data/raw/, see data/README.md)
  clinic_diagnoses  = "data/raw/clinic_monthly_diagnoses.feather",
  healthsheds       = "data/raw/healthsheds2022.shp",
  external_reports  = "data/raw/external_event_reports.xlsx",
  chlorophyll       = "data/raw/chlorophyll_monthly.nc",
  era5              = "data/raw/era5_monthly.grib",
  population        = "data/raw/healthshed_population.csv",
  wealth            = "data/raw/healthshed_wealth_index.csv",
  coastline         = "data/raw/madagascar_coastline.shp",

  # Derived data (data/derived/, written by the scripts)
  icam_augmented     = "data/derived/icam_cases_augmented.gpkg",
  event_match_table  = "data/derived/external_event_match_table.csv",
  unmatched_events   = "data/derived/unmatched_external_events.csv",
  unmatched_by_month = "data/derived/unmatched_external_events_by_healthshed_month.csv",
  analysis_bundle    = "data/derived/analysis_bundle.rds",
  main_model         = "data/derived/main_model.rds",
  sensitivity_fits   = "data/derived/sensitivity_fits",

  # Outputs
  figures       = "output/figures",
  supplementary = "output/supplementary",
  tables        = "output/tables"
)

for (dir in c("data/derived", paths$sensitivity_fits,
              paths$figures, paths$supplementary, paths$tables)) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
}
rm(dir)

# Stop early with a clear message if a raw input is missing.
check_inputs <- function(...) {
  files <- unlist(paths[c(...)])
  missing <- files[!file.exists(files)]
  if (length(missing)) {
    stop("Missing input file(s):\n  ", paste(missing, collapse = "\n  "),
         "\nSee data/README.md.", call. = FALSE)
  }
  invisible(TRUE)
}
