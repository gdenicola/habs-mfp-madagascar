################################################################################
# 04_figure_s2_external_events.R
#
# Supplementary Figure S2: externally reported MFP events and whether they
# match a clinic record.
#
# Run after 01_prepare_outcomes.R. Reads:
#   data/derived/external_event_match_table.csv
#   data/raw/healthsheds2022.shp
# Writes:
#   output/supplementary/figure_s2_external_events.png/pdf
#   output/tables/figure_s2_external_event_key.csv  (numeric labels on the map)
################################################################################

if (!file.exists("habs-mfp-madagascar.Rproj") &&
    requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
  setwd(file.path(dirname(rstudioapi::getActiveDocumentContext()$path), ".."))
}
source("scripts/00_setup.R")
check_inputs("event_match_table", "healthsheds")

suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
})

################################################################################
# 1. DATA
################################################################################

event_match_table <- read.csv(paths$event_match_table, stringsAsFactors = FALSE)

# Same-healthshed matches in the event month are strong; same-district matches
# (event month or an adjacent month) are weak.
event_match_table$simple_status <- dplyr::case_when(
  event_match_table$match_status == "Strong match: same healthshed, same month" ~ "Strong match",
  startsWith(event_match_table$match_status, "Weak match:") ~ "Weak match",
  event_match_table$match_status == "No clinic match found" ~ "No match",
  TRUE ~ NA_character_
)
if (anyNA(event_match_table$simple_status)) {
  stop("Unexpected match categories in ", paths$event_match_table)
}
print(table(event_match_table$simple_status))

healthsheds_public <- sf::st_read(paths$healthsheds, quiet = TRUE) %>%
  filter(fs_type %in% c("CSB1", "CSB2"), !sf::st_is_empty(geometry)) %>%
  sf::st_make_valid()

################################################################################
# 2. MAP
################################################################################

# Coincident event locations are offset slightly so that all points are visible.
offset_degrees <- 0.08

jp_points_plot_df <- event_match_table %>%
  mutate(
    jp_size_for_plot = if_else(is.na(no_impacted) | no_impacted <= 0, 1, no_impacted),
    simple_status = factor(simple_status,
                           levels = c("No match", "Weak match", "Strong match"))
  ) %>%
  group_by(lat, lon) %>%
  arrange(simple_status, event_id, .by_group = TRUE) %>%
  mutate(
    n_same_location = n(),
    location_index = row_number(),
    angle = if_else(n_same_location > 1,
                    2 * pi * (location_index - 1) / n_same_location, 0),
    plot_lon = if_else(n_same_location > 1, lon + offset_degrees * cos(angle), lon),
    plot_lat = if_else(n_same_location > 1, lat + offset_degrees * sin(angle), lat)
  ) %>%
  ungroup()

jp_points_plot <- jp_points_plot_df %>%
  st_as_sf(coords = c("plot_lon", "plot_lat"), crs = 4326, remove = FALSE)

status_layer <- function(status, stroke, alpha) {
  geom_sf(
    data = jp_points_plot %>% filter(simple_status == status),
    aes(fill = simple_status, size = jp_size_for_plot),
    shape = 21, color = "black", stroke = stroke, alpha = alpha
  )
}

news_event_map <- ggplot() +
  geom_sf(data = healthsheds_public, fill = "grey95", color = "grey80",
          linewidth = 0.1) +
  status_layer("No match", 0.8, 0.85) +
  status_layer("Weak match", 1.0, 0.95) +
  status_layer("Strong match", 1.0, 0.95) +
  geom_label_repel(
    data = jp_points_plot_df,
    aes(x = plot_lon, y = plot_lat, label = event_id),
    size = 4, fontface = "bold", fill = "white", color = "black",
    label.size = 0.2, min.segment.length = 0, box.padding = 0.45,
    point.padding = 0.9, max.overlaps = Inf, seed = 123
  ) +
  scale_fill_manual(
    name = "Match status",
    values = c("No match" = "#D55E00", "Weak match" = "#0072B2",
               "Strong match" = "#009E73"),
    breaks = c("No match", "Weak match", "Strong match")
  ) +
  scale_size_continuous(name = "News-reported\npeople impacted", range = c(3, 10)) +
  coord_sf(xlim = c(43, 51), ylim = c(-26, -11), expand = FALSE) +
  theme_minimal(base_size = 15) +
  theme(
    legend.position = "right",
    plot.title = element_text(size = 18, face = "bold"),
    plot.subtitle = element_text(size = 13),
    plot.title.position = "plot",
    plot.margin = margin(12, 16, 12, 12),
    plot.background = element_rect(fill = "white", color = NA),
    legend.title = element_text(size = 14, face = "bold"),
    legend.text = element_text(size = 12),
    axis.text = element_text(size = 11),
    panel.grid.major = element_line(color = "grey88")
  ) +
  labs(
    title = "Externally reported MFP events\nand clinic-data matches",
    subtitle = "Madagascar, 2016-2024",
    x = "Longitude", y = "Latitude"
  )

################################################################################
# 3. SAVE
################################################################################

stem <- file.path(paths$supplementary, "figure_s2_external_events")
ggsave(paste0(stem, ".png"), news_event_map, width = 10, height = 11,
       dpi = 300, bg = "white")
ggsave(paste0(stem, ".pdf"), news_event_map, width = 10, height = 11,
       device = "pdf", bg = "white")

event_key <- event_match_table[c("event_id", "start_date", "end_date", "lat", "lon",
                                 "no_impacted", "no_death", "match_status")]
write.csv(event_key, file.path(paths$tables, "figure_s2_external_event_key.csv"),
          row.names = FALSE)

cat("Saved", paste0(stem, ".png/.pdf"), "\n")
