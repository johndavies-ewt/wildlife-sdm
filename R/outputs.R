# Outputs: the tables the planner and app query, plus maps -------------------
#
# Table shapes follow the occurrence module of the shared data architecture
# (schema `dist`): occurrence_month, occurrence_status, sdm_metrics.
# H3 indexes are written as hex strings; convert on load with
# ('x' || lpad(h3, 16, '0'))::bit(64)::bigint, or h3-pg's h3_string_to_index.

#' Confidence tier per cell x species: 1 expected, 2 possible, 3 low data.
add_tiers <- function(pred, metrics, grid, cards_per_pentad, cfg) {
  g <- data.table::as.data.table(sf::st_drop_geometry(grid))[, .(h3, Pentad)]
  g <- merge(g, cards_per_pentad, by = "Pentad", all.x = TRUE)
  g[is.na(n_cards_pentad), n_cards_pentad := 0L]
  d <- merge(pred, g[, .(h3, n_cards_pentad)], by = "h3")
  d <- merge(d, metrics[, .(spp, auc)], by = "spp")
  good_model <- d$auc >= cfg$tier_auc
  good_data  <- d$n_cards_pentad >= cfg$tier_min_cards
  d[, tier := data.table::fifelse(good_model & good_data, 1L,
                data.table::fifelse(good_model | good_data, 2L, 3L))]
  d[, c("auc", "n_cards_pentad") := NULL]
  d[]
}

#' Seasonal status and best months from the 12 monthly values of each cell.
occurrence_status <- function(pred) {
  pred[, {
    pk <- max(p_detect); lo <- min(p_detect)
    best <- sort(month[p_detect >= 0.8 * pk])
    summer <- all(best %in% c(10:12, 1:3)); winter <- all(best %in% 4:9)
    status <- if (pk < 0.01) "absent"
      else if (lo >= 0.5 * pk) "resident"
      else if (summer) "summer visitor"
      else if (winter) "winter visitor"
      else "seasonal"
    list(status = status, best_months = list(best), peak_p = pk)
  }, by = .(spp, h3)]
}

write_outputs <- function(pred_tiered, status, metrics, species, cfg) {
  dir.create(cfg$out_dir, showWarnings = FALSE, recursive = TRUE)
  keep <- pred_tiered[p_detect >= cfg$min_p_store]
  arrow::write_parquet(keep, file.path(cfg$out_dir, "occurrence_month.parquet"))
  st <- data.table::copy(status)
  st[, best_months := vapply(best_months, function(x) paste(x, collapse = ","), "")]
  arrow::write_parquet(st, file.path(cfg$out_dir, "occurrence_status.parquet"))
  m <- merge(species, metrics, by = "spp")
  data.table::fwrite(m, file.path(cfg$out_dir, "sdm_metrics.csv"))
  c(file.path(cfg$out_dir, c("occurrence_month.parquet", "occurrence_status.parquet",
                             "sdm_metrics.csv")))
}

#' 12-panel monthly map for one species.
plot_species_months <- function(pred, grid, spp_row, cfg) {
  d <- merge(grid[, c("h3", "geometry")], pred[spp == spp_row$spp], by = "h3")
  d$month <- factor(month.abb[d$month], levels = month.abb)
  p <- ggplot2::ggplot(d) +
    ggplot2::geom_sf(ggplot2::aes(fill = p_detect), colour = NA) +
    ggplot2::scale_fill_viridis_c("P(recorded,\n2-h visit)", limits = c(0, 1)) +
    ggplot2::facet_wrap(~month, ncol = 4) +
    ggplot2::labs(title = sprintf("%s (%s)", spp_row$common_name, spp_row$scientific_name),
                  subtitle = "Modelled probability of recording the species in a 2-hour atlas visit, by month") +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(axis.text = ggplot2::element_blank(), panel.grid = ggplot2::element_blank())
  dir.create(file.path(cfg$out_dir, "maps"), showWarnings = FALSE, recursive = TRUE)
  f <- file.path(cfg$out_dir, "maps", sprintf("spp_%s.png", spp_row$spp))
  ggplot2::ggsave(f, p, width = 9, height = 8, dpi = 120, bg = "white")
  f
}
