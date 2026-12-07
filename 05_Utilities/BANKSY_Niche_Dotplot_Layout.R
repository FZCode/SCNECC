# Unified display names for BANKSY niches, colored markers on the left, and reference-style layout.
# The numeric label stays in the original niche column to avoid confusion with legacy cluster numbering.
banksy_niche_names <- c(
  "0" = "CN_NECC1", "1" = "CN_NECC2", "2" = "CN_NECC_CAF",
  "3" = "CN_NECC_Mac", "4" = "CN_NECC_Immune",
  "5" = "CN_NECC_End", "6" = "CN_NECC_SCC"
)
banksy_niche_colors <- c(
  "0" = "#D73A38", "1" = "#F2A541", "2" = "#435DAB",
  "3" = "#D6BB38", "4" = "#42A56D", "5" = "#43AEC3",
  "6" = "#9B65AD", "7" = "#A0A0A0"
)

banksy_niche_labels <- function(niches) {
  ids <- as.character(niches)
  labels <- unname(banksy_niche_names[ids])
  missing <- is.na(labels)
  labels[missing] <- paste0("Niche ", ids[missing], " (unassigned)")
  stats::setNames(labels, ids)
}

banksy_niche_palette <- function(niches) {
  ids <- as.character(niches)
  colors <- unname(banksy_niche_colors[ids])
  colors[is.na(colors)] <- "#A0A0A0"
  stats::setNames(colors, ids)
}

# Data must contain niche (original numbering), gene name, group, detection rate and colour z-score.
# Combine the left text/dot column and the right bubble plot with patchwork; keep each row strictly aligned to the same niche.
plot_banksy_niche_markers <- function(data, niche_ids, gene_col, group_col,
                                       title, subtitle, size_max,
                                       size_breaks, right_width = 13,
                                       label_width = 3.2, base_size = 11) {
  if (!requireNamespace("patchwork", quietly = TRUE)) {
    stop("Drawing colored Niche labels requires patchwork: install.packages('patchwork')")
  }
  niche_ids <- as.character(niche_ids)
  labels <- banksy_niche_labels(niche_ids)
  colors <- banksy_niche_palette(niche_ids)
  if (anyDuplicated(unname(labels))) stop("Duplicated niche display names, please check the mapping.")
  plot_data <- data
  plot_data$niche_id_plot <- factor(as.character(plot_data$niche), levels = rev(niche_ids))
  label_data <- data.frame(
    niche_id_plot = factor(niche_ids, levels = rev(niche_ids)),
    niche_label = unname(labels[niche_ids]),
    niche_color = unname(colors[niche_ids]),
    header = "Spatial niche",
    stringsAsFactors = FALSE
  )
  p_labels <- ggplot2::ggplot(label_data,
                              ggplot2::aes(y = niche_id_plot)) +
    ggplot2::geom_point(ggplot2::aes(x = 0.08, color = niche_id_plot),
                        size = 5, show.legend = FALSE) +
    ggplot2::geom_text(ggplot2::aes(x = 0.20, label = niche_label),
                        hjust = 0, size = 7) +
    ggplot2::facet_grid(. ~ header) +
    ggplot2::scale_color_manual(values = stats::setNames(unname(colors[niche_ids]),
                                                       niche_ids)) +
    ggplot2::scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    ggplot2::scale_y_discrete(limits = rev(niche_ids), expand = ggplot2::expansion(add = 0.6)) +
    ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(axis.line = ggplot2::element_blank(),
                   axis.text = ggplot2::element_blank(),
                   axis.ticks = ggplot2::element_blank(),
                   axis.title = ggplot2::element_blank(),
                   panel.grid = ggplot2::element_blank(),
                   strip.background = ggplot2::element_rect(color = "black", fill = NA, linewidth = 1),
                   strip.text = ggplot2::element_text(size = base_size + 2, face = "bold",
                                                      margin = ggplot2::margin(t = 3, b = 3, l = 5, r = 5)),
                   strip.clip = "off",
                   panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 1),
                   plot.margin = ggplot2::margin(5.5, 0, 5.5, 5.5))

  p_genes <- ggplot2::ggplot(plot_data,
                             ggplot2::aes(x = .data[[gene_col]], y = niche_id_plot)) +
    ggplot2::geom_point(ggplot2::aes(size = pct_positive, fill = color_z_clipped),
                        shape = 21, color = "grey20", stroke = 0.6) +
    ggplot2::facet_grid(stats::as.formula(paste0(". ~ ", group_col)),
                        scales = "free_x", space = "free_x") +
    ggplot2::scale_y_discrete(limits = rev(niche_ids), expand = ggplot2::expansion(add = 0.6)) +
    ggplot2::scale_fill_gradient2(low = "#3778B2", mid = "#F5F5F5",
                                  high = "#BC3333", midpoint = 0,
                                  limits = c(-1, 1), name = "Avg. exp.\n(gene z)") +
    ggplot2::scale_size_continuous(range = c(1, 14),
                                   limits = c(0, size_max), breaks = size_breaks,
                                   name = "Pct. exp.") +
    ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(panel.grid.major = ggplot2::element_line(color = "grey92", linewidth = 0.2),
                   panel.grid.minor = ggplot2::element_blank(),
                   axis.text.x = ggplot2::element_text(angle = 55, hjust = 1, vjust = 1, size = base_size + 3, face = "bold"),
                   axis.text.y = ggplot2::element_blank(),
                   axis.ticks.y = ggplot2::element_blank(),
                   axis.title.y = ggplot2::element_blank(),
                   strip.background = ggplot2::element_rect(color = "black", fill = NA, linewidth = 1),
                   strip.text = ggplot2::element_text(size = base_size + 2, face = "bold",
                                                      margin = ggplot2::margin(t = 3, b = 3, l = 8, r = 8)),
                   strip.clip = "off",
                   panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 1),
                   panel.spacing.x = grid::unit(0.8, "lines"),
                   legend.title = ggplot2::element_text(size = base_size + 1, face = "bold"),
                   legend.text = ggplot2::element_text(size = base_size),
                   plot.margin = ggplot2::margin(5.5, 5.5, 5.5, 0)) +
    ggplot2::labs(x = NULL)

  (p_labels + p_genes + patchwork::plot_layout(widths = c(label_width, right_width))) +
    patchwork::plot_annotation(
      title = title, subtitle = subtitle,
      theme = ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", size = base_size + 4),
        plot.subtitle = ggplot2::element_text(size = base_size + 1)
      )
    )
}
