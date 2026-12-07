################################################################################
# Xenium spatial maps: one plot per sample x subtype
# Output directory: C:/WorkStation/Station1/Project8_NECC/Space/R_Type
################################################################################

library(Seurat)
library(ggplot2)

# ============================================================
# Parameters (everything to edit is here)
# ============================================================
PLOT_PARAMS <- list(
  base_dir    = "C:/WorkStation/Station1/Project8_NECC/Space",
  object_file = "subtype_new_combined.rds",
  # if meta.data has no spatial_x/spatial_y, fill them in from this file
  coords_file = "Xenium_cell_centroids_for_BANKSY.rds",
  output_dir  = "C:/WorkStation/Station1/Project8_NECC/Space/R_Type",

  sample_col  = "sample_id",
  # Subtype column: subtype_merged (10 classes, SCNECC/SCC/T cells, etc.)
  # To use the fine-grained types before merging, change to "subtype_original"
  group_col   = "subtype_merged",

  point_size_bg = 0.15,   # background cell point size
  point_size_fg = 0.35,   # target subtype point size
  bg_color      = "grey85",
  fg_color      = "#D62728",   # color of the target subtype in the single-subtype plot

  width = 8, height = 8, dpi = 300,
  also_plot_overview = TRUE   # also output an overview plot of all subtypes for each sample
)

dir.create(PLOT_PARAMS$output_dir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# 1. Read the object and coordinates
# ============================================================
if (exists("subtype_new_combined")) {
  obj <- subtype_new_combined
} else {
  obj <- readRDS(file.path(PLOT_PARAMS$base_dir, PLOT_PARAMS$object_file))
}

meta <- obj[[]]

if (!all(c("spatial_x", "spatial_y") %in% colnames(meta))) {
  coords_path <- file.path(PLOT_PARAMS$base_dir, PLOT_PARAMS$coords_file)
  if (!file.exists(coords_path)) {
    stop("meta.data has no spatial_x/spatial_y and no coordinate file was found: ", coords_path)
  }
  coords <- readRDS(coords_path)
  missing_cells <- setdiff(rownames(meta), rownames(coords))
  if (length(missing_cells) > 0) {
    stop("There are ", length(missing_cells), " cells without coordinates, e.g.: ",
         paste(head(missing_cells), collapse = ", "))
  }
  meta$spatial_x <- coords[rownames(meta), "spatial_x"]
  meta$spatial_y <- coords[rownames(meta), "spatial_y"]
}

for (col in c(PLOT_PARAMS$sample_col, PLOT_PARAMS$group_col)) {
  if (!col %in% colnames(meta)) stop("Missing column in meta.data: ", col)
}

plot_df <- data.frame(
  sample_id = as.character(meta[[PLOT_PARAMS$sample_col]]),
  group     = as.character(meta[[PLOT_PARAMS$group_col]]),
  x         = as.numeric(meta$spatial_x),
  y         = as.numeric(meta$spatial_y),
  stringsAsFactors = FALSE
)
plot_df <- plot_df[!is.na(plot_df$x) & !is.na(plot_df$y) &
                     !is.na(plot_df$sample_id) & !is.na(plot_df$group), ]

samples <- sort(unique(plot_df$sample_id))
groups  <- sort(unique(plot_df$group))

cat("Samples: ", paste(samples, collapse = ", "), "\n")
cat("Subtypes: ", paste(groups, collapse = ", "), "\n")

# ============================================================
# 2. Utility functions
# ============================================================
# File names cannot contain / \ : and similar characters (e.g. "B/Plasma cells")
safe_name <- function(x) gsub("[^A-Za-z0-9_.-]+", "_", x)

# Prefer ragg (faster than the default device with many points, and avoids the ggsave problems seen earlier)
save_plot <- function(p, path) {
  if (requireNamespace("ragg", quietly = TRUE)) {
    ggsave(path, p, device = ragg::agg_png,
           width = PLOT_PARAMS$width, height = PLOT_PARAMS$height,
           dpi = PLOT_PARAMS$dpi)
  } else {
    ggsave(path, p,
           width = PLOT_PARAMS$width, height = PLOT_PARAMS$height,
           dpi = PLOT_PARAMS$dpi)
  }
}

base_theme <- theme_classic() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5))

# One colour scheme for all subtypes, so colours match across samples and plots
if (requireNamespace("RColorBrewer", quietly = TRUE) && length(groups) <= 12) {
  group_colors <- setNames(
    RColorBrewer::brewer.pal(max(3, length(groups)), "Paired")[seq_along(groups)],
    groups
  )
} else {
  group_colors <- setNames(hcl.colors(length(groups), palette = "Set 2"), groups)
}

# ============================================================
# 3. Plot each sample x each subtype separately
# ============================================================
summary_rows <- list()

for (sid in samples) {
  sdf <- plot_df[plot_df$sample_id == sid, , drop = FALSE]
  sample_dir <- file.path(PLOT_PARAMS$output_dir, safe_name(sid))
  dir.create(sample_dir, recursive = TRUE, showWarnings = FALSE)

  cat("\nProcessing sample: ", sid, " (", nrow(sdf), " cells)\n", sep = "")

  for (g in groups) {
    fg <- sdf[sdf$group == g, , drop = FALSE]
    n_fg <- nrow(fg)
    summary_rows[[length(summary_rows) + 1]] <- data.frame(
      sample_id = sid, group = g, n_cells = n_fg,
      percent = round(100 * n_fg / nrow(sdf), 2)
    )

    if (n_fg == 0) {
      cat("  ", g, ": this sample has no such subtype; skipping\n", sep = "")
      next
    }

    p <- ggplot() +
      geom_point(data = sdf, aes(x = x, y = y),
                 color = PLOT_PARAMS$bg_color,
                 size = PLOT_PARAMS$point_size_bg) +
      geom_point(data = fg, aes(x = x, y = y),
                 color = PLOT_PARAMS$fg_color,
                 size = PLOT_PARAMS$point_size_fg) +
      coord_fixed() +
      scale_y_reverse() +
      labs(title = paste0(sid, " - ", g),
           subtitle = paste0(n_fg, " cells (",
                             sprintf("%.1f", 100 * n_fg / nrow(sdf)),
                             "% of sample)"),
           x = "Spatial X", y = "Spatial Y") +
      base_theme

    save_plot(p, file.path(sample_dir,
                           paste0(safe_name(sid), "__", safe_name(g), ".png")))
    cat("  ", g, ": ", n_fg, " cells, saved\n", sep = "")
  }

  # overview plot per sample (all subtypes in one plot, each with its own color)
  if (isTRUE(PLOT_PARAMS$also_plot_overview)) {
    p_all <- ggplot(sdf, aes(x = x, y = y, color = group)) +
      geom_point(size = PLOT_PARAMS$point_size_fg) +
      scale_color_manual(values = group_colors, drop = FALSE, name = "Subtype") +
      guides(color = guide_legend(override.aes = list(size = 3))) +
      coord_fixed() +
      scale_y_reverse() +
      labs(title = paste0(sid, " - all subtypes"),
           x = "Spatial X", y = "Spatial Y") +
      base_theme
    save_plot(p_all, file.path(sample_dir,
                               paste0(safe_name(sid), "__ALL_subtypes.png")))
  }
}

# ============================================================
# 4. Save the cell counts per sample and per subtype
# ============================================================
summary_df <- do.call(rbind, summary_rows)
write.csv(summary_df,
          file.path(PLOT_PARAMS$output_dir, "sample_subtype_cell_counts.csv"),
          row.names = FALSE)

cat("\nDone. Figures saved in: ", PLOT_PARAMS$output_dir, "\n")
cat("One subfolder per sample, containing individual subtype plots and an ALL_subtypes overview plot.\n")
