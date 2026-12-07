# ============================================================
# Visualize within-niche cell-cell communication - alluvial plot
# ============================================================
# Purpose: combine the top 5 intra-niche communications across all niches and show them as an alluvial plot
# Display: flow from niche -> cell type pair -> ligand-receptor pair

library(ggplot2)
library(dplyr)
library(tidyr)
library(ggalluvial)
library(viridis)

# ============================================================
# Parameter configuration
# ============================================================
CFG <- list(
  input_dir = "Mac_Analysis_Niche_Based_Results",
  output_dir = "Mac_Analysis_Niche_Based_Results/Communication_Visualization",
  top_n = 5  # extract the top N communication pairs per niche
)

dir.create(CFG$output_dir, recursive = TRUE, showWarnings = FALSE)
out <- function(filename) file.path(CFG$output_dir, filename)

# ============================================================
# 1. Read the intra-niche communication data for all niches
# ============================================================
message("========================================")
message("Reading within-niche communication data")
message("========================================\n")

input_file <- file.path(CFG$input_dir, "15_niche_internal_communication_all.csv")

if (!file.exists(input_file)) {
  stop("File not found: ", input_file, "\n",
       "Please run Mac_Analysis_Niche_Based.R first to generate the data")
}

comm_data <- read.csv(input_file, stringsAsFactors = FALSE)

message("Read data: ", nrow(comm_data), " communication records")
message("Niches covered: ", paste(sort(unique(comm_data$niche)), collapse = ", "))

# ============================================================
# 2. Extract the top N communication pairs for each niche
# ============================================================
message("\nExtracting the top ", CFG$top_n, " communication pairs per niche...")

top_comm <- comm_data %>%
  group_by(niche) %>%
  arrange(desc(comm_score)) %>%
  slice_head(n = CFG$top_n) %>%
  ungroup()

message("Extracted ", nrow(top_comm), " top communication records")

# Save the top communication data
write.csv(top_comm, out("top_communications_by_niche.csv"), row.names = FALSE)

# ============================================================
# 3. Prepare the alluvial plot data
# ============================================================
message("\nPreparing alluvial plot data...")

# Create cell type pair labels
top_comm <- top_comm %>%
  mutate(
    cell_pair = paste(sender_type, "→", receiver_type),
    interaction = paste0(ligand, "-", receptor),
    niche_label = paste0("Niche ", niche),
    # communication strength (used for alluvial width)
    comm_strength = comm_score * 100
  )

# Count values in each dimension
n_niches <- length(unique(top_comm$niche))
n_cell_pairs <- length(unique(top_comm$cell_pair))
n_interactions <- length(unique(top_comm$interaction))

message("  Number of niches: ", n_niches)
message("  Number of cell-type pairs: ", n_cell_pairs)
message("  Number of ligand-receptor pairs: ", n_interactions)

# ============================================================
# 4. Main alluvial plot: niche -> cell type pair -> ligand-receptor pair
# ============================================================
message("\nGenerating main alluvial plot...")

river_data <- top_comm %>%
  select(niche_label, cell_pair, interaction, comm_strength) %>%
  arrange(niche_label, desc(comm_strength))

# Colour scheme - colour by niche
niche_colors <- setNames(
  viridis(n_niches, option = "D"),
  sort(unique(river_data$niche_label))
)

p_main <- ggplot(
  river_data,
  aes(axis1 = niche_label, axis2 = cell_pair, axis3 = interaction, y = comm_strength)
) +
  geom_alluvium(aes(fill = niche_label), width = 1/12, alpha = 0.7) +
  geom_stratum(width = 1/12, fill = "white", color = "grey30", size = 0.3) +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)),
            size = 2.8, fontface = "bold") +
  scale_x_discrete(
    limits = c("Niche", "Cell Type Pair", "Ligand-Receptor"),
    expand = c(0.15, 0.05)
  ) +
  scale_fill_manual(values = niche_colors, name = "Niche") +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.text.y = element_blank(),
    axis.text.x = element_text(face = "bold", size = 13),
    axis.title = element_blank(),
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 12),
    legend.text = element_text(size = 10),
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5),
    plot.margin = margin(10, 10, 10, 10)
  ) +
  labs(
    title = "Cell-Cell Communication Across BANKSY Niches",
    subtitle = paste0("Top", CFG$top_n, " communications per niche | Flow width = communication score")
  )

ggsave(
  filename = out("01_main_river_plot_all_niches.pdf"),
  plot = p_main,
  width = 18,
  height = 12
)

ggsave(
  filename = out("01_main_river_plot_all_niches.png"),
  plot = p_main,
  width = 18,
  height = 12,
  dpi = 300
)

message("  ✓ Main alluvial plot saved")

# ============================================================
# 5. Alluvial plot grouped by cell type pair
# ============================================================
message("\nGenerating alluvial plot grouped by cell-type pair...")

# Summarize communication strength for each cell type pair
cell_pair_summary <- top_comm %>%
  group_by(cell_pair) %>%
  summarise(
    total_strength = sum(comm_strength),
    n_niches = n_distinct(niche),
    n_interactions = n_distinct(interaction),
    .groups = "drop"
  ) %>%
  arrange(desc(total_strength))

# Take the 10 strongest cell type pairs
top_cell_pairs <- head(cell_pair_summary$cell_pair, 10)

river_cell_pair <- top_comm %>%
  filter(cell_pair %in% top_cell_pairs) %>%
  select(niche_label, cell_pair, interaction, comm_strength)

p_cell_pair <- ggplot(
  river_cell_pair,
  aes(axis1 = niche_label, axis2 = cell_pair, axis3 = interaction, y = comm_strength)
) +
  geom_alluvium(aes(fill = cell_pair), width = 1/12, alpha = 0.7) +
  geom_stratum(width = 1/12, fill = "white", color = "grey30", size = 0.3) +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)),
            size = 2.5, fontface = "bold") +
  scale_x_discrete(
    limits = c("Niche", "Cell Type Pair", "Ligand-Receptor"),
    expand = c(0.15, 0.05)
  ) +
  scale_fill_viridis_d(option = "C", name = "Cell Type Pair") +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.text.y = element_blank(),
    axis.text.x = element_text(face = "bold", size = 13),
    axis.title = element_blank(),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 11),
    legend.text = element_text(size = 9),
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5),
    plot.margin = margin(10, 10, 10, 10)
  ) +
  labs(
    title = "Top Cell-Cell Interactions Across Niches",
    subtitle = "Top10 cell type pairs by communication strength"
  )

ggsave(
  filename = out("02_river_plot_by_cell_pairs.pdf"),
  plot = p_cell_pair,
  width = 20,
  height = 12
)

ggsave(
  filename = out("02_river_plot_by_cell_pairs.png"),
  plot = p_cell_pair,
  width = 20,
  height = 12,
  dpi = 300
)

message("  ✓ Cell-type-pair alluvial plot saved")

# ============================================================
# 6. Alluvial plot for a single niche (one plot per niche)
# ============================================================
message("\nGenerating alluvial plots for each niche separately...")

niches <- sort(unique(top_comm$niche))

for (niche_id in niches) {
  niche_data <- top_comm %>%
    filter(niche == niche_id) %>%
    select(cell_pair, interaction, comm_strength) %>%
    arrange(desc(comm_strength))

  if (nrow(niche_data) == 0) next

  p_niche <- ggplot(
    niche_data,
    aes(axis1 = cell_pair, axis2 = interaction, y = comm_strength)
  ) +
    geom_alluvium(aes(fill = cell_pair), width = 1/8, alpha = 0.7) +
    geom_stratum(width = 1/8, fill = "white", color = "grey30", size = 0.4) +
    geom_text(stat = "stratum", aes(label = after_stat(stratum)),
              size = 3.5, fontface = "bold") +
    scale_x_discrete(
      limits = c("Cell Type Pair", "Ligand-Receptor"),
      expand = c(0.15, 0.05)
    ) +
    scale_fill_brewer(palette = "Set3", name = "Cell Type Pair") +
    theme_minimal(base_size = 13) +
    theme(
      panel.grid = element_blank(),
      axis.text.y = element_blank(),
      axis.text.x = element_text(face = "bold", size = 14),
      axis.title = element_blank(),
      legend.position = "right",
      legend.title = element_text(face = "bold", size = 12),
      legend.text = element_text(size = 10),
      plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
      plot.subtitle = element_text(size = 11, hjust = 0.5),
      plot.margin = margin(10, 10, 10, 10)
    ) +
    labs(
      title = paste0("Niche ", niche_id, " Internal Communication"),
      subtitle = paste0("Top", CFG$top_n, " cell-cell communications")
    )

  ggsave(
    filename = out(paste0("03_river_plot_niche_", niche_id, ".pdf")),
    plot = p_niche,
    width = 12,
    height = 8
  )

  message("  ✓ Niche ", niche_id, " alluvial plot saved")
}

# ============================================================
# 7. Generate the communication strength heatmap
# ============================================================
message("\nGenerating communication strength heatmap...")

# Build a niche x cell type pair matrix
heatmap_data <- top_comm %>%
  group_by(niche, cell_pair) %>%
  summarise(
    mean_comm_score = mean(comm_score),
    n_interactions = n(),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from = niche,
    values_from = mean_comm_score,
    values_fill = 0
  )

# Convert to matrix
heatmap_matrix <- as.matrix(heatmap_data %>% select(-cell_pair))
rownames(heatmap_matrix) <- heatmap_data$cell_pair

library(pheatmap)

pdf(out("04_heatmap_communication_strength.pdf"), width = 10, height = 12)
pheatmap(
  heatmap_matrix,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  color = colorRampPalette(c("white", "yellow", "orange", "red"))(100),
  main = "Cell-Cell Communication Strength Across Niches",
  fontsize = 10,
  fontsize_row = 9,
  fontsize_col = 11,
  angle_col = 45,
  display_numbers = FALSE,
  border_color = "grey60"
)
dev.off()

message("  ✓ Heatmap saved")

# ============================================================
# 8. Generate the statistical summary
# ============================================================
message("\nGenerating summary statistics...")

# Summarize by niche
niche_stats <- top_comm %>%
  group_by(niche) %>%
  summarise(
    n_communications = n(),
    n_cell_pairs = n_distinct(cell_pair),
    n_interactions = n_distinct(interaction),
    mean_comm_score = mean(comm_score),
    top_cell_pair = cell_pair[which.max(comm_score)],
    top_interaction = interaction[which.max(comm_score)],
    max_comm_score = max(comm_score),
    .groups = "drop"
  )

write.csv(niche_stats, out("05_niche_communication_statistics.csv"), row.names = FALSE)

# Summarize by cell type pair
write.csv(cell_pair_summary, out("05_cell_pair_communication_statistics.csv"), row.names = FALSE)

# Generate a text report
sink(out("06_visualization_summary.txt"))
cat("========================================\n")
cat("Niche internal communication visualization report\n")
cat("========================================\n\n")

cat("Analysis parameters:\n")
cat("  Top", CFG$top_n, "communications extracted per niche\n\n")

cat("Data overview:\n")
cat("  Total niches: ", n_niches, "\n")
cat("  Total communication records: ", nrow(top_comm), "\n")
cat("  Cell type pairs involved: ", n_cell_pairs, "\n")
cat("  Ligand-receptor pairs involved: ", n_interactions, "\n\n")

cat("Communication statistics per niche:\n")
for (i in 1:nrow(niche_stats)) {
  row <- niche_stats[i, ]
  cat("----------------------------------------\n")
  cat("Niche", row$niche, ":\n")
  cat("  Number of communication pairs: ", row$n_communications, "\n")
  cat("  Number of cell type pairs: ", row$n_cell_pairs, "\n")
  cat("  Mean communication score: ", sprintf("%.3f", row$mean_comm_score), "\n")
  cat("  Strongest communication: ", row$top_cell_pair, " (", row$top_interaction, ")\n")
  cat("  Maximum score: ", sprintf("%.3f", row$max_comm_score), "\n")
}

cat("\n----------------------------------------\n")
cat("Top10 cell type pairs (by total communication strength):\n")
cat("----------------------------------------\n")
for (i in 1:min(10, nrow(cell_pair_summary))) {
  row <- cell_pair_summary[i, ]
  cat(sprintf("%2d. %s\n", i, row$cell_pair))
  cat(sprintf("    Total strength: %.2f | present in %d niches | %d ligand-receptor pairs\n",
              row$total_strength, row$n_niches, row$n_interactions))
}

sink()

message("  ✓ Summary statistics saved")

# ============================================================
# 9. Done
# ============================================================
message("\n========================================")
message("Visualization complete!")
message("========================================")
message("Output directory: ", normalizePath(CFG$output_dir))
message("\nGenerated files:")
message("  01_main_river_plot_all_niches.pdf/png - main alluvial plot (all niches)")
message("  02_river_plot_by_cell_pairs.pdf/png - alluvial plot grouped by cell-type pair")
message("  03_river_plot_niche_X.pdf - alluvial plot for each niche separately")
message("  04_heatmap_communication_strength.pdf - communication strength heatmap")
message("  05_*.csv - summary statistics")
message("  06_visualization_summary.txt - visualization summary report")
message("========================================\n")
