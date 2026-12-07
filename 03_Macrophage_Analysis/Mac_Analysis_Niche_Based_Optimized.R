# ============================================================
# Niche-based macrophage analysis - optimized version
# ============================================================
# Analysis workflow:
# 1. Cell communication: communication strength of ligand-receptor pairs sent by Mac/Tumor within each niche
# 2. Alluvial plot: communication flow niche -> ligand-receptor pair -> receiving cell type
# 3. Communication heatmap: strength matrix of the top communication pairs per niche
# 4. Distance analysis: spatial distance distribution between Mac and Tumor/T cells (grouped by niche)
# 5. Differential expression: FindAllMarkers to identify Mac marker genes in each niche
# 6. Intra-niche communication network: interactions between cell types

library(Seurat)
library(RANN)
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggalluvial)
library(pheatmap)
library(RColorBrewer)

# ============================================================
# Parameter configuration
# ============================================================
CFG <- list(
  # Input/output paths
  input_file = "BANKSY_results_cross_sample/subtype_new_combined_BANKSY_niche.rds",
  output_dir = "Mac_Analysis_Niche_Based_Results",

  # Cell type labels (consistent with the BANKSY pipeline)
  tumor_label = "SCNECC",
  mac_label = "Mac",
  t_label = "T cell",

  # Metadata column names
  sample_col = "sample_id",
  celltype_col = "subtype_merged",
  niche_col = "banksy_niche",

  # spatial distance parameters (micrometers)
  um_per_coordinate_unit = 1,
  mac_tumor_radius_um = 100,
  mac_t_radius_um = 50,

  # differential expression parameters
  min_pct = 0.1,
  logfc_threshold = 0.25,
  top_n_genes = 10,

  # Communication analysis parameters
  min_expr_pct = 10,
  min_cells_per_niche = 5
)

# Create the output directory
dir.create(CFG$output_dir, recursive = TRUE, showWarnings = FALSE)
out <- function(filename) file.path(CFG$output_dir, filename)
write_table <- function(x, filename) {
  utils::write.csv(x, out(filename), row.names = FALSE, na = "")
}

# ============================================================
# Niche name mapping and color scheme (identical to BANKSY)
# ============================================================
niche_name_map <- c(
  "0" = "CN_NECC1",
  "1" = "CN_NECC2",
  "2" = "CN_NECC_CAF",
  "3" = "CN_NECC_Mac",
  "4" = "CN_NECC_Immune",
  "5" = "CN_NECC_End",
  "6" = "CN_NECC_SCC"
)

niche_color_map <- c(
  "CN_NECC1" = "#D73A38",
  "CN_NECC2" = "#F2A541",
  "CN_NECC_CAF" = "#435DAB",
  "CN_NECC_Mac" = "#D6BB38",
  "CN_NECC_Immune" = "#42A56D",
  "CN_NECC_End" = "#43AEC3",
  "CN_NECC_SCC" = "#9B65AD"
)

# Helper: convert niche ID to display name
map_niche_name <- function(niche_id) {
  niche_id <- as.character(niche_id)
  ifelse(niche_id %in% names(niche_name_map),
         niche_name_map[niche_id],
         paste0("Niche", niche_id))
}

# ============================================================
# 1. Read the BANKSY result object
# ============================================================
message("========================================")
message("Reading BANKSY result object")
message("========================================\n")

obj <- readRDS(CFG$input_file)

if (!inherits(obj, "Seurat") || !"Xenium" %in% names(obj@assays)) {
  stop("Input must be a Seurat object containing a Xenium assay")
}

# Extract metadata
meta <- obj[[]]
required_cols <- c(CFG$sample_col, CFG$celltype_col, CFG$niche_col,
                   "spatial_x", "spatial_y")

if (!all(required_cols %in% names(meta))) {
  stop("Missing metadata columns: ", paste(setdiff(required_cols, names(meta)), collapse = ", "))
}

# Normalize metadata
meta$cell_id <- rownames(meta)
meta$sample_id <- as.character(meta[[CFG$sample_col]])
meta$celltype <- as.character(meta[[CFG$celltype_col]])
meta$niche <- as.character(meta[[CFG$niche_col]])
meta$x_um <- as.numeric(meta$spatial_x) * CFG$um_per_coordinate_unit
meta$y_um <- as.numeric(meta$spatial_y) * CFG$um_per_coordinate_unit

# Filter out invalid data
valid <- !is.na(meta$sample_id) & nzchar(meta$sample_id) &
  !is.na(meta$celltype) & !is.na(meta$niche) &
  is.finite(meta$x_um) & is.finite(meta$y_um)

if (any(!valid)) {
  warning(sum(!valid), " cells lack required labels/coordinates and were excluded")
  meta <- meta[valid, , drop = FALSE]
}

# Check for the required cell types
if (!all(c(CFG$tumor_label, CFG$mac_label, CFG$t_label) %in% meta$celltype)) {
  stop("Missing SCNECC/Mac/T cell labels")
}

# Count cells per niche
write_table(as.data.frame(table(
  niche = meta$niche,
  celltype = meta$celltype
)), "00_niche_celltype_counts.csv")

message("Total cells: ", nrow(meta))
message("Number of niches: ", length(unique(meta$niche)))
message("Number of samples: ", length(unique(meta$sample_id)))

# ============================================================
# 2. Define ligand-receptor pairs
# ============================================================
message("\n========================================")
message("Define ligand-receptor pairs")
message("========================================\n")

# Define all ligand-receptor pairs (sent by Mac and by Tumor)
lr_pairs <- data.frame(
  sender = c(
    # Mac to tumor cell
    rep("Mac", 13),
    # Mac to T cell
    rep("Mac", 12),
    # Tumor to T cell
    rep("Tumor", 15),
    # Tumor to Mac
    rep("Tumor", 12)
  ),
  ligand = c(
    # Mac -> Tumor
    "TNF", "TGFB1", "IL10", "SPP1", "IL1B", "IL6", "VEGFA", "CCL2",
    "CXCL12", "FN1", "MMP9", "PDGFB", "CSF1",
    # Mac -> T cell
    "CD274", "CD80", "CD86", "CXCL9", "CXCL10", "CCL5", "IL12A", "IL12B",
    "IL15", "IL18", "CD40", "ICOSL",
    # Tumor -> T cell
    "CD274", "PDCD1LG2", "CD80", "CD86", "NECTIN2", "PVR",
    "IL6", "IL10", "TGFB1", "CXCL12", "CCL2", "CCL5",
    "FAS", "FASLG", "TNFSF10",
    # Tumor -> Mac
    "CSF1", "CSF2", "CCL2", "CXCL12", "IL6", "IL10",
    "TGFB1", "VEGFA", "FN1", "SPP1", "CD47", "PVR"
  ),
  receiver_type = c(
    # Mac -> Tumor
    rep("Tumor", 13),
    # Mac -> T cell
    rep("T cell", 12),
    # Tumor -> T cell
    rep("T cell", 15),
    # Tumor -> Mac
    rep("Mac", 12)
  ),
  receptor = c(
    # Tumor receptor (Mac as sender)
    "TNFRSF1A", "TGFBR2", "IL10RA", "CD44", "IL1R1", "IL6R", "FLT1", "CCR2",
    "CXCR4", "ITGAV", "MMP2", "PDGFRB", "CSF1R",
    # T cell receptor (Mac as sender)
    "PDCD1", "CD28", "CD28", "CXCR3", "CXCR3", "CCR5", "IL12RB1", "IL12RB2",
    "IL15RA", "IL18R1", "CD40LG", "ICOS",
    # T cell receptor (Tumor as sender)
    "PDCD1", "PDCD1", "CD28", "CD28", "TIGIT", "TIGIT",
    "IL6R", "IL10RA", "TGFBR2", "CXCR4", "CCR2", "CCR5",
    "FAS", "FAS", "TNFRSF10B",
    # Mac receptor (Tumor as sender)
    "CSF1R", "CSF2RA", "CCR2", "CXCR4", "IL6R", "IL10RA",
    "TGFBR2", "FLT1", "ITGAV", "CD44", "SIRPA", "CD47"
  ),
  stringsAsFactors = FALSE
)

lr_pairs$pair_name <- paste(lr_pairs$ligand, lr_pairs$receptor, sep = "_")

# Check which ligand-receptor pairs are in the Xenium panel
counts <- LayerData(obj, assay = "Xenium", layer = "counts")
lr_pairs$ligand_in_panel <- lr_pairs$ligand %in% rownames(counts)
lr_pairs$receptor_in_panel <- lr_pairs$receptor %in% rownames(counts)
lr_pairs$both_in_panel <- lr_pairs$ligand_in_panel & lr_pairs$receptor_in_panel

write_table(lr_pairs, "01_ligand_receptor_pairs_panel_coverage.csv")

# Keep only ligand-receptor pairs present in both panels
lr_pairs_valid <- lr_pairs[lr_pairs$both_in_panel, ]

message("Total ligand-receptor pairs: ", nrow(lr_pairs))
message("Ligand-receptor pairs covered by the panel: ", nrow(lr_pairs_valid))

# ============================================================
# 3. Compute cell communication per niche
# ============================================================
message("\n========================================")
message("Compute cell communication within each niche")
message("========================================\n")

# Extract the cells of each niche
niches <- sort(unique(meta$niche))

# Store the communication results for each niche
niche_comm_list <- list()

for (niche_id in niches) {
  message("Processing niche ", niche_id, " (", map_niche_name(niche_id), ")...")

  # Extract cells of this niche
  niche_cells <- meta[meta$niche == niche_id, ]

  # Extract macrophages, tumor cells and T cells
  mac_cells <- niche_cells[niche_cells$celltype == CFG$mac_label, ]
  tumor_cells <- niche_cells[niche_cells$celltype == CFG$tumor_label, ]
  t_cells <- niche_cells[niche_cells$celltype == CFG$t_label, ]

  # compute expression for each ligand-receptor pair
  comm_results <- list()

  for (i in seq_len(nrow(lr_pairs_valid))) {
    pair <- lr_pairs_valid[i, ]

    # select sender cells by sender
    if (pair$sender == "Mac") {
      sender_cells <- mac_cells
    } else if (pair$sender == "Tumor") {
      sender_cells <- tumor_cells
    } else {
      next
    }

    # select receiver cells by receiver_type
    if (pair$receiver_type == "Tumor") {
      receiver_cells <- tumor_cells
    } else if (pair$receiver_type == "T cell") {
      receiver_cells <- t_cells
    } else if (pair$receiver_type == "Mac") {
      receiver_cells <- mac_cells
    } else {
      next
    }

    # skip cases where sender and receiver are the same cell type
    if (pair$sender == pair$receiver_type) next

    if (nrow(sender_cells) == 0 || nrow(receiver_cells) == 0) next

    # extract ligand and receptor expression
    ligand_expr <- counts[pair$ligand, sender_cells$cell_id, drop = FALSE]
    receptor_expr <- counts[pair$receptor, receiver_cells$cell_id, drop = FALSE]

    # compute the positive expression rate
    n_sender_positive <- sum(ligand_expr > 0)
    n_receiver_positive <- sum(receptor_expr > 0)

    pct_sender_positive <- n_sender_positive / nrow(sender_cells) * 100
    pct_receiver_positive <- n_receiver_positive / nrow(receiver_cells) * 100

    # compute the communication score (product of ligand and receptor positivity rates)
    comm_score <- (pct_sender_positive / 100) * (pct_receiver_positive / 100)

    # store the results
    comm_results[[pair$pair_name]] <- data.frame(
      niche = niche_id,
      niche_name = map_niche_name(niche_id),
      sender = pair$sender,
      receiver = pair$receiver_type,
      ligand = pair$ligand,
      receptor = pair$receptor,
      pair_name = pair$pair_name,
      n_sender = nrow(sender_cells),
      n_receiver = nrow(receiver_cells),
      n_sender_positive = n_sender_positive,
      n_receiver_positive = n_receiver_positive,
      pct_sender_positive = pct_sender_positive,
      pct_receiver_positive = pct_receiver_positive,
      comm_score = comm_score,
      stringsAsFactors = FALSE
    )
  }

  if (length(comm_results) > 0) {
    niche_comm_list[[niche_id]] <- bind_rows(comm_results)
  }
}

# Merge communication results from all niches
all_niche_comm <- bind_rows(niche_comm_list)

write_table(all_niche_comm, "02_niche_communication_all_pairs.csv")

message("Communication analysis complete: ", nrow(all_niche_comm), " communication records in total")

# Count each communication type
comm_summary <- all_niche_comm %>%
  group_by(sender, receiver) %>%
  summarise(n_pairs = n(), .groups = "drop")

message("\nNumber of communication pairs by category:")
print(comm_summary)

# ============================================================
# 4. Select the top 5 communication pairs and draw the alluvial plot (global Top5 strategy)
# ============================================================
message("\n========================================")
message("Select top 5 communication pairs (by mean strength across all niches)")
message("========================================\n")

# [New strategy]: first average the communication score of each ligand-receptor pair across all niches, then take the global Top5
# Then show how these 5 ligand-receptor pairs behave in each niche

# Mac -> Tumor: global Top5
top5_pairs_mac_tumor <- all_niche_comm %>%
  filter(sender == "Mac", receiver == "Tumor") %>%
  group_by(pair_name, ligand, receptor) %>%
  summarise(
    mean_comm_score = mean(comm_score),
    n_niches = n(),
    total_comm_score = sum(comm_score),
    .groups = "drop"
  ) %>%
  arrange(desc(mean_comm_score)) %>%
  slice_head(n = 5)

top5_mac_to_tumor <- all_niche_comm %>%
  filter(sender == "Mac", receiver == "Tumor") %>%
  inner_join(top5_pairs_mac_tumor %>% select(pair_name), by = "pair_name")

# Mac -> T cell: global Top5
top5_pairs_mac_tcell <- all_niche_comm %>%
  filter(sender == "Mac", receiver == "T cell") %>%
  group_by(pair_name, ligand, receptor) %>%
  summarise(
    mean_comm_score = mean(comm_score),
    n_niches = n(),
    total_comm_score = sum(comm_score),
    .groups = "drop"
  ) %>%
  arrange(desc(mean_comm_score)) %>%
  slice_head(n = 5)

top5_mac_to_tcell <- all_niche_comm %>%
  filter(sender == "Mac", receiver == "T cell") %>%
  inner_join(top5_pairs_mac_tcell %>% select(pair_name), by = "pair_name")

# Tumor -> T cell: global top 5
top5_pairs_tumor_tcell <- all_niche_comm %>%
  filter(sender == "Tumor", receiver == "T cell") %>%
  group_by(pair_name, ligand, receptor) %>%
  summarise(
    mean_comm_score = mean(comm_score),
    n_niches = n(),
    total_comm_score = sum(comm_score),
    .groups = "drop"
  ) %>%
  arrange(desc(mean_comm_score)) %>%
  slice_head(n = 5)

top5_tumor_to_tcell <- all_niche_comm %>%
  filter(sender == "Tumor", receiver == "T cell") %>%
  inner_join(top5_pairs_tumor_tcell %>% select(pair_name), by = "pair_name")

# Tumor -> Mac: global top 5
top5_pairs_tumor_mac <- all_niche_comm %>%
  filter(sender == "Tumor", receiver == "Mac") %>%
  group_by(pair_name, ligand, receptor) %>%
  summarise(
    mean_comm_score = mean(comm_score),
    n_niches = n(),
    total_comm_score = sum(comm_score),
    .groups = "drop"
  ) %>%
  arrange(desc(mean_comm_score)) %>%
  slice_head(n = 5)

top5_tumor_to_mac <- all_niche_comm %>%
  filter(sender == "Tumor", receiver == "Mac") %>%
  inner_join(top5_pairs_tumor_mac %>% select(pair_name), by = "pair_name")

# Merge all top 5 results
top5_comm <- bind_rows(
  top5_mac_to_tumor,
  top5_mac_to_tcell,
  top5_tumor_to_tcell,
  top5_tumor_to_mac
)

# Save summary of global top 5 ligand-receptor pairs
top5_summary <- bind_rows(
  top5_pairs_mac_tumor %>% mutate(sender = "Mac", receiver = "Tumor"),
  top5_pairs_mac_tcell %>% mutate(sender = "Mac", receiver = "T cell"),
  top5_pairs_tumor_tcell %>% mutate(sender = "Tumor", receiver = "T cell"),
  top5_pairs_tumor_mac %>% mutate(sender = "Tumor", receiver = "Mac")
)

write_table(top5_summary, "03a_top5_pairs_global_summary.csv")
write_table(top5_comm, "03b_top5_communication_all_niches.csv")

message("Global top 5 communication pairs (by mean communication score):")
message("  Mac -> Tumor: ", nrow(top5_pairs_mac_tumor), " ligand-receptor pairs")
message("  Mac -> T cell: ", nrow(top5_pairs_mac_tcell), " ligand-receptor pairs")
message("  Tumor -> T cell: ", nrow(top5_pairs_tumor_tcell), " ligand-receptor pairs")
message("  Tumor -> Mac: ", nrow(top5_pairs_tumor_mac), " ligand-receptor pairs")
message("\nShowing how these ligand-receptor pairs behave in each niche:")
message("  Total data rows: ", nrow(top5_comm))

# ============================================================
# 4.1 Draw the alluvial plot (Alluvial Plot) - optimized version
# ============================================================

# Prepare alluvial plot data (keep only the Niche and Interaction columns)
river_data <- top5_comm %>%
  mutate(
    interaction = paste0(ligand, "-", receptor),
    freq = comm_score * 100
  ) %>%
  select(niche_name, sender, interaction, receiver, freq)

# Define all combinations of communication types
comm_types_df <- data.frame(
  sender = c("Mac", "Mac", "Tumor", "Tumor"),
  receiver = c("Tumor", "T cell", "T cell", "Mac"),
  title = c("Mac to Tumor", "Mac to T cell", "Tumor to T cell", "Tumor to Mac"),
  stringsAsFactors = FALSE
)

# Draw an alluvial plot for each communication type
for (i in 1:nrow(comm_types_df)) {
  sender_type <- comm_types_df$sender[i]
  receiver_type <- comm_types_df$receiver[i]
  plot_title <- comm_types_df$title[i]

  message("Plotting alluvial plot: ", plot_title)

  river_subset <- river_data %>%
    filter(sender == sender_type, receiver == receiver_type)

  if (nrow(river_subset) == 0) {
    message("  No data, skipping")
    next
  }

  # Improved alluvial plot: Niche → Interaction only (Receiver column removed)
  p_river <- ggplot(
    river_subset,
    aes(axis1 = niche_name, axis2 = interaction, y = freq)
  ) +
    # alluvial body
    geom_alluvium(aes(fill = niche_name), width = 1/8, alpha = 0.7,
                  color = "white", size = 0.3) +
    # hierarchical blocks
    geom_stratum(width = 1/8, fill = "white", color = "black", size = 0.8) +
    # text labels - horizontal
    geom_text(stat = "stratum", aes(label = after_stat(stratum)),
              size = 2.8, fontface = "bold") +
    # axis settings - keep only two columns
    scale_x_discrete(limits = c("Niche", "Interaction"),
                     expand = c(0.1, 0.05)) +
    # custom color palette
    scale_fill_manual(values = niche_color_map, name = "Spatial Niche") +
    # theme settings
    theme_classic(base_size = 10) +
    theme(
      # legend
      legend.position = "right",
      legend.title = element_text(size = 9, face = "bold"),
      legend.text = element_text(size = 8),
      legend.key.size = unit(0.4, "cm"),
      legend.background = element_rect(fill = "white", color = "black", size = 0.5),
      # axes
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      axis.text.x = element_text(size = 9, face = "bold", color = "black"),
      axis.text.y = element_blank(),
      axis.title = element_blank(),
      # title
      plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 9, hjust = 0.5, color = "grey30"),
      # background - remove the outer border
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA),  # remove the outer border
      plot.margin = margin(10, 10, 10, 10)
    ) +
    labs(
      title = paste0(plot_title, " Communication"),
      subtitle = "Top5 L-R pairs per niche"
    )

  # generate a safe file name
  filename_base <- gsub(" ", "_", tolower(plot_title))

  # Increase height so the signal is not compressed
  ggsave(
    filename = out(paste0("04_river_plot_", filename_base, ".pdf")),
    plot = p_river,
    width = 8,
    height = 10,  # increased from 6 to 10
    device = cairo_pdf
  )

  ggsave(
    filename = out(paste0("04_river_plot_", filename_base, ".png")),
    plot = p_river,
    width = 8,
    height = 10,  # increased from 6 to 10
    dpi = 600,
    bg = "white"
  )
}


# ============================================================
# 4.2 Communication heatmap by niche
# ============================================================

# Build the communication matrix: rows are ligand-receptor pairs, columns are niches
comm_matrix <- top5_comm %>%
  select(niche_name, pair_name, comm_score, sender, receiver) %>%
  mutate(comm_type = paste(sender, "->", receiver)) %>%
  pivot_wider(names_from = niche_name, values_from = comm_score, values_fill = 0) %>%
  arrange(comm_type, desc(rowSums(select(., -pair_name, -sender, -receiver, -comm_type))))

# Draw a heatmap for each communication type
for (i in 1:nrow(comm_types_df)) {
  sender_type <- comm_types_df$sender[i]
  receiver_type <- comm_types_df$receiver[i]
  plot_title <- comm_types_df$title[i]

  comm_subset <- comm_matrix %>%
    filter(sender == sender_type, receiver == receiver_type)

  if (nrow(comm_subset) == 0) {
    message("  ", plot_title, ": no data; skipping the heatmap")
    next
  }

  # Convert to matrix
  comm_mat <- as.matrix(comm_subset %>%
                          select(-pair_name, -sender, -receiver, -comm_type))
  rownames(comm_mat) <- comm_subset$pair_name

  # Prepare column annotations (niche color bar)
  col_anno <- data.frame(
    Niche = colnames(comm_mat),
    row.names = colnames(comm_mat)
  )

  col_anno_colors <- list(
    Niche = niche_color_map
  )

  filename_base <- gsub(" ", "_", tolower(plot_title))

  message("  Generating heatmap: ", plot_title)

  # PDF version
  pdf(out(paste0("05_heatmap_", filename_base, ".pdf")),
      width = 7,
      height = max(4, nrow(comm_mat) * 0.25))
  pheatmap(
    comm_mat,
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    annotation_col = col_anno,
    annotation_colors = col_anno_colors,
    color = colorRampPalette(c("white", "#FEE5D9", "#FCAE91", "#FB6A4A", "#CB181D"))(100),
    border_color = "grey60",
    cellwidth = 18,
    cellheight = 10,
    fontsize_row = 6.5,
    fontsize_col = 8,
    angle_col = 45,
    main = paste0(plot_title, " Communication"),
    fontsize = 9,
    treeheight_row = 20,
    treeheight_col = 0,
    legend = TRUE,
    annotation_legend = TRUE
  )
  dev.off()

  # PNG version
  png(out(paste0("05_heatmap_", filename_base, ".png")),
      width = 7, height = max(4, nrow(comm_mat) * 0.25),
      units = "in", res = 600, bg = "white")
  pheatmap(
    comm_mat,
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    annotation_col = col_anno,
    annotation_colors = col_anno_colors,
    color = colorRampPalette(c("white", "#FEE5D9", "#FCAE91", "#FB6A4A", "#CB181D"))(100),
    border_color = "grey60",
    cellwidth = 18,
    cellheight = 10,
    fontsize_row = 6.5,
    fontsize_col = 8,
    angle_col = 45,
    main = paste0(plot_title, " Communication"),
    fontsize = 9,
    treeheight_row = 20,
    treeheight_col = 0,
    legend = TRUE,
    annotation_legend = TRUE
  )
  dev.off()
}

# ============================================================
# 5. Distance between Mac and Tumor per niche
# ============================================================
message("\n========================================")
message("Compute spatial distance between Mac and Tumor by niche")
message("========================================\n")

mac_tumor_dist_list <- list()

for (niche_id in niches) {
  message("Processing niche ", niche_id, " (", map_niche_name(niche_id), ")...")

  # Extract cells of this niche
  niche_cells <- meta[meta$niche == niche_id, ]

  mac_cells <- niche_cells[niche_cells$celltype == CFG$mac_label, ]
  tumor_cells <- niche_cells[niche_cells$celltype == CFG$tumor_label, ]

  if (nrow(mac_cells) == 0 || nrow(tumor_cells) == 0) {
    message("  Niche ", niche_id, " has no Mac or Tumor cells, skipping")
    next
  }

  # compute nearest-neighbor distance
  tumor_xy <- as.matrix(tumor_cells[, c("x_um", "y_um")])
  mac_xy <- as.matrix(mac_cells[, c("x_um", "y_um")])

  closest <- RANN::nn2(data = tumor_xy, query = mac_xy, k = 1)

  mac_tumor_dist_list[[niche_id]] <- data.frame(
    niche = niche_id,
    niche_name = map_niche_name(niche_id),
    mac_cell_id = mac_cells$cell_id,
    sample_id = mac_cells$sample_id,
    nearest_tumor_id = tumor_cells$cell_id[closest$nn.idx[, 1]],
    distance_um = closest$nn.dists[, 1],
    stringsAsFactors = FALSE
  )
}

# Merge distance results from all niches
mac_tumor_dist <- bind_rows(mac_tumor_dist_list)

write_table(mac_tumor_dist, "06_mac_tumor_distance_by_niche.csv")

# Compute distance statistics for each niche
dist_summary <- mac_tumor_dist %>%
  group_by(niche, niche_name) %>%
  summarise(
    n_mac = n(),
    median_distance = median(distance_um),
    mean_distance = mean(distance_um),
    q25 = quantile(distance_um, 0.25),
    q75 = quantile(distance_um, 0.75),
    pct_within_50um = mean(distance_um <= 50) * 100,
    pct_within_100um = mean(distance_um <= 100) * 100,
    .groups = "drop"
  )

write_table(dist_summary, "07_mac_tumor_distance_summary_by_niche.csv")

# ============================================================
# 5.1 Draw the distance distribution plot
# ============================================================

# Violin plot + boxplot
p_dist_violin <- ggplot(mac_tumor_dist, aes(x = niche_name, y = distance_um, fill = niche_name)) +
  geom_violin(trim = FALSE, alpha = 0.7, color = "black", size = 0.5) +
  geom_boxplot(width = 0.15, outlier.size = 0.3, alpha = 0.9, color = "black", size = 0.5) +
  scale_fill_manual(values = niche_color_map, name = "Spatial Niche") +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.1))) +
  theme_classic(base_size = 10) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8, face = "bold", color = "black"),
    axis.text.y = element_text(size = 8, color = "black"),
    axis.title = element_text(size = 9, face = "bold"),
    axis.line = element_line(color = "black", size = 0.8),
    axis.ticks = element_line(color = "black", size = 0.5),
    plot.title = element_text(size = 11, face = "bold", hjust = 0.5),
    plot.background = element_rect(fill = "white", color = "black", size = 1),
    panel.background = element_rect(fill = "white"),
    plot.margin = margin(10, 10, 10, 10)
  ) +
  labs(
    title = "Mac-Tumor Distance by Niche",
    x = NULL,
    y = "Distance to Nearest Tumor Cell (μm)"
  )

ggsave(
  filename = out("08_mac_tumor_distance_violin.pdf"),
  plot = p_dist_violin,
  width = 6,
  height = 4,
  device = cairo_pdf
)

ggsave(
  filename = out("08_mac_tumor_distance_violin.png"),
  plot = p_dist_violin,
  width = 6,
  height = 4,
  dpi = 600,
  bg = "white"
)

# Cumulative distribution curve (excluding niches 0 and 1, too few macrophages)
mac_tumor_dist_filtered <- mac_tumor_dist %>%
  filter(!niche %in% c("0", "1"))

message("Plotting cumulative distribution curves (excluding niches 0 and 1)...")
message("  Raw data: ", nrow(mac_tumor_dist), " Mac cells")
message("  After filtering: ", nrow(mac_tumor_dist_filtered), " Mac cells")

p_dist_ecdf <- ggplot(mac_tumor_dist_filtered, aes(x = distance_um, color = niche_name)) +
  stat_ecdf(geom = "step", size = 1.2) +
  scale_color_manual(values = niche_color_map, name = "Spatial Niche") +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.02))) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.02))) +
  theme_classic(base_size = 10) +
  theme(
    legend.position = c(0.75, 0.35),
    legend.title = element_text(size = 9, face = "bold"),
    legend.text = element_text(size = 7),
    legend.key.size = unit(0.4, "cm"),
    legend.background = element_rect(fill = "white", color = "black", size = 0.5),
    axis.text = element_text(size = 8, color = "black"),
    axis.title = element_text(size = 9, face = "bold"),
    axis.line = element_line(color = "black", size = 0.8),
    axis.ticks = element_line(color = "black", size = 0.5),
    plot.title = element_text(size = 11, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 8, hjust = 0.5, color = "grey30"),
    plot.background = element_rect(fill = "white", color = "black", size = 1),
    panel.background = element_rect(fill = "white"),
    plot.margin = margin(10, 10, 10, 10)
  ) +
  labs(
    title = "Cumulative Distribution: Mac-Tumor Distance",
    subtitle = "(CN_NECC1 & CN_NECC2 excluded)",
    x = "Distance to Nearest Tumor Cell (μm)",
    y = "Cumulative Proportion"
  ) +
  coord_cartesian(xlim = c(0, quantile(mac_tumor_dist_filtered$distance_um, 0.99)))

ggsave(
  filename = out("09_mac_tumor_distance_ecdf.pdf"),
  plot = p_dist_ecdf,
  width = 6,
  height = 4.5,
  device = cairo_pdf
)

ggsave(
  filename = out("09_mac_tumor_distance_ecdf.png"),
  plot = p_dist_ecdf,
  width = 6,
  height = 4.5,
  dpi = 600,
  bg = "white"
)

# ============================================================
# 6. FindAllMarkers on Mac per niche
# ============================================================
message("\n========================================")
message("Run FindAllMarkers on Mac by niche")
message("========================================\n")

# Extract all Mac cells
mac_meta <- meta[meta$celltype == CFG$mac_label, ]

# Extract the Xenium counts of Mac cells
mac_counts <- counts[, mac_meta$cell_id, drop = FALSE]

# Create a Seurat object for FindAllMarkers
mac_obj <- CreateSeuratObject(
  counts = mac_counts,
  assay = "Xenium",
  meta.data = data.frame(
    niche = mac_meta$niche,
    niche_name = map_niche_name(mac_meta$niche),
    sample_id = mac_meta$sample_id,
    row.names = mac_meta$cell_id
  )
)

# Normalization
mac_obj <- NormalizeData(
  mac_obj,
  assay = "Xenium",
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = FALSE
)

# Set Idents to niche
Idents(mac_obj) <- "niche"

message("Running FindAllMarkers...")

# FindAllMarkers
mac_markers <- FindAllMarkers(
  object = mac_obj,
  assay = "Xenium",
  slot = "data",
  test.use = "wilcox",
  min.pct = CFG$min_pct,
  logfc.threshold = CFG$logfc_threshold,
  only.pos = TRUE,
  verbose = TRUE
)

# Add niche display names
mac_markers$niche_name <- map_niche_name(mac_markers$cluster)

write_table(mac_markers, "10_mac_findallmarkers_by_niche_all.csv")

message("FindAllMarkers complete: ", nrow(mac_markers), " differential genes in total")

# ============================================================
# 6.1 Select the top 10 genes per niche and draw the heatmap
# ============================================================

# Select the top 10 genes per niche (ordered by avg_log2FC)
top10_markers <- mac_markers %>%
  filter(p_val_adj < 0.05) %>%
  group_by(cluster, niche_name) %>%
  arrange(desc(avg_log2FC)) %>%
  slice_head(n = CFG$top_n_genes) %>%
  ungroup()

write_table(top10_markers, "11_mac_top10_markers_by_niche.csv")

message("Selected ", nrow(top10_markers), " top 10 genes per niche")

# Extract the expression matrix of the top 10 genes
top10_genes <- unique(top10_markers$gene)

# Compute mean expression per niche (log scale)
avg_expr <- AverageExpression(
  mac_obj,
  assays = "Xenium",
  features = top10_genes,
  group.by = "niche",
  slot = "data"
)

avg_expr_mat <- as.matrix(avg_expr$Xenium)

# Rename the columns to niche display names
colnames(avg_expr_mat) <- map_niche_name(colnames(avg_expr_mat))

# Scale expression values for the heatmap
scaled_expr <- t(scale(t(avg_expr_mat)))

# ============================================================
# 6.2 Draw the heatmap
# ============================================================

# Prepare row annotation (mark which niche each gene belongs to)
row_anno <- data.frame(
  Niche = top10_markers$niche_name[match(rownames(scaled_expr), top10_markers$gene)],
  row.names = rownames(scaled_expr)
)

# Use a custom niche colour scheme
anno_colors <- list(
  Niche = niche_color_map
)

# Plot the heatmap - PDF version
pdf(out("12_mac_top10_markers_heatmap.pdf"), width = 6.5, height = 9)
pheatmap(
  scaled_expr,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  show_rownames = TRUE,
  show_colnames = TRUE,
  annotation_row = row_anno,
  annotation_colors = anno_colors,
  color = colorRampPalette(c("#313695", "#4575B4", "#ABD9E9", "#FFFFBF", "#FDAE61", "#F46D43", "#A50026"))(100),
  main = "Mac Markers by Niche",
  fontsize_row = 6.5,
  fontsize_col = 7.5,
  angle_col = 45,
  cellwidth = 16,
  cellheight = 7,
  border_color = "grey50",
  fontsize = 9,
  treeheight_row = 25,
  treeheight_col = 0
)
dev.off()

# PNG version
png(out("12_mac_top10_markers_heatmap.png"), width = 6.5, height = 9, units = "in", res = 600, bg = "white")
pheatmap(
  scaled_expr,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  show_rownames = TRUE,
  show_colnames = TRUE,
  annotation_row = row_anno,
  annotation_colors = anno_colors,
  color = colorRampPalette(c("#313695", "#4575B4", "#ABD9E9", "#FFFFBF", "#FDAE61", "#F46D43", "#A50026"))(100),
  main = "Mac Markers by Niche",
  fontsize_row = 6.5,
  fontsize_col = 7.5,
  angle_col = 45,
  cellwidth = 16,
  cellheight = 7,
  border_color = "grey50",
  fontsize = 9,
  treeheight_row = 25,
  treeheight_col = 0
)
dev.off()

# ============================================================
# 7. Analyze cell-cell communication within each niche
# ============================================================
message("\n========================================")
message("Analyze cell-cell communication within each niche")
message("========================================\n")

# Define a broader ligand-receptor database (covering communication between many cell types)
lr_database <- data.frame(
  sender_type = c(
    # Tumor as sender
    rep("SCNECC", 20),
    # Mac as sender
    rep("Mac", 20),
    # T cell as sender
    rep("T cell", 15),
    # CAF as sender
    rep("CAF", 10),
    # Endothelial cells as sender
    rep("Endothelial cells", 8)
  ),
  ligand = c(
    # Tumor
    "CD274", "PDCD1LG2", "CXCL12", "CCL2", "IL6", "IL10", "TGFB1",
    "VEGFA", "FN1", "SPP1", "CSF1", "CSF2", "NECTIN2", "PVR",
    "FAS", "FASLG", "TNFSF10", "CD80", "CD86", "CD47",
    # Mac
    "TNF", "IL1B", "IL6", "IL10", "IL12A", "IL15", "IL18",
    "CXCL9", "CXCL10", "CXCL11", "CCL2", "CCL3", "CCL4", "CCL5",
    "CD274", "CD80", "CD86", "TGFB1", "VEGFA", "SPP1",
    # T cell
    "IFNG", "TNF", "IL2", "FASLG", "GZMB", "PRF1",
    "CCL3", "CCL4", "CCL5", "XCL1", "XCL2",
    "CD40LG", "LTA", "LTB", "CSF2",
    # CAF
    "CXCL12", "IL6", "TGFB1", "VEGFA", "FN1", "COL1A1",
    "PDGFA", "PDGFB", "HGF", "IGF1",
    # Endothelial
    "SELE", "VCAM1", "ICAM1", "PECAM1", "VEGFA", "VEGFC",
    "EDN1", "NOS3"
  ),
  receiver_type = c(
    # Tumor -> ...
    "T cell", "T cell", "T cell", "Mac", "Mac", "Mac", "Mac",
    "Endothelial cells", "Mac", "Mac", "Mac", "Mac", "T cell", "T cell",
    "T cell", "T cell", "T cell", "T cell", "T cell", "Mac",
    # Mac -> ...
    "SCNECC", "SCNECC", "SCNECC", "SCNECC", "T cell", "T cell", "T cell",
    "T cell", "T cell", "T cell", "SCNECC", "T cell", "T cell", "T cell",
    "T cell", "T cell", "T cell", "SCNECC", "SCNECC", "SCNECC",
    # T cell -> ...
    "SCNECC", "SCNECC", "T cell", "SCNECC", "SCNECC", "SCNECC",
    "Mac", "Mac", "Mac", "Mac", "Mac",
    "Mac", "SCNECC", "SCNECC", "Mac",
    # CAF -> ...
    "SCNECC", "SCNECC", "SCNECC", "SCNECC", "SCNECC", "SCNECC",
    "SCNECC", "SCNECC", "SCNECC", "SCNECC",
    # Endothelial -> ...
    "T cell", "T cell", "T cell", "T cell", "SCNECC", "SCNECC",
    "SCNECC", "SCNECC"
  ),
  receptor = c(
    # Tumor -> ...
    "PDCD1", "PDCD1", "CXCR4", "CCR2", "IL6R", "IL10RA", "TGFBR2",
    "FLT1", "ITGAV", "CD44", "CSF1R", "CSF2RA", "TIGIT", "TIGIT",
    "FAS", "FAS", "TNFRSF10B", "CD28", "CD28", "SIRPA",
    # Mac -> ...
    "TNFRSF1A", "IL1R1", "IL6R", "IL10RA", "IL12RB1", "IL15RA", "IL18R1",
    "CXCR3", "CXCR3", "CXCR3", "CCR2", "CCR1", "CCR5", "CCR5",
    "PDCD1", "CD28", "CD28", "TGFBR2", "FLT1", "CD44",
    # T cell -> ...
    "IFNGR1", "TNFRSF1A", "IL2RA", "FAS", "CD95", "CD95",
    "CCR1", "CCR5", "CCR5", "XCR1", "XCR1",
    "CD40", "TNFRSF1A", "TNFRSF1A", "CSF2RA",
    # CAF -> ...
    "CXCR4", "IL6R", "TGFBR2", "FLT1", "ITGAV", "DDR1",
    "PDGFRA", "PDGFRB", "MET", "IGF1R",
    # Endothelial -> ...
    "SELL", "ITGA4", "ITGAL", "CD99", "FLT1", "FLT4",
    "EDNRA", "NOS3"
  ),
  stringsAsFactors = FALSE
)

lr_database$pair_name <- paste(lr_database$ligand, lr_database$receptor, sep = "_")

# Check panel coverage
lr_database$ligand_in_panel <- lr_database$ligand %in% rownames(counts)
lr_database$receptor_in_panel <- lr_database$receptor %in% rownames(counts)
lr_database$both_in_panel <- lr_database$ligand_in_panel & lr_database$receptor_in_panel

# Keep only ligand-receptor pairs present in both panels
lr_db_valid <- lr_database[lr_database$both_in_panel, ]

message("Ligand-receptor database:")
message("  Total ligand-receptor pairs: ", nrow(lr_database))
message("  Ligand-receptor pairs covered by the panel: ", nrow(lr_db_valid))

write_table(lr_database, "13_ligand_receptor_database_coverage.csv")

# Store the intra-niche communication results for each niche
niche_internal_comm_list <- list()

for (niche_id in niches) {
  message("\nAnalyzing internal communication of niche ", niche_id, " (", map_niche_name(niche_id), ")...")

  # Extract all cells in this niche
  niche_cells <- meta[meta$niche == niche_id, ]

  # Count which cell types are present in this niche
  celltype_counts <- table(niche_cells$celltype)
  celltypes_in_niche <- names(celltype_counts[celltype_counts >= CFG$min_cells_per_niche])
  message("  Cell types: ", paste(names(celltype_counts), "=", celltype_counts, collapse = ", "))

  if (length(celltypes_in_niche) < 2) {
    message("  Fewer than 2 cell types, skipping intra-niche communication analysis")
    next
  }

  # compute communication between all possible cell type pairs within this niche
  comm_results <- list()

  for (i in seq_len(nrow(lr_db_valid))) {
    lr_pair <- lr_db_valid[i, ]

    # check that both the sender and receiver cell types are in this niche
    if (!(lr_pair$sender_type %in% celltypes_in_niche) ||
        !(lr_pair$receiver_type %in% celltypes_in_niche)) {
      next
    }

    # extract the sender and receiver cells
    sender_cells <- niche_cells[niche_cells$celltype == lr_pair$sender_type, ]
    receiver_cells <- niche_cells[niche_cells$celltype == lr_pair$receiver_type, ]

    if (nrow(sender_cells) == 0 || nrow(receiver_cells) == 0) next

    # extract ligand and receptor expression
    ligand_expr <- counts[lr_pair$ligand, sender_cells$cell_id, drop = FALSE]
    receptor_expr <- counts[lr_pair$receptor, receiver_cells$cell_id, drop = FALSE]

    # compute the positive expression rate
    n_sender_positive <- sum(ligand_expr > 0)
    n_receiver_positive <- sum(receptor_expr > 0)

    pct_sender_positive <- n_sender_positive / nrow(sender_cells) * 100
    pct_receiver_positive <- n_receiver_positive / nrow(receiver_cells) * 100

    # compute the communication score
    comm_score <- (pct_sender_positive / 100) * (pct_receiver_positive / 100)

    # keep only communication with some expression (at least 10% of cells)
    if (pct_sender_positive >= CFG$min_expr_pct || pct_receiver_positive >= CFG$min_expr_pct) {
      comm_results[[lr_pair$pair_name]] <- data.frame(
        niche = niche_id,
        niche_name = map_niche_name(niche_id),
        sender_type = lr_pair$sender_type,
        receiver_type = lr_pair$receiver_type,
        ligand = lr_pair$ligand,
        receptor = lr_pair$receptor,
        pair_name = lr_pair$pair_name,
        n_sender = nrow(sender_cells),
        n_receiver = nrow(receiver_cells),
        n_sender_positive = n_sender_positive,
        n_receiver_positive = n_receiver_positive,
        pct_sender_positive = pct_sender_positive,
        pct_receiver_positive = pct_receiver_positive,
        comm_score = comm_score,
        stringsAsFactors = FALSE
      )
    }
  }

  if (length(comm_results) > 0) {
    niche_comm <- bind_rows(comm_results)
    niche_internal_comm_list[[niche_id]] <- niche_comm

    message("  Found ", nrow(niche_comm), " valid communication pairs")
  } else {
    message("  No valid communication pairs found")
  }
}

# Merge intra-niche communication results from all niches
if (length(niche_internal_comm_list) > 0) {
  all_internal_comm <- bind_rows(niche_internal_comm_list)

  write_table(all_internal_comm, "14_niche_internal_communication_all.csv")

  # Generate a Top5 communication pair summary for each niche
  sink(out("15_niche_internal_communication_summary.txt"))
  cat("========================================\n")
  cat("Top5 cell-cell communication within each niche\n")
  cat("========================================\n\n")

  for (niche_id in names(niche_internal_comm_list)) {
    niche_comm <- niche_internal_comm_list[[niche_id]]

    cat("----------------------------------------\n")
    cat("Niche ", niche_id, " (", map_niche_name(niche_id), ")\n", sep = "")
    cat("----------------------------------------\n\n")

    # cell type composition of this niche
    niche_cells <- meta[meta$niche == niche_id, ]
    celltype_counts <- table(niche_cells$celltype)

    cat("Cell type composition:\n")
    for (ct in names(celltype_counts)) {
      cat(sprintf("  %s: %d cells (%.1f%%)\n",
                  ct,
                  celltype_counts[ct],
                  celltype_counts[ct] / sum(celltype_counts) * 100))
    }
    cat("\n")

    # sort by communication score and take the top 5
    top5 <- niche_comm %>%
      arrange(desc(comm_score)) %>%
      slice_head(n = 5)

    cat("Top5 cell-cell communication:\n")
    for (i in 1:nrow(top5)) {
      row <- top5[i, ]
      cat(sprintf(
        "%d. %s -> %s: %s-%s\n",
        i,
        row$sender_type,
        row$receiver_type,
        row$ligand,
        row$receptor
      ))
      cat(sprintf(
        "   Communication score: %.3f | %s expression rate: %.1f%% | %s expression rate: %.1f%%\n",
        row$comm_score,
        row$sender_type,
        row$pct_sender_positive,
        row$receiver_type,
        row$pct_receiver_positive
      ))
    }
    cat("\n")

    # summarize communication by cell type pair
    cell_pair_summary <- niche_comm %>%
      mutate(cell_pair = paste(sender_type, "->", receiver_type)) %>%
      group_by(cell_pair) %>%
      summarise(
        n_pairs = n(),
        mean_comm_score = mean(comm_score),
        .groups = "drop"
      ) %>%
      arrange(desc(mean_comm_score))

    cat("Communication strength by cell type pair:\n")
    for (i in 1:nrow(cell_pair_summary)) {
      row <- cell_pair_summary[i, ]
      cat(sprintf(
        "  %s: %d pairs, mean communication score = %.3f\n",
        row$cell_pair,
        row$n_pairs,
        row$mean_comm_score
      ))
    }
    cat("\n\n")
  }

  sink()

  # Generate a separate detailed CSV file for each niche
  for (niche_id in names(niche_internal_comm_list)) {
    niche_comm <- niche_internal_comm_list[[niche_id]]

    # sort by communication score, descending
    niche_comm <- niche_comm %>% arrange(desc(comm_score))

    write_table(niche_comm,
                paste0("14_niche_", niche_id, "_",
                       gsub("[^A-Za-z0-9]", "_", map_niche_name(niche_id)),
                       "_internal_communication_detail.csv"))
  }

  message("\n========================================")
  message("Niche internal communication analysis complete!")
  message("========================================")
  message("Generated files:")
  message("  - 13_ligand_receptor_database_coverage.csv: ligand-receptor database")
  message("  - 14_niche_internal_communication_all.csv: internal communication of all niches")
  message("  - 14_niche_X_*_internal_communication_detail.csv: detailed communication per niche")
  message("  - 15_niche_internal_communication_summary.txt: Top5 communication summary")
  message("========================================\n")

} else {
  message("No internal communication found in any niche")
}

# ============================================================
# 8. Generate the analysis report
# ============================================================
message("\n========================================")
message("Generate analysis report")
message("========================================\n")

report <- list(
  parameters = CFG,
  summary = list(
    total_cells = nrow(meta),
    n_niches = length(unique(meta$niche)),
    n_samples = length(unique(meta$sample_id)),
    n_mac_cells = sum(meta$celltype == CFG$mac_label),
    n_tumor_cells = sum(meta$celltype == CFG$tumor_label),
    n_t_cells = sum(meta$celltype == CFG$t_label),
    n_lr_pairs_tested = nrow(lr_pairs_valid),
    n_top5_communications = nrow(top5_comm),
    n_mac_with_distance = nrow(mac_tumor_dist),
    n_markers_found = nrow(mac_markers),
    n_top10_markers = nrow(top10_markers)
  ),
  niche_summary = dist_summary
)

saveRDS(report, out("16_analysis_report.rds"))

# Generate a text report
sink(out("17_analysis_summary.txt"))
cat("========================================\n")
cat("Niche-based macrophage analysis report\n")
cat("========================================\n\n")

cat("Analysis parameters:\n")
cat("  Input file: ", CFG$input_file, "\n")
cat("  Output directory: ", CFG$output_dir, "\n")
cat("  Tumor cell label: ", CFG$tumor_label, "\n")
cat("  Mac cell label: ", CFG$mac_label, "\n")
cat("  T cell label: ", CFG$t_label, "\n\n")

cat("Data overview:\n")
cat("  Total cells: ", report$summary$total_cells, "\n")
cat("  Number of niches: ", report$summary$n_niches, "\n")
cat("  Number of samples: ", report$summary$n_samples, "\n")
cat("  Mac cell count: ", report$summary$n_mac_cells, "\n")
cat("  Tumor cell count: ", report$summary$n_tumor_cells, "\n")
cat("  T cell count: ", report$summary$n_t_cells, "\n\n")

cat("Communication analysis:\n")
cat("  Ligand-receptor pairs tested: ", report$summary$n_lr_pairs_tested, "\n")
cat("  Number of Top5 communicating pairs: ", report$summary$n_top5_communications, "\n\n")

cat("Distance analysis:\n")
cat("  Mac cells with computed distance: ", report$summary$n_mac_with_distance, "\n\n")

cat("FindAllMarkers:\n")
cat("  Differentially expressed genes found: ", report$summary$n_markers_found, "\n")
cat("  Number of Top10 markers: ", report$summary$n_top10_markers, "\n\n")

cat("Mac-Tumor distance statistics per niche:\n")
print(dist_summary)

sink()

message("\n========================================")
message("Analysis complete!")
message("========================================")
message("Results saved to: ", normalizePath(CFG$output_dir))
message("\nMain output files:")
message("  - 02_niche_communication_all_pairs.csv: all communication pairs")
message("  - 03_top5_communication_per_niche.csv: Top5 communication pairs")
message("  - 04_river_plot_*.pdf: alluvial plots")
message("  - 05_heatmap_*.pdf: communication heatmaps")
message("  - 06_mac_tumor_distance_by_niche.csv: distance data")
message("  - 08-09_*.pdf: distance distribution plots")
message("  - 10_mac_findallmarkers_by_niche_all.csv: FindAllMarkers results")
message("  - 12_mac_top10_markers_heatmap.pdf: Top10 gene heatmap")
message("  - 14_niche_internal_communication_all.csv: details of within-niche communication")
message("  - 15_niche_internal_communication_summary.txt: summary of within-niche communication")
message("  - 17_analysis_summary.txt: analysis summary")
message("========================================\n")

message("Script finished!")

