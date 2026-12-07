## BANKSY niche analysis - cross-sample integration, fixed version ##############
library(Seurat)
library(SeuratObject)
library(SeuratWrappers)
library(Banksy)
library(ggplot2)

# ============================================================
# Parameters to adjust as needed
# ============================================================
PARAMS <- list(
  # Input files
  object_file = "subtype_new_combined.rds",
  coords_file = "Xenium_cell_centroids_for_BANKSY.rds",
  output_dir = "BANKSY_results_cross_sample",

  # ⭐⭐⭐ key modification 1: integration strategy selection ⭐⭐⭐
  # "joint"   - compute spatial features jointly across all samples (recommended, most direct)
  # "harmony" - per-sample computation, then Harmony integration (recommended, most robust)
  # "none"    - keep as is, per-sample niches (not recommended)
  integration_strategy = "harmony",

  # BANKSY parameters
  lambda = 0.5,
  k_geom = 10,
  npcs = 50,
  n_hvg = 2000,
  resolution = 0.15,
  knn_k = 50,
  umap_neighbors = 30,
  umap_min_dist = 0.3,

  # Harmony parameters (only used when integration_strategy="harmony")
  harmony_theta = 2,      # integration strength: 1 (weak) - 4 (strong)
  harmony_lambda = 1,
  harmony_npcs = 30,

  # Metadata fields
  sample_col = "sample_id",
  celltype_col = "subtype_merged",

  # output image parameters
  point_size = 0.12
)

set.seed(42)
dir.create(PARAMS$output_dir, showWarnings = FALSE, recursive = TRUE)


# 1. Read the object and coordinates (as in the original code)=================

if (exists("subtype_new_combined")) {
  banksy_obj <- subtype_new_combined
} else {
  if (!file.exists(PARAMS$object_file)) {
    stop("Seurat object file not found: ", PARAMS$object_file)
  }
  banksy_obj <- readRDS(PARAMS$object_file)
}

if (!file.exists(PARAMS$coords_file)) {
  stop("Coordinate file not found: ", PARAMS$coords_file)
}

coords <- readRDS(PARAMS$coords_file)

if (!all(c("spatial_x", "spatial_y") %in% colnames(coords))) {
  stop("The coordinate file must contain the spatial_x and spatial_y columns.")
}

if (is.null(rownames(coords))) {
  stop("The coordinate file has no cell name row names, cannot match to the Seurat object.")
}

missing_coords <- setdiff(colnames(banksy_obj), rownames(coords))
if (length(missing_coords) > 0) {
  stop("There are ", length(missing_coords), " Seurat cells without matching coordinates")
}


message("Number of cells: ", ncol(banksy_obj))
message("Samples: ", paste(unique(banksy_obj[[PARAMS$sample_col]][, 1]), collapse = ", "))


# 2. Prepare the Xenium expression data (as in the original code)====================

if (!"Xenium" %in% Assays(banksy_obj)) {
  stop("No Xenium assay in the object.")
}

DefaultAssay(banksy_obj) <- "Xenium"

banksy_obj <- JoinLayers(banksy_obj, assay = "Xenium")

xenium_layers <- Layers(banksy_obj[["Xenium"]])
if (!"counts" %in% xenium_layers) {
  stop("No counts layer in the Xenium assay after JoinLayers.")
}

banksy_obj <- NormalizeData(
  banksy_obj,
  assay = "Xenium",
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = FALSE
)

# Select highly variable genes
banksy_features <- character(0)

if ("integrated" %in% Assays(banksy_obj)) {
  banksy_features <- VariableFeatures(banksy_obj[["integrated"]])
}

banksy_features <- intersect(banksy_features, rownames(banksy_obj[["Xenium"]]))

if (length(banksy_features) < 500) {
  message("Fewer than 500 integration features, reselecting highly variable genes on the Xenium assay.")

  banksy_obj <- FindVariableFeatures(
    banksy_obj,
    assay = "Xenium",
    selection.method = "vst",
    nfeatures = min(PARAMS$n_hvg, nrow(banksy_obj[["Xenium"]])),
    verbose = FALSE
  )

  banksy_features <- VariableFeatures(banksy_obj[["Xenium"]])
}

banksy_features <- unique(banksy_features)

if (length(banksy_features) < 100) {
  stop("Fewer than 100 genes are available for BANKSY, please check the Xenium assay and feature genes.")
}

message("Number of genes used by BANKSY: ", length(banksy_features))

# ============================================================
# 3. ⭐⭐⭐ Key change: adjust RunBanksy parameters to the integration strategy ⭐⭐⭐
# ============================================================
DefaultAssay(banksy_obj) <- "Xenium"

xenium_genes <- rownames(LayerData(banksy_obj, assay = "Xenium", layer = "data"))
banksy_features <- intersect(banksy_features, xenium_genes)

if (length(banksy_features) == 0) {
  stop("banksy_features has no genes in common with the Xenium data layer.")
}

VariableFeatures(banksy_obj[["Xenium"]]) <- banksy_features

message("\n========================================")
message("Integration strategy: ", PARAMS$integration_strategy)
message("========================================\n")

# ⭐⭐⭐ Reason for change: group and split.scale in the original code made each sample computed separately
if (PARAMS$integration_strategy == "joint") {
  # Strategy 1: joint mode - compute spatial features across all samples
  message("Using joint mode: spatial neighborhood features computed jointly across all samples")
  message("  → group = NULL (no grouping by sample)")
  message("  → split.scale = FALSE (no independent scaling)\n")

  banksy_obj <- SeuratWrappers::RunBanksy(
    banksy_obj,
    assay = "Xenium",
    slot = "data",
    features = "variable",
    lambda = PARAMS$lambda,
    k_geom = PARAMS$k_geom,
    use_agf = FALSE,
    dimx = "spatial_x",
    dimy = "spatial_y",
    group = NULL,              # ⭐ change 1: NULL instead of sample_col
    split.scale = FALSE,        # ⭐ modification 2: FALSE instead of TRUE
    assay_name = "BANKSY",
    verbose = TRUE
  )

} else {
  # Strategy 2/3: keep samples grouped (for later Harmony integration or to stay independent)
  message("Using grouped mode: spatial features computed independently for each sample")
  message("  → group = sample_id (grouped by sample)")
  message("  → split.scale = TRUE (independent scaling)")

  if (PARAMS$integration_strategy == "harmony") {
    message("  → Harmony will be used for cross-sample integration\n")
  } else {
    message("  → keep samples independent (original approach)\n")
  }

  banksy_obj <- SeuratWrappers::RunBanksy(
    banksy_obj,
    assay = "Xenium",
    slot = "data",
    features = "variable",
    lambda = PARAMS$lambda,
    k_geom = PARAMS$k_geom,
    use_agf = FALSE,
    dimx = "spatial_x",
    dimy = "spatial_y",
    group = PARAMS$sample_col,  # keep as is
    split.scale = TRUE,          # keep as is
    assay_name = "BANKSY",
    verbose = TRUE
  )
}

# ============================================================
# 4. UMAP, neighbor graph and niche clustering
# ============================================================
# PCA dimensionality reduction
banksy_obj <- RunPCA(
  banksy_obj,
  assay = "BANKSY",
  features = rownames(banksy_obj[["BANKSY"]]),
  npcs = PARAMS$npcs,
  reduction.name = "pca.banksy",
  reduction.key = "BANKYSPC_",
  verbose = TRUE
)

# ⭐⭐⭐ Change 3: add a Harmony batch correction step
if (PARAMS$integration_strategy == "harmony") {
  message("\n========================================")
  message("Running Harmony batch correction")
  message("========================================\n")

  # Install the harmony package first: install.packages("harmony")
  if (!requireNamespace("harmony", quietly = TRUE)) {
    stop("The harmony package is required: install.packages('harmony')")
  }

  library(harmony)

  # check the actual number of PCA dimensions
  pca_dims <- ncol(banksy_obj[["pca.banksy"]])
  harmony_dims_use <- min(PARAMS$harmony_npcs, pca_dims)

  message("Number of PCA dimensions: ", pca_dims)
  message("Number of dimensions used by Harmony: ", harmony_dims_use)

  banksy_obj <- RunHarmony(
    banksy_obj,
    group.by.vars = PARAMS$sample_col,
    reduction = "pca.banksy",
    dims.use = 1:harmony_dims_use,  # ⭐ fix: use the dimensions actually available
    theta = PARAMS$harmony_theta,
    lambda = PARAMS$harmony_lambda,
    plot_convergence = FALSE,
    reduction.save = "harmony.banksy",
    verbose = TRUE
  )

  # use the Harmony-corrected embedding
  reduction_for_downstream <- "harmony.banksy"
  message("Clustering and UMAP will use the Harmony-corrected embedding\n")

} else {
  # use the original BANKSY PCA
  reduction_for_downstream <- "pca.banksy"
  message("Clustering and UMAP will use the original BANKSY PCA\n")
}

# UMAP visualization
# Check the number of dimensions actually available
available_dims <- ncol(banksy_obj[[reduction_for_downstream]])
use_dims <- min(PARAMS$npcs, available_dims)

message("Available dimensions: ", available_dims)
message("Dimensions used: ", use_dims)

banksy_obj <- RunUMAP(
  banksy_obj,
  reduction = reduction_for_downstream,  # ⭐ change 4: use the integrated reduction
  dims = 1:use_dims,  # ⭐ fix: use the actual number of available dimensions
  reduction.name = "umap.banksy",
  reduction.key = "BANKSYUMAP_",
  n.neighbors = PARAMS$umap_neighbors,
  min.dist = PARAMS$umap_min_dist,
  seed.use = 42,
  verbose = TRUE
)

# Build the neighbor graph
# Check the number of dimensions actually available
available_dims_neighbor <- ncol(banksy_obj[[reduction_for_downstream]])
use_dims_neighbor <- min(PARAMS$npcs, available_dims_neighbor)

message("Number of dimensions used by FindNeighbors: ", use_dims_neighbor)

banksy_obj <- FindNeighbors(
  banksy_obj,
  reduction = reduction_for_downstream,  # ⭐ change 5: use the integrated reduction
  dims = 1:use_dims_neighbor,  # ⭐ fix: use the actual number of available dimensions
  k.param = PARAMS$knn_k,
  graph.name = c("BANKSY_nn", "BANKSY_snn"),
  verbose = FALSE
)

# Leiden clustering
cluster_col <- paste0("banksy_niche_res", PARAMS$resolution)

banksy_obj <- FindClusters(
  banksy_obj,
  graph.name = "BANKSY_snn",
  resolution = PARAMS$resolution,
  cluster.name = cluster_col,
  random.seed = 42,
  verbose = TRUE
)

banksy_obj$banksy_niche <- as.character(banksy_obj[[cluster_col, drop = TRUE]])

# ⭐⭐⭐ Change 6: add cross-sample statistical analysis
message("\n========================================")
message("BANKSY niche clustering results")
message("========================================")
message("Number of niches: ", length(unique(banksy_obj$banksy_niche)))
print(table(banksy_obj$banksy_niche))

# Check the cross-sample distribution
message("\nNiche distribution per sample:")
niche_sample_table <- table(
  Sample = banksy_obj[[PARAMS$sample_col, drop = TRUE]],
  Niche = banksy_obj$banksy_niche
)
print(niche_sample_table)

# Compute cross-sample coverage for each niche
message("\n⭐ Sample coverage per niche:")
n_samples <- length(unique(banksy_obj[[PARAMS$sample_col, drop = TRUE]]))
cross_sample_count <- 0

for (niche in sort(unique(banksy_obj$banksy_niche))) {
  n_samples_with_niche <- sum(niche_sample_table[, niche] > 0)
  total_cells_in_niche <- sum(niche_sample_table[, niche])
  is_cross_sample <- n_samples_with_niche > 1

  if (is_cross_sample) cross_sample_count <- cross_sample_count + 1

  message(sprintf(
    "  Niche %s: present in %d/%d samples (%s), %d cells in total",
    niche,
    n_samples_with_niche,
    n_samples,
    ifelse(is_cross_sample, "✓ cross-sample", "✗ single-sample"),
    total_cells_in_niche
  ))
}

message(sprintf(
  "\nSummary: %d/%d niches are cross-sample (%.1f%%)",
  cross_sample_count,
  length(unique(banksy_obj$banksy_niche)),
  cross_sample_count / length(unique(banksy_obj$banksy_niche)) * 100
))

# ============================================================
# 5. UMAP plot
# ============================================================
# Color by niche
p_umap <- DimPlot(
  banksy_obj,
  reduction = "umap.banksy",
  group.by = "banksy_niche",
  label = TRUE,
  repel = TRUE,
  raster = TRUE
) +
  ggtitle(
    paste0(
      "BANKSY Niches"
    )
  )

# Save the UMAP without legend as TIFF
p_umap_no_legend <- p_umap + NoLegend()
ggsave(
  filename = file.path(PARAMS$output_dir, "BANKSY_niche_UMAP.tiff"),
  plot = p_umap_no_legend,
  width = 10,
  height = 8,
  dpi = 600,
  device = "tiff",
  compression = "lzw"
)

# Extract the legend and save it as PDF
if (!requireNamespace("cowplot", quietly = TRUE)) {
  message("Warning: the cowplot package is required to extract the legend")
  message("Please run: install.packages('cowplot')")
} else {
  library(cowplot)
  umap_legend <- get_legend(p_umap)
  ggsave(
    filename = file.path(PARAMS$output_dir, "BANKSY_niche_UMAP_legend.pdf"),
    plot = umap_legend,
    width = 2,
    height = 3
  )
}

# ⭐ New: color by sample to check that the batch effect is removed
p_umap_by_sample <- DimPlot(
  banksy_obj,
  reduction = "umap.banksy",
  group.by = PARAMS$sample_col,
  raster = TRUE
) +
  ggtitle("UMAP by Sample (checking batch effects)")

# Save the UMAP without legend as TIFF
p_umap_by_sample_no_legend <- p_umap_by_sample + NoLegend()
ggsave(
  filename = file.path(PARAMS$output_dir, "BANKSY_UMAP_by_sample.tiff"),
  plot = p_umap_by_sample_no_legend,
  width = 10,
  height = 8,
  dpi = 600,
  device = "tiff",
  compression = "lzw"
)

# Extract the legend and save it as PDF
if (!requireNamespace("cowplot", quietly = TRUE)) {
  message("Warning: the cowplot package is required to extract the legend")
} else {
  umap_sample_legend <- get_legend(p_umap_by_sample)
  ggsave(
    filename = file.path(PARAMS$output_dir, "BANKSY_UMAP_by_sample_legend.pdf"),
    plot = umap_sample_legend,
    width = 2,
    height = 3
  )
}

# Facet by sample to inspect niches
p_umap_sample <- DimPlot(
  banksy_obj,
  reduction = "umap.banksy",
  group.by = "banksy_niche",
  split.by = PARAMS$sample_col,
  raster = TRUE,
  ncol = 2
)

# Save the UMAP without legend as TIFF
p_umap_sample_no_legend <- p_umap_sample + NoLegend()
ggsave(
  filename = file.path(PARAMS$output_dir, "BANKSY_niche_UMAP_by_sample.tiff"),
  plot = p_umap_sample_no_legend,
  width = 16,
  height = 12,
  dpi = 600,
  device = "tiff",
  compression = "lzw"
)

# Extract the legend and save it as PDF
if (!requireNamespace("cowplot", quietly = TRUE)) {
  message("Warning: the cowplot package is required to extract the legend")
} else {
  umap_niche_sample_legend <- get_legend(p_umap_sample)
  ggsave(
    filename = file.path(PARAMS$output_dir, "BANKSY_niche_UMAP_by_sample_legend.pdf"),
    plot = umap_niche_sample_legend,
    width = 2,
    height = 3
  )
}

# ============================================================
# 6. Plot the niche distribution in tissue space per sample
# ============================================================
meta <- banksy_obj[[]]
sample_ids <- unique(as.character(meta[[PARAMS$sample_col]]))

for (sample_id in sample_ids) {
  sample_meta <- meta[
    as.character(meta[[PARAMS$sample_col]]) == sample_id,
    ,
    drop = FALSE
  ]

  p_spatial <- ggplot(
    sample_meta,
    aes(x = spatial_x, y = spatial_y, color = banksy_niche)
  ) +
    geom_point(size = PARAMS$point_size, alpha = 0.8) +
    coord_fixed() +
    scale_y_reverse() +
    theme_void() +
    theme(legend.position = "none")

  ggsave(
    filename = file.path(
      PARAMS$output_dir,
      paste0("BANKSY_spatial_", sample_id, ".tiff")
    ),
    plot = p_spatial,
    width = 10,
    height = 8,
    dpi = 600,
    device = "tiff"
  )
}

# ============================================================
# 7. Cell type composition of each niche
# ============================================================
banksy_obj$celltype_for_niche <- as.character(
  banksy_obj[[PARAMS$celltype_col, drop = TRUE]]
)

niche_celltype_counts <- table(
  Niche = banksy_obj$banksy_niche,
  CellType = banksy_obj$celltype_for_niche
)

niche_celltype_proportions <- prop.table(niche_celltype_counts, margin = 1)

write.csv(
  as.data.frame.matrix(niche_celltype_counts),
  file = file.path(PARAMS$output_dir, "BANKSY_niche_celltype_counts.csv")
)

write.csv(
  as.data.frame.matrix(niche_celltype_proportions),
  file = file.path(PARAMS$output_dir, "BANKSY_niche_celltype_proportions.csv")
)

# ⭐ New: save cross-sample distribution statistics
write.csv(
  as.data.frame.matrix(niche_sample_table),
  file = file.path(PARAMS$output_dir, "BANKSY_niche_sample_distribution.csv")
)

message("\nNiche cell-type composition (top 3 major types shown):")
for (niche in sort(unique(banksy_obj$banksy_niche))) {
  top3 <- sort(niche_celltype_proportions[niche, ], decreasing = TRUE)[1:min(3, ncol(niche_celltype_proportions))]
  message(sprintf(
    "  Niche %s: %s",
    niche,
    paste(names(top3), sprintf("%.1f%%", top3 * 100), sep = "=", collapse = ", ")
  ))
}

# ============================================================
# 8. Pie chart of cell type proportions for each niche
# ============================================================
message("\n========================================")
message("Generating cell-type proportion pie charts for each niche")
message("========================================\n")

# Create the pie chart output directory
pie_chart_dir <- file.path(PARAMS$output_dir, "niche_celltype_pie_charts")
dir.create(pie_chart_dir, recursive = TRUE, showWarnings = FALSE)

# Define cell type colors - using the specified color scheme
colors_dark <- c(
  "#6E568C",  # muted violet
  "#B53E2B",  # brick red
  "#408444",  # forest green
  "#E7BA52",  # muted gold
  "#5D90BA",  # steel blue
  "#223D6C",  # deep navy blue
  "#C06C84",  # dusty rose
  '#c4612f',  # orange
  "#4F6D7A",  # blue gray
  "#6B705C"   # olive gray
)

celltype_names <- c(
  "SCNECC", "Mac", "B/Plasma cells", "Endothelial cells",
  "CAF", "T cell", "Mast cells", "SCC",
  "DC", "CEBPB_Mono"
)

celltype_colors_viz <- setNames(colors_dark, celltype_names)

# Get all unique niches
all_niches <- sort(unique(banksy_obj$banksy_niche))

# Generate a pie chart for each niche
for (niche_id in all_niches) {
  
  # Extract cells of this niche
  niche_cells <- banksy_obj$banksy_niche == niche_id
  
  # Count the number of cells of each type in this niche
  celltype_counts <- table(banksy_obj$celltype_for_niche[niche_cells])
  
  # Convert to data frame
  pie_data <- data.frame(
    celltype = names(celltype_counts),
    count = as.numeric(celltype_counts),
    stringsAsFactors = FALSE
  )
  
  # compute percentages
  pie_data$percentage <- pie_data$count / sum(pie_data$count) * 100
  
  # sort by count in descending order
  pie_data <- pie_data[order(pie_data$count, decreasing = TRUE), ]
  
  # create labels (percentages only, and only >=1%)
  pie_data$label <- ifelse(
    pie_data$percentage >= 1,
    sprintf("%.1f%%", pie_data$percentage),
    ""
  )
  
  # compute label positions
  pie_data$pos <- cumsum(pie_data$count) - pie_data$count/2
  
  # generate pie chart (use ggrepel to avoid label overlap)
  # check whether ggrepel is installed
  if (!requireNamespace("ggrepel", quietly = TRUE)) {
    message("Warning: install the ggrepel package to avoid label overlap")
    message("Please run: install.packages('ggrepel')")
    
    # use plain geom_text if ggrepel is unavailable
    p_pie <- ggplot(pie_data, aes(x = "", y = count, fill = celltype)) +
      geom_bar(stat = "identity", width = 1, color = "white", size = 0.5) +
      coord_polar("y", start = 0) +
      geom_text(
        aes(label = label),
        position = position_stack(vjust = 0.5),
        color = "white",
        size = 10,
        fontface = "bold"
      ) +
      scale_fill_manual(values = celltype_colors_viz) +
      theme_void() +
      theme(
        legend.position = "none",
        plot.title = element_text(hjust = 0.5, face = "bold", size = 18)
      ) +
      labs(title = paste0("Niche ", niche_id))
  } else {
    library(ggrepel)
    
    # use ggrepel with connector lines so labels never overlap
    p_pie <- ggplot(pie_data, aes(x = "", y = count, fill = celltype)) +
      geom_bar(stat = "identity", width = 1, color = "white", size = 0.5) +
      coord_polar("y", start = 0) +
      geom_text_repel(
        aes(y = pos, label = label),
        x = 1.6,
        color = "black",
        size = 6,
        fontface = "bold",
        nudge_x = 0.5,
        segment.size = 0.5,
        segment.color = "grey50",
        min.segment.length = 0,
        box.padding = 0.5,
        point.padding = 0.3,
        force = 2,
        max.overlaps = Inf
      ) +
      scale_fill_manual(values = celltype_colors_viz) +
      theme_void() +
      theme(
        legend.position = "none",
        plot.title = element_text(hjust = 0.5, face = "bold", size = 18)
      ) +
      labs(title = paste0("Niche ", niche_id))
  }
  
  # save pie chart - TIFF
  ggsave(
    filename = file.path(
      pie_chart_dir,
      paste0("niche_", niche_id, "_celltype_pie.tiff")
    ),
    plot = p_pie,
    width = 10,
    height = 10,
    dpi = 600,
    device = "tiff"
  )
  
  # save pie chart - PDF
  ggsave(
    filename = file.path(
      pie_chart_dir,
      paste0("niche_", niche_id, "_celltype_pie.pdf")
    ),
    plot = p_pie,
    width = 6,
    height = 6,
    device = "pdf"
  )
  
  message(sprintf("  Niche %s: %d cells, %d cell types", 
                  niche_id, sum(pie_data$count), nrow(pie_data)))
}

message("\nPie charts generated!")
message("Saved to: ", pie_chart_dir)
message("Generated ", length(all_niches), " pie charts in total\n")

# Generate a separate legend PDF
message("Generating legend file...")

# Create a dummy data frame to generate the legend
legend_data <- data.frame(
  celltype = celltype_names,
  value = rep(1, length(celltype_names))
)

# Create a plot showing only the legend
p_legend <- ggplot(legend_data, aes(x = celltype, y = value, fill = celltype)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(
    values = celltype_colors_viz,
    breaks = celltype_names
  ) +
  theme_void() +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.title = element_text(face = "bold", size = 14),
    legend.text = element_text(size = 12),
    legend.key.size = unit(1, "cm")
  ) +
  guides(fill = guide_legend(nrow = 1))

# Extract the legend
if (!requireNamespace("cowplot", quietly = TRUE)) {
  message("Warning: the cowplot package is required to extract the legend")
  message("Please run: install.packages('cowplot')")
} else {
  library(cowplot)
  library(grid)
  
  legend_grob <- get_legend(p_legend)
  
  # save legend as PDF
  pdf(file.path(pie_chart_dir, "celltype_legend.pdf"), width = 15, height = 6)
  grid.newpage()
  grid.draw(legend_grob)
  dev.off()
  
  message("Legend saved as: celltype_legend.pdf\n")
}

# ============================================================
# 9. Save the result object and the parameters used
# ============================================================
banksy_obj@misc$BANKSY_parameters <- PARAMS
banksy_obj@misc$BANKSY_features <- banksy_features
banksy_obj@misc$integration_strategy <- PARAMS$integration_strategy

saveRDS(
  banksy_obj,
  file = file.path(PARAMS$output_dir, "subtype_new_combined_BANKSY_niche.rds")
)


# ============================================================
# 10. ⭐ Enhanced visualization: sample × niche detail plots ⭐
# ============================================================

message("\n========================================")
message("Generating enhanced visualization")
message("========================================\n")

# Create a subdirectory for detailed visualizations
detail_viz_dir <- file.path(PARAMS$output_dir, "detailed_visualization")
dir.create(detail_viz_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(detail_viz_dir, "by_sample_niche"), showWarnings = FALSE)
dir.create(file.path(detail_viz_dir, "by_niche_celltype"), showWarnings = FALSE)

# Prepare data - base R methods are more robust
meta_df <- banksy_obj[[]]

# Check that the required columns exist
required_viz_cols <- c("banksy_niche", "celltype_for_niche", "spatial_x", "spatial_y")
missing_viz_cols <- setdiff(required_viz_cols, colnames(meta_df))

if (length(missing_viz_cols) > 0) {
  message("Warning: missing the following columns, skipping enhanced visualization: ", paste(missing_viz_cols, collapse = ", "))
} else {
  viz_meta <- data.frame(
    sample_id = as.character(meta_df[[PARAMS$sample_col]]),
    niche = as.character(meta_df$banksy_niche),
    celltype = as.character(meta_df$celltype_for_niche),
    spatial_x = as.numeric(meta_df$spatial_x),
    spatial_y = as.numeric(meta_df$spatial_y),
    stringsAsFactors = FALSE
  )

  # filter out NA values
  viz_meta <- viz_meta[
    !is.na(viz_meta$spatial_x) &
    !is.na(viz_meta$spatial_y) &
    !is.na(viz_meta$niche),
  ]

  # Tabulate each sample × niche combination
  sample_niche_combos <- viz_meta %>%
    count(sample_id, niche) %>%
    filter(n >= 10) %>%  # plot only combinations with at least 10 cells
    arrange(sample_id, niche)

  message("Generating detailed plots for ", nrow(sample_niche_combos), " sample × niche combinations...\n")

  # define cell type colors
  all_celltypes <- sort(unique(viz_meta$celltype))

  # use the RColorBrewer Paired palette, or a compatible hcl.colors palette
  if (requireNamespace("RColorBrewer", quietly = TRUE)) {
    # if RColorBrewer is available, use the Paired palette
    n_colors <- length(all_celltypes)
    if (n_colors <= 12) {
      celltype_colors_viz <- setNames(
        RColorBrewer::brewer.pal(max(3, n_colors), "Paired")[seq_len(n_colors)],
        all_celltypes
      )
    } else {
      # more than 12 colors: extend with colorRampPalette
      getPalette <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(12, "Paired"))
      celltype_colors_viz <- setNames(getPalette(n_colors), all_celltypes)
    }
  } else {
    # no RColorBrewer: use the hcl.colors "Set 2" palette
    celltype_colors_viz <- setNames(
      hcl.colors(length(all_celltypes), palette = "Set 2"),
      all_celltypes
    )
  }

  # Generate detailed plots for each sample × niche combination
  for (i in seq_len(nrow(sample_niche_combos))) {

    sid <- sample_niche_combos$sample_id[i]
    nid <- sample_niche_combos$niche[i]
    n_cells <- sample_niche_combos$n[i]

    if (i %% 5 == 0) {
      message(sprintf("  Progress: %d/%d", i, nrow(sample_niche_combos)))
    }

    # extract the data for this combination
    combo_data <- viz_meta %>%
      filter(sample_id == sid, niche == nid)

    # cell type stats for this combination
    combo_celltype_stats <- combo_data %>%
      count(celltype) %>%
      arrange(desc(n)) %>%
      mutate(percentage = 100 * n / sum(n))

  # plot: color by cell type within each niche
  p_combo <- ggplot(
    combo_data,
    aes(x = spatial_x, y = spatial_y, color = celltype)
  ) +
    geom_point(size = 0.5, alpha = 0.8) +
    scale_color_manual(
      values = celltype_colors_viz,
      drop = FALSE,
      name = "Cell Type"
    ) +
    coord_fixed() +
    scale_y_reverse() +
    theme_void() +
    theme(legend.position = "none")

  ggsave(
    filename = file.path(
      detail_viz_dir,
      "by_sample_niche",
      paste0("S", sid, "_N", nid, "_celltype_detail.tiff")
    ),
    plot = p_combo,
    width = 10,
    height = 8,
    dpi = 600,
    device = "tiff"
  )
}

message("  Detailed plots generated!\n")

# Generate cross-sample cell type composition plots for each niche
message("Generating cell-type composition plots for each niche...\n")

for (nid in sort(unique(viz_meta$niche))) {

  niche_data <- viz_meta %>% filter(niche == nid)

  if (nrow(niche_data) == 0) next

  # facet by sample, color by cell type
  p_niche_celltype <- ggplot(
    niche_data,
    aes(x = spatial_x, y = spatial_y, color = celltype)
  ) +
    geom_point(size = 0.4, alpha = 0.8) +
    facet_wrap(~ sample_id, scales = "free") +
    scale_color_manual(
      values = celltype_colors_viz,
      drop = FALSE,
      name = "Cell Type"
    ) +
    scale_y_reverse() +
    theme_void() +
    theme(
      strip.background = element_rect(fill = "grey90"),
      strip.text = element_text(face = "bold"),
      legend.position = "none",
      aspect.ratio = 1
    )

  ggsave(
    filename = file.path(
      detail_viz_dir,
      "by_niche_celltype",
      paste0("niche_", nid, "_celltype_by_sample.tiff")
    ),
    plot = p_niche_celltype,
    width = 14,
    height = 10,
    dpi = 600,
    device = "tiff"
  )
}

message("  Niche-level plots generated!\n")

# Generate a visualization index
viz_summary <- sample_niche_combos %>%
  left_join(
    viz_meta %>%
      group_by(sample_id, niche) %>%
      summarise(
        n_celltypes = n_distinct(celltype),
        dominant_celltype = names(sort(table(celltype), decreasing = TRUE))[1],
        .groups = "drop"
      ),
    by = c("sample_id", "niche")
  )

write.csv(
  viz_summary,
  file = file.path(detail_viz_dir, "visualization_index.csv"),
  row.names = FALSE
)

message("Enhanced visualization complete!")
message("  Sample × niche detail plots: ", nrow(sample_niche_combos), " plots")
message("  Niche cell-type composition plots: ", length(unique(viz_meta$niche)), " plots")
message("  Saved to: ", detail_viz_dir, "\n")

} # end of the else block of if (length(missing_viz_cols) > 0)

message("\n========================================")
message("BANKSY analysis complete!")
message("Integration strategy: ", PARAMS$integration_strategy)
message("Results saved to: ", PARAMS$output_dir)
message("Detailed visualization: ", detail_viz_dir)
message("========================================")
