################################################################################
# Xenium Spatial Transcriptomics Data Processing Pipeline
#
# Workflow Overview:
# 1. Load two Xenium output directories with spatial coordinates extraction
# 2. Split into 4 samples/groups based on external cell ID tables
# 3. Quality control filtering (nFeature >= 10, nCount >= 20)
# 4. RPCA integration to remove batch effects
# 5. Label transfer: Transfer subtype_new annotations from scRNA-seq reference
################################################################################

library(Seurat)
library(dplyr)
library(future)

# ============================================================
# Parameter Configuration
# ============================================================

PARAMS <- list(
  # Data paths
  data_root = "F:/Project4_CervicalCancer_Metastasis/B26-0053-Xenium_data_mutiProject/data",

  # ⭐ Key Parameter 1: QC thresholds
  # - nFeature_min: Minimum number of genes detected per cell
  # - nCount_min: Minimum total RNA counts per cell
  # Note: Xenium has fewer genes (hundreds), so thresholds are lower than scRNA-seq
  qc_nFeature_min = 10,
  qc_nCount_min = 20,

  # ⭐ Key Parameter 2: Integration parameters
  # - nfeatures: Number of highly variable genes for integration (auto-adjusted for Xenium)
  # - npcs: Number of principal components
  # - dims: PC range for integration and dimensionality reduction
  integration_nfeatures = 2000,
  integration_npcs = 20,     # Reduced from 30 to 20, as Xenium has fewer genes
  integration_dims = 1:20,

  # ⭐ Key Parameter 3: Clustering resolution (for initial visualization only)
  clustering_resolution = 0.5,

  # ⭐ Key Parameter 4: Label transfer parameters
  # - transfer_npcs: Number of PCs for label transfer
  # - transfer_dims: TransferData dimension range
  # - min_shared_genes: Minimum shared genes required between reference and query
  transfer_npcs = 30,        # Reduced from 50 to 30
  transfer_dims = 1:30,
  min_shared_genes = 50,

  # Memory and parallelization settings
  future_plan = "sequential",
  future_maxSize = 32 * 1024^3
)

plan(PARAMS$future_plan)
options(future.globals.maxSize = PARAMS$future_maxSize)

# Parameter validation
stopifnot(
  length(PARAMS$integration_dims) > 0,
  all(PARAMS$integration_dims >= 1),
  max(PARAMS$integration_dims) <= PARAMS$integration_npcs,

  length(PARAMS$transfer_dims) > 0,
  all(PARAMS$transfer_dims >= 1),
  max(PARAMS$transfer_dims) <= PARAMS$transfer_npcs
)

cat("✓ Parameter configuration validated\n\n")

# ============================================================
# Helper Function: Load Xenium + Extract Coordinates
# ============================================================

LoadXeniumWithCoords <- function(data_dir, fov_name = "Region_1") {
  # Load Xenium object
  xenium_obj <- LoadXenium(
    data.dir = data_dir,
    fov = fov_name,
    segmentations = "cell",
    molecule.coordinates = FALSE
  )

  # Extract spatial coordinates
  fov <- xenium_obj[[fov_name]]
  if (is.null(fov)) {
    stop("❌ FOV '", fov_name, "' does not exist in ", data_dir)
  }

  coords <- GetTissueCoordinates(fov, which = "centroids", full = FALSE)

  # Identify cell ID column in coordinate table
  id_candidates <- intersect(
    c("cell", "cell_id", "Cell ID", "barcode", "Barcode"),
    colnames(coords)
  )

  if (length(id_candidates) > 0) {
    coord_cell_ids <- as.character(coords[[id_candidates[1]]])
  } else {
    coord_cell_ids <- rownames(coords)
  }

  # Validate cell IDs
  if (is.null(coord_cell_ids) ||
      length(coord_cell_ids) != nrow(coords) ||
      anyNA(coord_cell_ids) ||
      any(coord_cell_ids == "") ||
      anyDuplicated(coord_cell_ids)) {
    stop("❌ Cell IDs in coordinate table are missing, duplicated, or invalid")
  }

  # Identify coordinate columns
  x_candidates <- intersect(
    c("x", "sdimx", "pxl_col_in_fullres"),
    colnames(coords)
  )
  y_candidates <- intersect(
    c("y", "sdimy", "pxl_row_in_fullres"),
    colnames(coords)
  )

  if (length(x_candidates) == 0 || length(y_candidates) == 0) {
    stop("❌ Cannot identify coordinate columns")
  }

  spatial_coords <- data.frame(
    spatial_x = as.numeric(coords[[x_candidates[1]]]),
    spatial_y = as.numeric(coords[[y_candidates[1]]]),
    row.names = coord_cell_ids,
    stringsAsFactors = FALSE
  )

  # Validate coordinate values
  if (any(!is.finite(as.matrix(spatial_coords)))) {
    stop("❌ Spatial coordinates contain NA, NaN, or Inf values")
  }

  # Add coordinates to meta.data
  # Only add coordinates for cells present in the object
  cells_in_obj <- colnames(xenium_obj)
  cells_with_coords <- intersect(cells_in_obj, rownames(spatial_coords))

  if (length(cells_with_coords) < length(cells_in_obj)) {
    warning(
      "⚠ ", length(cells_in_obj) - length(cells_with_coords),
      " cells have no coordinates and will be removed"
    )
    xenium_obj <- subset(xenium_obj, cells = cells_with_coords)
  }

  spatial_coords <- spatial_coords[colnames(xenium_obj), , drop = FALSE]

  xenium_obj <- AddMetaData(xenium_obj, metadata = spatial_coords)

  return(xenium_obj)
}

# ============================================================
# 1. Load Xenium Data (with coordinate extraction)
# ============================================================

cat("========================================\n")
cat("Step 1: Load Xenium data + Extract coordinates\n")
cat("========================================\n\n")

x09 <- LoadXeniumWithCoords(
  data_dir = file.path(
    PARAMS$data_root,
    "0100098",
    "output-XETG00387__0100098__Region_1__20260821__093553"
  ),
  fov_name = "Region_1"
)

x101 <- LoadXeniumWithCoords(
  data_dir = file.path(
    PARAMS$data_root,
    "0100101",
    "output-XETG00387__0100101__Region_1__20260821__093552"
  ),
  fov_name = "Region_1"
)

cat("✓ 0100098: ", ncol(x09), " cells (with coordinates)\n")
cat("✓ 0100101: ", ncol(x101), " cells (with coordinates)\n\n")

# ============================================================
# 2. Split into Samples Based on External Tables
# ============================================================

cat("========================================\n")
cat("Step 2: Split into 4 samples based on external tables\n")
cat("========================================\n\n")

# Check if table objects exist
required_tables <- c(
  "X0100098_43",
  "X0100098_44",
  "X0100098_45",
  "X0100101_1"
)

missing_tables <- required_tables[
  !vapply(required_tables, exists, logical(1), envir = .GlobalEnv)
]

if (length(missing_tables) > 0) {
  stop(
    "❌ The following table objects do not exist: ",
    paste(missing_tables, collapse = ", "),
    "\nPlease load these tables first"
  )
}

tables09 <- list(
  `0100098_43` = X0100098_43,
  `0100098_44` = X0100098_44,
  `0100098_45` = X0100098_45
)

# Validate Cell ID column in external tables
input_tables <- c(
  tables09,
  list(`0100101_1` = X0100101_1)
)

for (nm in names(input_tables)) {
  tab <- input_tables[[nm]]

  if (!"Cell ID" %in% colnames(tab)) {
    stop("❌ Table ", nm, " does not have a 'Cell ID' column")
  }

  ids <- as.character(tab[["Cell ID"]])

  if (anyNA(ids) || any(trimws(ids) == "")) {
    stop("❌ Cell ID column in ", nm, " contains missing or empty values")
  }
}

ids09 <- lapply(tables09, function(z) {
  unique(as.character(z[["Cell ID"]]))
})

ids101 <- unique(as.character(X0100101_1[["Cell ID"]]))

# Check for duplicate Cell IDs
all_ids09 <- unlist(ids09, use.names = FALSE)
if (anyDuplicated(all_ids09) > 0) {
  dup <- all_ids09[duplicated(all_ids09)]
  stop(
    "❌ The three tables for 0100098 have duplicate Cell IDs (",
    length(unique(dup)), " unique duplicates)\n",
    "Examples: ", paste(head(unique(dup), 5), collapse = ", "), "\n",
    "Please verify the sample grouping"
  )
}

# Match Cell IDs
matched09 <- lapply(ids09, function(ids) {
  intersect(ids, colnames(x09))
})

matched101 <- intersect(ids101, colnames(x101))

match_summary <- data.frame(
  sample_id = c(names(ids09), "0100101_1"),
  requested = c(lengths(ids09), length(ids101)),
  matched = c(lengths(matched09), length(matched101)),
  stringsAsFactors = FALSE
)

print(match_summary)

# Check matching completeness
if (any(match_summary$requested == 0)) {
  stop("❌ Some samples have no valid Cell IDs, please check external tables")
}

if (any(match_summary$requested != match_summary$matched)) {
  stop(
    "❌ Some external Cell IDs were not matched to Xenium objects. ",
    "Please review the matching statistics above before continuing"
  )
}

# Create 4 sub-objects (preserving spatial coordinates)
objects <- lapply(names(matched09), function(nm) {
  subset(x09, cells = matched09[[nm]])
})

names(objects) <- names(matched09)
objects[["0100101_1"]] <- subset(x101, cells = matched101)

cat("\n✓ Sample splitting complete, cell counts for 4 samples:\n")
print(sapply(objects, ncol))

# Check if all samples have spatial coordinates
for (nm in names(objects)) {
  if (!all(c("spatial_x", "spatial_y") %in% colnames(objects[[nm]][[]]))) {
    stop("❌ ", nm, " is missing spatial coordinates")
  }
}
cat("✓ All samples have spatial coordinates\n\n")

# ============================================================
# 3. Quality Control Filtering (Preserving Spatial Coordinates)
# ============================================================

cat("========================================\n")
cat("Step 3: Quality control filtering\n")
cat("========================================\n\n")

cat("QC thresholds:\n")
cat("  nFeature_Xenium >=", PARAMS$qc_nFeature_min, "\n")
cat("  nCount_Xenium >=", PARAMS$qc_nCount_min, "\n\n")

for (nm in names(objects)) {
  x <- objects[[nm]]
  x$sample_id <- nm

  # Check QC metric columns
  meta_cols <- colnames(x[[]])
  if (!all(c("nFeature_Xenium", "nCount_Xenium") %in% meta_cols)) {
    stop("❌ ", nm, " is missing QC metric columns")
  }

  n_before <- ncol(x)

  # Filtering
  keep_logical <- x$nFeature_Xenium >= PARAMS$qc_nFeature_min &
    x$nCount_Xenium >= PARAMS$qc_nCount_min

  keep_logical[is.na(keep_logical)] <- FALSE
  keep <- colnames(x)[keep_logical]

  if (length(keep) == 0) {
    stop("❌ ", nm, " has no cells after QC, please lower thresholds")
  }

  x_filtered <- subset(x, cells = keep)
  objects[[nm]] <- x_filtered

  cat(sprintf(
    "  %s: %d → %d cells (retained %.1f%%)\n",
    nm, n_before, ncol(x_filtered),
    100 * ncol(x_filtered) / n_before
  ))
}

cat("\n✓ QC complete, spatial coordinates preserved\n\n")

# ============================================================
# 4. RPCA Integration (Preserving Original Spatial Coordinates)
# ============================================================

cat("========================================\n")
cat("Step 4: RPCA integration\n")
cat("========================================\n\n")

# Create copies for integration (remove spatial info to save memory)
integration_input <- lapply(objects, function(x) {
  x_copy <- DietSeurat(
    x,
    assays = "Xenium",
    dimreducs = NULL,
    graphs = NULL,
    misc = FALSE
  )

  for (fov in Images(x_copy)) {
    x_copy[[fov]] <- NULL
  }

  DefaultAssay(x_copy) <- "Xenium"
  x_copy
})

names(integration_input) <- names(objects)

# Merge
merged <- merge(
  integration_input[[1]],
  y = integration_input[-1],
  add.cell.ids = names(integration_input),
  merge.dr = FALSE
)

if (inherits(merged[["Xenium"]], "Assay5")) {
  merged <- JoinLayers(merged, assay = "Xenium")
}

cat("✓ Merged cell count:", ncol(merged), "\n\n")

# Split by batch
batches <- SplitObject(merged, split.by = "sample_id")
stopifnot(length(batches) == 4)

# Check total gene count
total_genes <- nrow(batches[[1]])
cat("Total Xenium genes:", total_genes, "\n")

if (total_genes < PARAMS$integration_nfeatures) {
  integration_nfeatures_actual <- total_genes
  cat("⚠ Will use all", total_genes, "genes for integration\n\n")
} else {
  integration_nfeatures_actual <- PARAMS$integration_nfeatures
}

# Normalize + Find variable features
batches <- lapply(batches, function(x) {
  DefaultAssay(x) <- "Xenium"
  x <- NormalizeData(x, verbose = FALSE)
  x <- FindVariableFeatures(
    x,
    nfeatures = integration_nfeatures_actual,
    verbose = FALSE
  )
  x
})

# Select integration features
integration_genes <- SelectIntegrationFeatures(
  object.list = batches,
  nfeatures = integration_nfeatures_actual
)

cat("Genes used for integration:", length(integration_genes), "\n\n")

# Scale + PCA
batches <- lapply(batches, function(x) {
  x <- ScaleData(x, features = integration_genes, verbose = FALSE)
  RunPCA(
    x,
    features = integration_genes,
    npcs = PARAMS$integration_npcs,
    verbose = FALSE
  )
})

# Check actual PCA dimensions
stopifnot(all(vapply(
  batches,
  function(x) {
    ncol(Embeddings(x[["pca"]])) >= max(PARAMS$integration_dims)
  },
  logical(1)
)))

cat("✓ All samples have sufficient PCA dimensions\n\n")

# Find integration anchors
integration_anchors <- FindIntegrationAnchors(
  object.list = batches,
  anchor.features = integration_genes,
  normalization.method = "LogNormalize",
  reduction = "rpca",
  dims = PARAMS$integration_dims
)

# Integrate
combined <- IntegrateData(
  anchorset = integration_anchors,
  normalization.method = "LogNormalize",
  dims = PARAMS$integration_dims
)

cat("✓ RPCA integration complete\n\n")

# ============================================================
# 5. Dimensionality Reduction, Clustering, UMAP
# ============================================================

cat("========================================\n")
cat("Step 5: Dimensionality reduction and clustering\n")
cat("========================================\n\n")

DefaultAssay(combined) <- "integrated"
combined <- ScaleData(combined, verbose = FALSE)
combined <- RunPCA(combined, npcs = PARAMS$integration_npcs, verbose = FALSE)
combined <- FindNeighbors(combined, dims = PARAMS$integration_dims, verbose = FALSE)
combined <- FindClusters(
  combined,
  resolution = PARAMS$clustering_resolution,
  verbose = FALSE
)
combined <- RunUMAP(combined, dims = PARAMS$integration_dims, verbose = FALSE)

cat("✓ UMAP complete, number of clusters:", nlevels(combined$seurat_clusters), "\n\n")

p1 <- DimPlot(combined, group.by = "sample_id") + ggtitle("By Sample")
p2 <- DimPlot(combined, label = TRUE) + ggtitle("By Cluster")

print(p1)
print(p2)
saveRDS(combined, file = "combined.rds")

# ============================================================
# 6. Prepare Reference Object (subtype_new)
# ============================================================

cat("========================================\n")
cat("Step 6: Prepare reference object (subtype_new)\n")
cat("========================================\n\n")

if (!exists("all_celltype_new")) {
  stop("❌ Reference object 'all_celltype_new' does not exist")
}

ref <- all_celltype_new
DefaultAssay(ref) <- "RNA"

# Create subtype_new (if it doesn't exist)
if (!"subtype_new" %in% colnames(ref[[]])) {
  cat("Creating subtype_new labels...\n")

  ref$subtype_new <- case_when(
    ref$subtype %in% c("FCER1A_DC", "BATF3_DC") ~ "DC",

    ref$subtype %in% c(
      "CX3CR1 Cytotoxic T",
      "GNLY Cytotoxic T",
      "IFNG Cytotoxic T",
      "FOXP3 Treg",
      "IL7R Naive T",
      "THEMIS Tm"
    ) ~ "T cell",

    ref$subtype %in% c(
      "FCN1_Mac",
      "INHBA_Mac",
      "C1QC_Mac",
      "MMP12_Mac"
    ) ~ "Mac",

    ref$subtype %in% c(
      "NSH_1",
      "NSH_2",
      "NSH_3",
      "NSH_4"
    ) ~ "SCNECC",

    ref$subtype == "NSH_5" ~ "SCC",

    TRUE ~ as.character(ref$subtype)
  )

  cat("✓ subtype_new created\n")
}

if (anyNA(ref$subtype_new)) {
  stop("❌ subtype_new contains NA values")
}

cat("Number of cell types in subtype_new:", length(unique(ref$subtype_new)), "\n\n")


batches <- SplitObject(combined, split.by = "sample_id")

# Find shared genes
query_genes <- Reduce(intersect, lapply(batches, function(x) {
  counts <- LayerData(x, assay = "Xenium", layer = "counts")
  rownames(counts)[Matrix::rowSums(counts > 0) >= 5]
}))

shared_genes <- intersect(query_genes, rownames(ref[["RNA"]]))

cat("Shared genes between reference and Xenium:", length(shared_genes), "\n")

if (length(shared_genes) < PARAMS$min_shared_genes) {
  stop("❌ Insufficient shared genes (< ", PARAMS$min_shared_genes, ")")
}

# SCTransform reference object
cat("Running SCTransform on reference object...\n")

ref <- SCTransform(
  ref,
  assay = "RNA",
  residual.features = shared_genes,
  conserve.memory = TRUE,
  verbose = FALSE
)

DefaultAssay(ref) <- "SCT"

transfer_genes <- intersect(
  shared_genes,
  rownames(LayerData(ref, assay = "SCT", layer = "scale.data"))
)

if (length(transfer_genes) < PARAMS$min_shared_genes) {
  stop("❌ Insufficient genes available after SCT")
}

cat("Genes used for label transfer:", length(transfer_genes), "\n\n")

# Reference PCA
ref <- RunPCA(
  ref,
  assay = "SCT",
  features = transfer_genes,
  npcs = PARAMS$transfer_npcs,
  verbose = FALSE
)

ref_labels <- setNames(
  as.character(ref$subtype_new),
  colnames(ref)
)

cat("✓ Reference object preparation complete\n\n")

# ============================================================
# 7. Label Transfer: subtype_new
# ============================================================

cat("========================================\n")
cat("Step 7: Label transfer - subtype_new\n")
cat("========================================\n\n")

predictions <- setNames(
  vector("list", length(objects)),
  names(objects)
)

for (nm in names(objects)) {
  cat("Processing:", nm, "...\n")

  query <- objects[[nm]]

  # Remove spatial information
  for (fov in Images(query)) {
    query[[fov]] <- NULL
  }

  query <- SCTransform(
    query,
    assay = "Xenium",
    residual.features = transfer_genes,
    conserve.memory = TRUE,
    verbose = FALSE
  )

  DefaultAssay(query) <- "SCT"

  available <- rownames(
    LayerData(query, assay = "SCT", layer = "scale.data")
  )

  missing_genes <- setdiff(transfer_genes, available)

  if (length(missing_genes) > 0) {
    stop("❌ ", nm, " is missing ", length(missing_genes), " transfer genes")
  }

  # Note: Query PCA below will be recomputed internally by FindTransferAnchors 
  # when reduction = "rpca". Running it explicitly here for parameter clarity 
  # and subsequent verification
  query <- RunPCA(
    query,
    assay = "SCT",
    features = transfer_genes,
    npcs = PARAMS$transfer_npcs,
    verbose = FALSE
  )

  transfer_anchors <- FindTransferAnchors(
    reference = ref,
    query = query,
    reference.assay = "SCT",
    query.assay = "SCT",
    normalization.method = "SCT",
    recompute.residuals = FALSE,
    reduction = "rpca",
    reference.reduction = "pca",
    features = transfer_genes,
    npcs = PARAMS$transfer_npcs,
    dims = PARAMS$transfer_dims
  )

  pred <- TransferData(
    anchorset = transfer_anchors,
    refdata = ref_labels,
    dims = PARAMS$transfer_dims
  )

  rownames(pred) <- paste0(nm, "_", rownames(pred))
  predictions[[nm]] <- pred

  cat("  Complete, predicted cells:", nrow(pred), "\n\n")
}

# Merge prediction results
pred_all <- do.call(rbind, unname(predictions))

stopifnot(
  !anyDuplicated(rownames(pred_all)),
  nrow(pred_all) == ncol(combined),
  setequal(rownames(pred_all), colnames(combined))
)

pred_all <- pred_all[colnames(combined), , drop = FALSE]

combined <- AddMetaData(combined, metadata = pred_all)
combined$subtype_merged <- as.character(combined$predicted.id)

cat("✓ subtype_new transfer complete\n\n")

cat("Distribution of subtype_merged by sample:\n")
print(table(combined$sample_id, combined$subtype_merged))
cat("\n")

cat("Prediction score summary:\n")
print(summary(combined$prediction.score.max))
cat("\n")

p3 <- DimPlot(
  combined,
  reduction = "umap",
  group.by = "subtype_merged",
  label = TRUE
) + ggtitle("subtype_merged (transferred)")

print(p3) 

# ============================================================
# 8. Verify Existing Spatial Coordinates, Extract for Separate Saving
# ============================================================

cat("========================================\n")
cat("Step 8: Verify existing spatial coordinates\n")
cat("========================================\n\n")

combined_meta <- combined[[]]

required_cols <- c(
  "sample_id",
  "spatial_x",
  "spatial_y",
  "subtype_merged"
)

missing_cols <- setdiff(required_cols, colnames(combined_meta))

if (length(missing_cols) > 0) {
  stop("❌ Final object is missing columns: ", paste(missing_cols, collapse = ", "))
}

stopifnot(
  identical(rownames(combined_meta), colnames(combined)),
  !anyDuplicated(colnames(combined))
)

coords_all <- combined_meta[
  colnames(combined),
  c("spatial_x", "spatial_y"),
  drop = FALSE
]

if (!all(vapply(coords_all, is.numeric, logical(1)))) {
  stop("❌ spatial_x/spatial_y must be numeric")
}

if (any(!is.finite(as.matrix(coords_all)))) {
  stop("❌ Final object spatial coordinates contain NA, NaN, or Inf")
}

cat("✓ Previously added spatial coordinates are preserved in combined object\n\n")

cat("Coordinates for first 5 cells:\n")
print(head(combined[[]][, c("sample_id", "spatial_x", "spatial_y")], 5))
cat("\n")

# ============================================================
# 9. Save Final Results
# ============================================================

cat("========================================\n")
cat("Step 9: Save results\n")
cat("========================================\n\n")

# Synchronize in-memory object with disk file
subtype_new_combined <- combined

saveRDS(
  subtype_new_combined,
  file = "subtype_new_combined.rds"
)
cat("✓ Saved: subtype_new_combined.rds\n")
cat("✓ In-memory object subtype_new_combined updated\n\n")

# Save coordinates
saveRDS(coords_all, file = "Xenium_cell_centroids_for_BANKSY.rds")
write.csv(
  coords_all,
  file = "Xenium_cell_centroids_for_BANKSY.csv",
  row.names = TRUE
)

cat("✓ Coordinates saved separately:\n")
cat("  - Xenium_cell_centroids_for_BANKSY.rds\n")
cat("  - Xenium_cell_centroids_for_BANKSY.csv\n\n")

# ============================================================
# Complete
# ============================================================

cat("========================================\n")
cat("Analysis complete!\n")
cat("========================================\n\n")

cat("Final object summary:\n")
cat("  Cell count:", ncol(combined), "\n")
cat("  Sample count:", length(unique(combined$sample_id)), "\n")
cat("  subtype_merged types:", length(unique(combined$subtype_merged)), "\n")
cat("  Has spatial coordinates:", all(c("spatial_x", "spatial_y") %in% colnames(combined[[]])), "\n\n")

cat("Output files:\n")
cat("  1. subtype_new_combined.rds - Final results (with labels and coordinates)\n")
cat("  2. Xenium_cell_centroids_for_BANKSY.{rds,csv} - Coordinates saved separately\n\n")

cat("Key parameters recap:\n")
cat("  QC: nFeature >=", PARAMS$qc_nFeature_min,
    ", nCount >=", PARAMS$qc_nCount_min, "\n")
cat("  Integration: npcs =", PARAMS$integration_npcs,
    ", dims =", paste(range(PARAMS$integration_dims), collapse = ":"), "\n")
cat("  Label transfer: npcs =", PARAMS$transfer_npcs,
    ", dims =", paste(range(PARAMS$transfer_dims), collapse = ":"), "\n")
cat("  Shared genes:", length(transfer_genes), "\n\n")

# ============================================================
# 10. Plot Spatial Subtype Annotations for Each Sample
# ============================================================

cat("========================================\n")
cat("Step 10: Plot spatial subtype annotations for each sample\n")
cat("========================================\n\n")

library(ggplot2)

# Define colors
colors_dark <- c(
  "#6E568C",  # muted violet
  "#B53E2B",  # brick red
  "#408444",  # forest green
  "#E7BA52",  # muted gold
  "#5D90BA",  # steel blue
  "#223D6C",  # deep navy blue
  "#C06C84",  # dusty rose
  '#c4612f',
  "#4F6D7A",  # blue gray
  "#6B705C"   # olive gray
)

# Define subtype order
subtype_order <- c(
  "SCNECC",
  "Mac",
  "B/Plasma cells",
  "Endothelial cells",
  "CAF",
  "T cell",
  "Mast cells",
  "SCC",
  "DC",
  "CEBPB_Mono"
)

# Ensure subtype_merged is a factor with specified order
subtype_new_combined$subtype_merged <- factor(
  subtype_new_combined$subtype_merged,
  levels = subtype_order
)

# Create color mapping
color_mapping <- setNames(colors_dark, subtype_order)

# Extract metadata for each sample
sample_ids <- unique(subtype_new_combined$sample_id)

cat("Sample list:\n")
print(sample_ids)
cat("\n")

# Plot for each sample
spatial_plots <- list()

for (sample in sample_ids) {
  cat("Plotting sample:", sample, "\n")

  # Extract data for this sample
  sample_meta <- subtype_new_combined[[]][
    subtype_new_combined$sample_id == sample,
    c("spatial_x", "spatial_y", "subtype_merged"),
    drop = FALSE
  ]

  # Check data
  if (nrow(sample_meta) == 0) {
    warning("Sample ", sample, " has no data, skipping")
    next
  }

  cat("  Cell count:", nrow(sample_meta), "\n")

  # Create spatial plot
  p <- ggplot(sample_meta, aes(x = spatial_x, y = spatial_y, color = subtype_merged)) +
    geom_point(size = 0.5, alpha = 0.8) +
    scale_color_manual(
      values = color_mapping,
      drop = FALSE
    ) +
    theme_void() +
    theme(
      legend.position = "none"
    ) +
    coord_fixed()

  spatial_plots[[sample]] <- p

  # Save as PDF
  ggsave(
    filename = paste0("spatial_subtype_", sample, ".pdf"),
    plot = p,
    width = 10,
    height = 8,
    units = "in"
  )

  cat("  Saved: spatial_subtype_", sample, ".pdf\n")

  # Save as TIFF (600 dpi)
  ggsave(
    filename = paste0("spatial_subtype_", sample, ".tiff"),
    plot = p,
    width = 10,
    height = 8,
    units = "in",
    dpi = 600,
    compression = "lzw"
  )

  cat("  Saved: spatial_subtype_", sample, ".tiff\n\n")
}

# Print all plots
for (sample in names(spatial_plots)) {
  print(spatial_plots[[sample]])
}

cat("✓ Spatial subtype annotation plots generated for all samples\n\n")
cat("Output files:\n")
for (sample in sample_ids) {
  cat("  - spatial_subtype_", sample, ".pdf\n", sep = "")
  cat("  - spatial_subtype_", sample, ".tiff (600 dpi)\n", sep = "")
}
cat("\n")
