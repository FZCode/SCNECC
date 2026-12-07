# Bubble plot of T cell stage-related genes across BANKSY niches.
# Run from the Space directory: Rscript BANKSY_Tcell_Stage_Marker_Dotplot.R
# x-axis genes match the reference figure; XCL1/2 is split into XCL1 and XCL2 and checked separately.
# Point size: percentage of T cells with raw Xenium counts > 0; color:
# Mean log1p(counts per 10k) of each gene across niches, z-scaled and clipped to [-1, 1].
# Expression visualization only; not cell annotation or statistical testing of T cell stage.

if (!requireNamespace("SeuratObject", quietly = TRUE) ||
    !requireNamespace("Matrix", quietly = TRUE) ||
    !requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Please install SeuratObject, Matrix and ggplot2 first.")
}
source("../05_Utilities/BANKSY_Niche_Dotplot_Layout.R", encoding = "UTF-8")

cfg_t <- list(
  input_file = "BANKSY_results_cross_sample/subtype_new_combined_BANKSY_niche.rds",
  output_dir = "BANKSY_results_cross_sample/Tcell_Stage_Marker_results",
  celltype_col = "subtype_merged", sample_col = "sample_id",
  niche_col = "banksy_niche", t_label = "T cell",
  scale_factor = 10000, color_limit = 1
)
if (!file.exists(cfg_t$input_file)) stop("Object not found: ", cfg_t$input_file)
dir.create(cfg_t$output_dir, recursive = TRUE, showWarnings = FALSE)
out_t <- function(name) file.path(cfg_t$output_dir, name)
write_t <- function(z, name) {
  utils::write.csv(z, out_t(name), row.names = FALSE, na = "")
}

marker_sets_t <- list(
  "Naive and memory" = c("SELL", "TCF7", "CCR7", "IL7R", "ANXA1", "GPR183"),
  "Cytotoxicity" = c("GZMK", "GZMB", "PRF1", "NKG7", "GZMH", "GNLY", "XCL1", "XCL2"),
  "Exhaustion" = c("LAG3", "HAVCR2", "TNFRSF9", "TIGIT", "PDCD1", "ENTPD1", "TOX")
)
marker_table_t <- data.frame(
  stage = rep(names(marker_sets_t), lengths(marker_sets_t)),
  gene = unlist(marker_sets_t, use.names = FALSE),
  stringsAsFactors = FALSE
)
if (anyDuplicated(marker_table_t$gene)) stop("Duplicated genes; please check marker_sets_t.")

message("Reading BANKSY object: ", cfg_t$input_file)
obj_t <- readRDS(cfg_t$input_file)
if (!inherits(obj_t, "Seurat") || !"Xenium" %in% SeuratObject::Assays(obj_t)) {
  stop("A Seurat object containing a Xenium assay is required.")
}
meta_all_t <- obj_t[[]]
needed_cols_t <- unlist(cfg_t[c("celltype_col", "sample_col", "niche_col")],
                        use.names = FALSE)
if (!all(needed_cols_t %in% colnames(meta_all_t))) {
  stop("Object is missing columns: ", paste(setdiff(needed_cols_t, colnames(meta_all_t)), collapse = ", "))
}
is_t <- !is.na(meta_all_t[[cfg_t$celltype_col]]) &
  as.character(meta_all_t[[cfg_t$celltype_col]]) == cfg_t$t_label
meta_t <- meta_all_t[is_t, , drop = FALSE]
meta_t <- data.frame(
  cell_id = rownames(meta_t),
  sample_id = as.character(meta_t[[cfg_t$sample_col]]),
  niche = as.character(meta_t[[cfg_t$niche_col]]),
  stringsAsFactors = FALSE
)
meta_t <- meta_t[!is.na(meta_t$sample_id) & nzchar(meta_t$sample_id) &
                   !is.na(meta_t$niche) & nzchar(meta_t$niche), , drop = FALSE]
if (!nrow(meta_t) || anyDuplicated(meta_t$cell_id)) {
  stop("No T cells to analyze, or duplicated T cell IDs.")
}
niches_t <- sort(unique(meta_t$niche))
if (all(grepl("^[0-9]+$", niches_t))) niches_t <- niches_t[order(as.integer(niches_t))]
niche_labels_t <- banksy_niche_labels(niches_t)
niche_colors_t <- banksy_niche_palette(niches_t)
write_t(data.frame(niche = niches_t, niche_name = unname(niche_labels_t),
                   color = unname(niche_colors_t)), "00_niche_display_names.csv")
sample_counts_t <- as.data.frame(table(
  sample_id = meta_t$sample_id,
  niche = factor(meta_t$niche, levels = niches_t)
), stringsAsFactors = FALSE)
names(sample_counts_t)[3] <- "n_T_cell"
sample_counts_t$niche_name <- unname(niche_labels_t[as.character(sample_counts_t$niche)])
write_t(sample_counts_t, "01_Tcell_counts_by_sample_niche.csv")
message("Total T cells: ", nrow(meta_t), "; Niches: ", paste(niches_t, collapse = ", "))
if (any(table(meta_t$niche) < 30L)) {
  warning("Some niches have fewer than 30 T cells, detection proportions may fluctuate: ",
          paste(names(which(table(meta_t$niche) < 30L)), collapse = ", "))
}

assay_t <- obj_t[["Xenium"]]
layer_names_t <- grep("^counts(\\.|$)", SeuratObject::Layers(assay_t), value = TRUE)
if (!length(layer_names_t)) stop("Xenium assay is missing the counts/counts.* layer.")
marker_table_t$in_panel <- marker_table_t$gene %in% rownames(assay_t)
write_t(marker_table_t, "02_reference_genes_Xenium_availability.csv")
genes_t <- marker_table_t$gene[marker_table_t$in_panel]
if (!length(genes_t)) stop("None of the reference plot genes are in the Xenium panel.")
message("Panel coverage: ", length(genes_t), "/", nrow(marker_table_t), " genes")

# Read the T cells of each layer separately; detection rate comes from raw counts and the sum of all genes is the normalization denominator.
# Do not treat identical spatial coordinates from different samples as the same location, and do not use the BANKSY feature matrices.
counts_detect_t <- matrix(0, nrow = length(genes_t), ncol = length(niches_t),
                          dimnames = list(genes_t, niches_t))
sum_log_t <- counts_detect_t
n_cells_t <- setNames(integer(length(niches_t)), niches_t)
covered_t <- character(0)
layer_coverage_t <- list()
for (ly in layer_names_t) {
  ly_cells <- intersect(meta_t$cell_id, SeuratObject::Cells(assay_t, layer = ly))
  if (!length(ly_cells)) next
  if (any(ly_cells %in% covered_t)) {
    stop("The same T cell appears in multiple Xenium counts layers.")
  }
  mat_t <- SeuratObject::LayerData(obj_t, assay = "Xenium", layer = ly,
                                   cells = ly_cells)
  if (!setequal(colnames(mat_t), ly_cells)) stop("Cell IDs returned by the counts layer are incomplete: ", ly)
  mat_t <- mat_t[, ly_cells, drop = FALSE]
  lib_t <- Matrix::colSums(mat_t)
  if (any(!is.finite(lib_t)) || any(lib_t <= 0)) {
    stop("Invalid Xenium whole-panel total counts for some T cells: ", ly)
  }
  available_t <- intersect(genes_t, rownames(mat_t))
  layer_coverage_t[[ly]] <- data.frame(layer = ly, gene = genes_t,
                                       in_layer = genes_t %in% available_t)
  for (nid in niches_t) {
    selected_t <- ly_cells[meta_t$niche[match(ly_cells, meta_t$cell_id)] == nid]
    if (!length(selected_t)) next
    n_cells_t[nid] <- n_cells_t[nid] + length(selected_t)
    if (!length(available_t)) next
    x_t <- mat_t[available_t, selected_t, drop = FALSE]
    counts_detect_t[available_t, nid] <- counts_detect_t[available_t, nid] +
      Matrix::rowSums(x_t > 0)
    x_norm_t <- x_t %*% Matrix::Diagonal(x = cfg_t$scale_factor / lib_t[selected_t])
    if (!inherits(x_norm_t, "dgCMatrix")) x_norm_t <- methods::as(x_norm_t, "dgCMatrix")
    x_norm_t@x <- log1p(x_norm_t@x)
    sum_log_t[available_t, nid] <- sum_log_t[available_t, nid] +
      Matrix::rowSums(x_norm_t)
  }
  covered_t <- c(covered_t, ly_cells)
  rm(mat_t)
  message(ly, ": ", length(ly_cells), " T cells")
}
if (length(covered_t) != nrow(meta_t) || !setequal(covered_t, meta_t$cell_id)) {
  stop("Some T cells are not in the original Xenium counts layer: ",
       length(setdiff(meta_t$cell_id, covered_t)), " cells.")
}
write_t(do.call(rbind, layer_coverage_t), "02_reference_genes_by_counts_layer.csv")
if (any(n_cells_t == 0L)) stop("Some niches are missing T cells.")

# Per-niche summary: mean expression includes T cells with zero detection.
summary_t <- expand.grid(gene = genes_t, niche = niches_t,
                         KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
summary_t$stage <- marker_table_t$stage[match(summary_t$gene, marker_table_t$gene)]
summary_t$n_T_cell <- unname(n_cells_t[summary_t$niche])
summary_t$n_positive <- as.integer(counts_detect_t[cbind(summary_t$gene, summary_t$niche)])
summary_t$pct_positive <- 100 * summary_t$n_positive / summary_t$n_T_cell
summary_t$mean_log1p_10k <-
  sum_log_t[cbind(summary_t$gene, summary_t$niche)] / summary_t$n_T_cell
# As in the example figure, z-score each gene's mean expression across niches; used for plotting colour only.
summary_t$color_z <- NA_real_
for (gene_i in genes_t) {
  idx <- which(summary_t$gene == gene_i)
  v <- summary_t$mean_log1p_10k[idx]
  sd_v <- stats::sd(v)
  summary_t$color_z[idx] <- if (is.finite(sd_v) && sd_v > 0) {
    (v - mean(v)) / sd_v
  } else rep(0, length(v))
}
summary_t$color_z_clipped <- pmax(-cfg_t$color_limit,
                                  pmin(cfg_t$color_limit, summary_t$color_z))
summary_t$niche_name <- unname(niche_labels_t[summary_t$niche])
write_t(summary_t, "03_Tcell_marker_expression_by_niche.csv")

# All niches shown on one figure; the coloured dots and labels on the left are drawn by a shared layout function.
summary_t$gene <- factor(summary_t$gene, levels = marker_table_t$gene)
summary_t$stage <- factor(summary_t$stage, levels = names(marker_sets_t))
# Set the size legend from the observed detection rate; with uniformly low detection in this panel, a fixed 0-100% would make the points invisible.
size_max_t <- max(5, ceiling(max(summary_t$pct_positive) / 2) * 2)
size_breaks_t <- pretty(c(0, size_max_t), n = 5)
size_breaks_t <- size_breaks_t[size_breaks_t >= 0 & size_breaks_t <= size_max_t]
p_t <- plot_banksy_niche_markers(
  data = summary_t, niche_ids = niches_t, gene_col = "gene", group_col = "stage",
  title = "T cells across BANKSY spatial niches",
  subtitle = "Xenium counts; dot size = detection rate; color = gene-wise scaled mean expression",
  size_max = size_max_t, size_breaks = size_breaks_t,
  label_width = 3.5, right_width = 13.5, base_size = 18
)
ggplot2::ggsave(out_t("04_Tcell_stage_markers_by_niche_dotplot.pdf"),
                p_t, width = 17.5, height = 6.3)
ggplot2::ggsave(out_t("04_Tcell_stage_markers_by_niche_dotplot.png"),
                p_t, width = 17.5, height = 6.3, dpi = 300)
message("Done. Results directory: ", normalizePath(cfg_t$output_dir))
