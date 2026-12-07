# Macrophage M1/M2/Lipid Metabolism Scoring by Niche ##########
# Based on BANKSY niche annotations, visualize M1/M2 candidate genes and 
# calculate expression scores for macrophages in each niche.
# Run from Space directory: Rscript BANKSY_Mac_M1M2_Markers_By_Niche.R
# Raw counts determine gene detection rate; each cell is normalized by 
# Xenium total count (scale.factor=10000) then log1p transformed.
# Bubble plot color shows z-score of mean expression across niches for each gene;
# dot size indicates detection percentage.
# M1/M2 are candidate gene lists, not mutually exclusive cell types; 
# scores alone cannot definitively define polarization states.

required_m <- c("SeuratObject", "Matrix", "ggplot2", "dplyr")
missing_m <- required_m[!vapply(required_m, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_m)) stop("Missing packages: ", paste(missing_m, collapse = ", "))
source("../05_Utilities/BANKSY_Niche_Dotplot_Layout.R", encoding = "UTF-8")

cfg_m <- list(
  input_file = "BANKSY_results_cross_sample/subtype_new_combined_BANKSY_niche.rds",
  output_dir = "BANKSY_results_cross_sample/Mac_M1M2_By_Niche_results",
  celltype_col = "subtype_merged", sample_col = "sample_id",
  niche_col = "banksy_niche", mac_label = "Mac", scale_factor = 10000
)
if (!file.exists(cfg_m$input_file)) stop("Object not found: ", cfg_m$input_file)
dir.create(cfg_m$output_dir, recursive = TRUE, showWarnings = FALSE)
out_m <- function(name) file.path(cfg_m$output_dir, name)
write_m <- function(z, name) utils::write.csv(z, out_m(name), row.names = FALSE, na = "")

# User-specified M1/M2 marker gene lists (for dot plot display)
# Some genes removed to focus on core markers
marker_sets_m <- list(
  M1 = c("TNF", "CXCL9", "CXCL10", "CXCL11", "CD86",
          "IRF5", "IRF1", "CD40", "IDO1"),
  M2 = c( "CCL17", "CCL18", "VEGFA", "VEGFB", "VEGFC",
         "CTSA", "CTSC","TGFB1", "TGFB2", "TGFB3",
         "MMP14",  "MMP9", "CLEC7A",  "TNFSF12",
         "TNFSF8", "CD276", "MSR1"),
  `Lipid metabolism` = c("CD36", "PLIN2", "LPCAT1", "PPARD", "ACADVL", "FABP5", "PPARG", "INSIG1")
)

# Complete gene sets for scoring calculation
# M1/M2 from Mac1.xlsx; Lipid metabolism from GOBP_REGULATION_OF_FATTY_ACID_METABOLIC_PROCESS
score_gene_sets_full_m <- list(
  M1 = c("IL23", "TNF", "CXCL9", "CXCL10", "CXCL11", "CD86", "IL1A", "IL1B", 
         "IL6", "CCL5", "IRF5", "IRF1", "CD40", "IDO1", "KYNU", "CCR7"),
  M2 = c("IL4R", "CCL4", "CCL13", "CCL20", "CCL17", "CCL18", "CCL22", "CCL24", 
         "LYVE1", "VEGFA", "VEGFB", "VEGFC", "VEGFD", "EGF", "CTSA", "CTSB", 
         "CTSC", "CTSD", "TGFB1", "TGFB2", "TGFB3", "MMP14", "MMP19", "MMP9", 
         "CLEC7A", "WNT7B", "FASL", "TNFSF12", "TNFSF8", "CD276", "VTCN1", 
         "MSR1", "FN1", "IRF4"),
  `Lipid metabolism` = c(
    "ABCB11", "ABCD1", "ABCD2", "ACACB", "ACADL", "ACADVL", "ADIPOQ", "AKT1", "AKT2", 
    "ANGPTL4", "APOA4", "APOA5", "APOC1", "APOC2", "APOC3", "APPL2", "AVP", "AVPR1A", 
    "BCKDK", "BRCA1", "CAV1", "CD74", "CEACAM1", "COP1", "CPT1A", "CYP7A1", "DCAF5", 
    "DGAT2", "EDN1", "EDN2", "EIF6", "ELOVL5", "ERFE", "ERLIN1", "ERLIN2", "ETFBKMT", 
    "FABP3", "FABP5", "FMO1", "FMO2", "FMO4", "GDF15", "GHSR", "GIP", "GPIHBP1", 
    "IL1B", "INS", "INSIG1", "INSIG2", "IRS1", "IRS2", "KAT2B", "KIF12", "KLHL25", 
    "LONP2", "LPGAT1", "MFSD2A", "MID1IP1", "MIR132", "MIR182", "MIR185", "MIR204", 
    "MIR30C1", "MIR33A", "MIR342", "MIR548P", "MIR766", "MIR96", "MLXIPL", "MLYCD", 
    "MTLN", "NCOR1", "NFE2L1", "NME1", "NME2", "NR1H2", "NR1H3", "PANK2", "PDK1", 
    "PDK2", "PDK3", "PDK4", "PDP1", "PDPR", "PGK1", "PIBF1", "PLA2G3", "PLAA", 
    "PLIN5", "PPARA", "PPARD", "PPARG", "PPARGC1A", "PRKAG2", "PTGS2", "SCAP", 
    "SIRT1", "SIRT2", "SIRT4", "SLC22A13", "SLC45A3", "SNCA", "SOX9", "SREBF1", 
    "TPK1", "TREX1", "TRIB3", "TWIST1", "TYSND1", "UBR4", "UGT1A1", "UGT1A10", 
    "UGT1A3", "UGT1A4", "UGT1A6", "UGT1A7", "UGT1A8", "UGT1A9", "WDTC1"
  )
)
marker_info_m <- data.frame(
  signature = rep(names(marker_sets_m), lengths(marker_sets_m)),
  requested = unlist(marker_sets_m, use.names = FALSE),
  stringsAsFactors = FALSE
)
marker_info_m$gene <- marker_info_m$requested
if (anyDuplicated(marker_info_m$gene)) stop("Duplicate candidate genes; please check lists.")

message("Loading BANKSY object: ", cfg_m$input_file)
obj_m <- readRDS(cfg_m$input_file)
if (!inherits(obj_m, "Seurat") || !"Xenium" %in% SeuratObject::Assays(obj_m)) {
  stop("Input must be a Seurat object with Xenium assay.")
}
meta_all_m <- obj_m[[]]
needed_m <- unlist(cfg_m[c("celltype_col", "sample_col", "niche_col")], use.names = FALSE)
if (!all(needed_m %in% colnames(meta_all_m))) {
  stop("Missing metadata columns: ", paste(setdiff(needed_m, colnames(meta_all_m)), collapse = ", "))
}
is_mac_m <- !is.na(meta_all_m[[cfg_m$celltype_col]]) &
  as.character(meta_all_m[[cfg_m$celltype_col]]) == cfg_m$mac_label
meta_m <- meta_all_m[is_mac_m, , drop = FALSE]
meta_m <- data.frame(
  cell_id = rownames(meta_m),
  sample_id = as.character(meta_m[[cfg_m$sample_col]]),
  niche = as.character(meta_m[[cfg_m$niche_col]]),
  stringsAsFactors = FALSE
)
meta_m <- meta_m[!is.na(meta_m$sample_id) & nzchar(meta_m$sample_id) &
                   !is.na(meta_m$niche) & nzchar(meta_m$niche), , drop = FALSE]
if (!nrow(meta_m) || anyDuplicated(meta_m$cell_id)) {
  stop("No analyzable Mac cells or duplicate cell IDs.")
}
cell_ids_m <- meta_m$cell_id
niches_m <- sort(unique(meta_m$niche))
if (all(grepl("^[0-9]+$", niches_m))) niches_m <- niches_m[order(as.integer(niches_m))]
niche_labels_m <- banksy_niche_labels(niches_m)
niche_colors_m <- banksy_niche_palette(niches_m)
write_m(data.frame(niche = niches_m, niche_name = unname(niche_labels_m),
                   color = unname(niche_colors_m)), "00_niche_display_names.csv")
counts_by_sample_m <- as.data.frame(table(
  sample_id = meta_m$sample_id, niche = factor(meta_m$niche, levels = niches_m)
), stringsAsFactors = FALSE)
names(counts_by_sample_m)[3] <- "n_Mac"
counts_by_sample_m$niche_name <- unname(niche_labels_m[as.character(counts_by_sample_m$niche)])
write_m(counts_by_sample_m, "01_Mac_counts_by_sample_niche.csv")
message("Total Mac: ", nrow(meta_m), "; Niches: ", paste(niches_m, collapse = ", "))
small_m <- names(which(table(meta_m$niche) < 30L))
if (length(small_m)) warning("These niches have < 30 Mac: ", paste(small_m, collapse = ", "))

assay_m <- obj_m[["Xenium"]]
count_layers_m <- grep("^counts(\\.|$)", SeuratObject::Layers(assay_m), value = TRUE)
if (!length(count_layers_m)) stop("Xenium lacks counts/counts.* layers.")
marker_info_m$in_panel <- marker_info_m$gene %in% rownames(assay_m)
gene_list_m <- marker_info_m$gene[marker_info_m$in_panel]
if (!length(gene_list_m)) stop("None of the specified genes are in Xenium panel.")
message("Panel coverage (dot plot): ", length(gene_list_m), "/", nrow(marker_info_m), " genes")

# Prepare complete gene list for scoring
score_genes_all_m <- unique(unlist(score_gene_sets_full_m, use.names = FALSE))
score_genes_panel_m <- intersect(score_genes_all_m, rownames(assay_m))
message("Panel coverage (scoring): ", length(score_genes_panel_m), "/", length(score_genes_all_m), " genes")

# Read Mac data layer by layer to avoid fuzzy matching of counts.* returning only first sample
# Matrix stores only required genes; denominator is raw counts across all Xenium genes per cell
# Build two matrices: one for dot plot display, one for scoring
raw_parts_m <- list()
raw_parts_score_m <- list()
library_sizes_m <- setNames(numeric(length(cell_ids_m)), cell_ids_m)
covered_m <- character(0)
layer_gene_m <- list()
for (ly in count_layers_m) {
  cells_m <- intersect(cell_ids_m, SeuratObject::Cells(assay_m, layer = ly))
  if (!length(cells_m)) next
  if (any(cells_m %in% covered_m)) stop("Some Mac exist in multiple counts layers.")
  layer_m <- SeuratObject::LayerData(obj_m, assay = "Xenium", layer = ly,
                                     cells = cells_m)
  if (!setequal(colnames(layer_m), cells_m)) stop("Counts layer did not return all cells: ", ly)
  layer_m <- layer_m[, cells_m, drop = FALSE]
  library_sizes_m[cells_m] <- Matrix::colSums(layer_m)
  
  # Process genes for dot plot display
  genes_present_m <- intersect(gene_list_m, rownames(layer_m))
  layer_gene_m[[ly]] <- data.frame(layer = ly, gene = gene_list_m,
                                   in_layer = gene_list_m %in% genes_present_m)
  # Fill with zeros for missing genes in individual layers, keep row order consistent across layers
  if (length(genes_present_m)) {
    part_m <- layer_m[genes_present_m, , drop = FALSE]
    if (!inherits(part_m, "dgCMatrix")) part_m <- methods::as(part_m, "dgCMatrix")
  } else {
    part_m <- Matrix::sparseMatrix(i = integer(0), j = integer(0),
                                   dims = c(0L, length(cells_m)),
                                   dimnames = list(character(0), cells_m))
  }
  absent_m <- setdiff(gene_list_m, genes_present_m)
  if (length(absent_m)) {
    zeros_m <- Matrix::sparseMatrix(i = integer(0), j = integer(0),
                                    dims = c(length(absent_m), length(cells_m)),
                                    dimnames = list(absent_m, cells_m))
    part_m <- rbind(part_m, zeros_m)
  }
  raw_parts_m[[ly]] <- part_m[gene_list_m, cells_m, drop = FALSE]
  
  # Process genes for scoring (complete gene set)
  genes_present_score_m <- intersect(score_genes_panel_m, rownames(layer_m))
  if (length(genes_present_score_m)) {
    part_score_m <- layer_m[genes_present_score_m, , drop = FALSE]
    if (!inherits(part_score_m, "dgCMatrix")) part_score_m <- methods::as(part_score_m, "dgCMatrix")
  } else {
    part_score_m <- Matrix::sparseMatrix(i = integer(0), j = integer(0),
                                         dims = c(0L, length(cells_m)),
                                         dimnames = list(character(0), cells_m))
  }
  absent_score_m <- setdiff(score_genes_panel_m, genes_present_score_m)
  if (length(absent_score_m)) {
    zeros_score_m <- Matrix::sparseMatrix(i = integer(0), j = integer(0),
                                          dims = c(length(absent_score_m), length(cells_m)),
                                          dimnames = list(absent_score_m, cells_m))
    part_score_m <- rbind(part_score_m, zeros_score_m)
  }
  raw_parts_score_m[[ly]] <- part_score_m[score_genes_panel_m, cells_m, drop = FALSE]
  
  covered_m <- c(covered_m, cells_m)
  rm(layer_m, part_m, part_score_m)
  message(ly, ": extracted ", length(cells_m), " Mac")
}
if (length(covered_m) != length(cell_ids_m) || !setequal(covered_m, cell_ids_m)) {
  stop("Some Mac not found in counts layers: ", length(setdiff(cell_ids_m, covered_m)), " cells")
}
write_m(do.call(rbind, layer_gene_m), "02_M1_M2_genes_by_counts_layer.csv")
raw_m <- do.call(cbind, raw_parts_m)[gene_list_m, cell_ids_m, drop = FALSE]
rm(raw_parts_m)

# Build scoring matrix (complete gene set)
raw_score_m <- do.call(cbind, raw_parts_score_m)[score_genes_panel_m, cell_ids_m, drop = FALSE]
rm(raw_parts_score_m)

library_sizes_m <- library_sizes_m[cell_ids_m]
if (any(!is.finite(library_sizes_m)) || any(library_sizes_m <= 0)) {
  stop("Invalid total full-panel Xenium counts for some Mac cells.")
}

# Normalized matrix used for the dot plot
if (!inherits(raw_m, "dgCMatrix")) raw_m <- methods::as(raw_m, "dgCMatrix")
log_m <- raw_m %*% Matrix::Diagonal(x = cfg_m$scale_factor / library_sizes_m)
if (!inherits(log_m, "dgCMatrix")) log_m <- methods::as(log_m, "dgCMatrix")
log_m@x <- log1p(log_m@x)

# Normalized matrix used for scoring
if (!inherits(raw_score_m, "dgCMatrix")) raw_score_m <- methods::as(raw_score_m, "dgCMatrix")
log_score_m <- raw_score_m %*% Matrix::Diagonal(x = cfg_m$scale_factor / library_sizes_m)
if (!inherits(log_score_m, "dgCMatrix")) log_score_m <- methods::as(log_score_m, "dgCMatrix")
log_score_m@x <- log1p(log_score_m@x)

marker_info_m$n_Mac_positive <- 0L
marker_info_m$n_Mac_positive[marker_info_m$in_panel] <- as.integer(
  Matrix::rowSums(raw_m > 0)[marker_info_m$gene[marker_info_m$in_panel]])
marker_info_m$in_dotplot <- marker_info_m$in_panel & marker_info_m$n_Mac_positive > 0L
write_m(marker_info_m, "02_M1_M2_panel_coverage_and_detection.csv")

# Bubble plot per gene set; genes in the panel but not detected in any Mac still show 0% (distinguishes absent from undetected).
plot_rows_m <- list()
for (nid in niches_m) {
  idx_m <- which(meta_m$niche == nid)
  plot_rows_m[[nid]] <- data.frame(
    niche = nid, gene = gene_list_m, n_Mac = length(idx_m),
    n_positive = as.integer(Matrix::rowSums(raw_m[, idx_m, drop = FALSE] > 0)),
    mean_log1p_10k = as.numeric(Matrix::rowMeans(log_m[, idx_m, drop = FALSE])),
    stringsAsFactors = FALSE
  )
}
dot_data_m <- do.call(rbind, plot_rows_m)
dot_data_m$pct_positive <- 100 * dot_data_m$n_positive / dot_data_m$n_Mac
dot_data_m$signature <- marker_info_m$signature[match(dot_data_m$gene, marker_info_m$gene)]
dot_data_m$requested <- marker_info_m$requested[match(dot_data_m$gene, marker_info_m$gene)]
dot_data_m$color_z <- NA_real_
for (gene in gene_list_m) {
  idx_m <- which(dot_data_m$gene == gene)
  vals_m <- dot_data_m$mean_log1p_10k[idx_m]
  sd_m <- stats::sd(vals_m)
  dot_data_m$color_z[idx_m] <- if (is.finite(sd_m) && sd_m > 0) {
    (vals_m - mean(vals_m)) / sd_m
  } else rep(0, length(vals_m))
}
dot_data_m$color_z_clipped <- pmax(-1, pmin(1, dot_data_m$color_z))
dot_data_m$niche_name <- unname(niche_labels_m[dot_data_m$niche])
write_m(dot_data_m, "03_Mac_M1_M2_gene_expression_by_niche.csv")

# Scores use the mean log1p(counts per 10k) of the selected panel genes per cell;
# Includes genes not detected (0) in that cell. The two signatures differ in gene number, so absolute M1/M2 scores are not compared.
# Scoring uses the full gene sets (score_gene_sets_full_m), not the curated sets shown in the dot plot
score_gene_sets_m <- lapply(score_gene_sets_full_m, function(g) {
  intersect(g, rownames(assay_m))
})
score_detail_m <- data.frame(
  signature = names(score_gene_sets_m), n_requested = lengths(score_gene_sets_full_m),
  n_panel = lengths(score_gene_sets_m),
  genes_used = vapply(score_gene_sets_m, paste, character(1), collapse = ";")
)
write_m(score_detail_m, "04_M1_M2_score_genes_used.csv")
if (any(lengths(score_gene_sets_m) < 3L)) {
  stop("The panel covers fewer than 3 signature genes, cannot compute scores.")
}
score_cells_m <- do.call(rbind, lapply(names(score_gene_sets_m), function(sig) {
  genes_m <- score_gene_sets_m[[sig]]
  if (length(genes_m) == 1) {
    # single gene: extract that row directly
    score_vals <- as.numeric(log_score_m[genes_m, ])
  } else {
    # multiple genes: compute the column means
    sub_matrix <- log_score_m[genes_m, , drop = FALSE]
    score_vals <- as.numeric(Matrix::colMeans(sub_matrix))
  }
  data.frame(cell_id = cell_ids_m, sample_id = meta_m$sample_id,
             niche = meta_m$niche, signature = sig,
             score = score_vals,
             stringsAsFactors = FALSE)
}))
score_summary_m <- score_cells_m |>
  dplyr::group_by(niche, signature) |>
  dplyr::summarise(n_Mac = dplyr::n(), mean_score = mean(score),
                   median_score = stats::median(score), .groups = "drop")
score_by_sample_m <- score_cells_m |>
  dplyr::group_by(sample_id, niche, signature) |>
  dplyr::summarise(n_Mac = dplyr::n(), mean_score = mean(score),
                   median_score = stats::median(score), .groups = "drop")
score_summary_m$niche_name <- unname(niche_labels_m[score_summary_m$niche])
score_by_sample_m$niche_name <- unname(niche_labels_m[score_by_sample_m$niche])
write_m(score_summary_m, "04_M1_M2_scores_by_niche_pooled.csv")
write_m(score_by_sample_m, "04_M1_M2_scores_by_sample_niche.csv")

# Reference figure style: niches on the y-axis, genes on the x-axis; colored points on the left distinguish spatial labels.
dot_data_m$signature <- factor(dot_data_m$signature, levels = names(marker_sets_m))
dot_data_m$requested <- factor(dot_data_m$requested, levels = marker_info_m$requested)
size_max_m <- max(5, ceiling(max(dot_data_m$pct_positive) / 5) * 5)
size_breaks_m <- pretty(c(0, size_max_m), n = 5)
size_breaks_m <- size_breaks_m[size_breaks_m >= 0 & size_breaks_m <= size_max_m]
p_dot_m <- plot_banksy_niche_markers(
  data = dot_data_m, niche_ids = niches_m, gene_col = "requested",
  group_col = "signature",
  title = "Macrophage M1/M2 and Lipid Metabolism markers across BANKSY niches",
  subtitle = "Xenium counts; dot size = detection rate; color = gene-wise scaled mean expression",
  size_max = size_max_m, size_breaks = size_breaks_m,
  label_width = 3.5, right_width = 23, base_size = 18
)
ggplot2::ggsave(out_m("05_Mac_M1_M2_Lipid_markers_by_niche_dotplot.pdf"),
                p_dot_m, width = 27, height = 7.4)
ggplot2::ggsave(out_m("05_Mac_M1_M2_Lipid_markers_by_niche_dotplot.png"),
                p_dot_m, width = 27, height = 7.4, dpi = 300, limitsize = FALSE)

# Compare M1/M2/Lipid metabolism scores of CN_NECC_Mac (Niche3) vs other niches, with significance testing
score_cells_m$niche_name <- unname(niche_labels_m[score_cells_m$niche])
score_cells_m$group <- ifelse(score_cells_m$niche == "3", "CN_NECC_Mac",
                              "Other Niches")
score_cells_m$group <- factor(score_cells_m$group,
                              levels = c("CN_NECC_Mac", "Other Niches"))

# Wilcoxon rank-sum test for each signature
stat_results_m <- lapply(names(marker_sets_m), function(sig) {
  plot_data <- score_cells_m[score_cells_m$signature == sig, ]
  niche3_scores <- plot_data$score[plot_data$group == "CN_NECC_Mac"]
  other_scores <- plot_data$score[plot_data$group == "Other Niches"]

  test_result <- wilcox.test(niche3_scores, other_scores)

  # compute effect size (median difference)
  median_niche3 <- median(niche3_scores)
  median_other <- median(other_scores)
  delta <- median_niche3 - median_other

  # Significance annotation
  p_val <- test_result$p.value
  sig_label <- ifelse(p_val < 0.001, "***",
                      ifelse(p_val < 0.01, "**",
                             ifelse(p_val < 0.05, "*", "ns")))

  data.frame(
    signature = sig,
    p_value = p_val,
    median_CN_NECC_Mac = median_niche3,
    median_Other = median_other,
    delta_median = delta,
    sig_label = sig_label,
    stringsAsFactors = FALSE
  )
})
stat_summary_m <- do.call(rbind, stat_results_m)
write_m(stat_summary_m, "06_M1_M2_Lipid_scores_Niche3_vs_Others_statistics.csv")

# Create separate violin plots for M1, M2 and Lipid metabolism, with significance annotation
for (sig in names(marker_sets_m)) {
  plot_data <- score_cells_m[score_cells_m$signature == sig, ]
  stat_info <- stat_summary_m[stat_summary_m$signature == sig, ]

  # compute y positions for significance labels
  y_max <- max(plot_data$score)
  y_min <- min(plot_data$score)
  y_range <- y_max - y_min
  annot_y <- y_max + 0.08 * y_range

  # Custom color palette - gradient scheme
  if (sig == "M1") {
    color_niche3 <- "#E53935"  # bright red - M1
    color_other <- "#90CAF9"   # light blue
  } else if (sig == "M2") {
    color_niche3 <- "#43A047"  # green - M2
    color_other <- "#FFB74D"   # orange
  } else {  # Lipid metabolism
    color_niche3 <- "#8E24AA"  # purple - lipid metabolism
    color_other <- "#FFD54F"   # light yellow
  }

  p_violin <- ggplot2::ggplot(plot_data, ggplot2::aes(x = group, y = score, fill = group)) +
    ggplot2::geom_violin(
      scale = "width",
      trim = FALSE,
      linewidth = 0.8,
      alpha = 0.6,
      color = "grey30"
    ) +
    ggplot2::scale_fill_manual(
      values = c("CN_NECC_Mac" = color_niche3, "Other Niches" = color_other)
    ) +
    ggplot2::theme_classic(base_size = 16) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(
        angle = 0,
        hjust = 0.5,
        vjust = 0.5,
        size = 16,
        face = "bold",
        color = "grey20"
      ),
      axis.text.y = ggplot2::element_text(size = 14, color = "grey20"),
      axis.title.y = ggplot2::element_text(size = 16, face = "bold", color = "grey20"),
      axis.title.x = ggplot2::element_blank(),
      axis.line = ggplot2::element_blank(),  # remove axis.line, keep only panel.border
      axis.ticks = ggplot2::element_line(color = "grey20", linewidth = 0.6),
      legend.position = "none",
      plot.title = ggplot2::element_text(
        face = "bold",
        hjust = 0.5,
        size = 18,
        color = "grey20"
      ),
      plot.subtitle = ggplot2::element_text(
        hjust = 0.5,
        size = 13,
        color = "grey40"
      ),
      panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 1.2),
      panel.background = ggplot2::element_blank(),  # make sure the background is blank
      plot.margin = ggplot2::margin(15, 15, 15, 15)
    ) +
    ggplot2::labs(
      title = paste0(sig, " Signature Score"),
      subtitle = paste0(
        "CN_NECC_Mac: median = ", sprintf("%.3f", stat_info$median_CN_NECC_Mac),
        " | Others: median = ", sprintf("%.3f", stat_info$median_Other)
      ),
      y = "Signature score\n(mean log1p 10k)"
    ) +
    ggplot2::scale_y_continuous(
      expand = expansion(mult = c(0, 0.1)),  # no expansion below, 10% above
      limits = c(0, NA)  # Y axis starts at 0; upper limit automatic
    )

  # Add significance annotation
  if (stat_info$sig_label != "ns") {
    p_violin <- p_violin +
      ggplot2::annotate(
        "segment",
        x = 1, xend = 2,
        y = annot_y, yend = annot_y,
        linewidth = 1,
        color = "black"
      ) +
      ggplot2::annotate(
        "segment",
        x = 1, xend = 1,
        y = annot_y, yend = annot_y - 0.02 * y_range,
        linewidth = 1,
        color = "black"
      ) +
      ggplot2::annotate(
        "segment",
        x = 2, xend = 2,
        y = annot_y, yend = annot_y - 0.02 * y_range,
        linewidth = 1,
        color = "black"
      ) +
      ggplot2::annotate(
        "text",
        x = 1.5,
        y = annot_y + 0.04 * y_range,
        label = stat_info$sig_label,
        size = 7,
        fontface = "bold",
        color = "black"
      ) +
      ggplot2::annotate(
        "text",
        x = 1.5,
        y = annot_y + 0.09 * y_range,
        label = sprintf("p = %.2e", stat_info$p_value),
        size = 4,
        color = "grey30"
      )
  } else {
    p_violin <- p_violin +
      ggplot2::annotate(
        "text",
        x = 1.5,
        y = annot_y,
        label = "ns",
        size = 5,
        color = "grey50",
        fontface = "italic"
      )
  }

  # save individual violin plots
  ggplot2::ggsave(
    out_m(paste0("06_Mac_", sig, "_score_Niche3_vs_Others_violin.pdf")),
    p_violin,
    width = 5,
    height = 6
  )

  ggplot2::ggsave(
    out_m(paste0("06_Mac_", sig, "_score_Niche3_vs_Others_violin.png")),
    p_violin,
    width = 5,
    height = 6,
    dpi = 300
  )

  message("  ✓ ", sig, " violin plot saved")
}

message("Done. Results directory: ", normalizePath(cfg_m$output_dir))

