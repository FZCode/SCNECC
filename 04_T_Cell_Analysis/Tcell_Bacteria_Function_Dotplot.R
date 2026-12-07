source("../05_Utilities/BANKSY_Niche_Dotplot_Layout.R",
       encoding = "UTF-8")
project_dir <- normalizePath(file.path(script_dir, ".."))
args <- commandArgs(TRUE)
input_file <- if (length(args)) args[1] else file.path(project_dir, "T_cell", "T_subset_new.rds")
bacteria_file <- file.path(project_dir, "all_celltype_bacteria.rds")
out_dir <- file.path(script_dir, "Tcell_Bacteria_Function_results")
if (!file.exists(input_file)) stop("T cell object not found: ", input_file)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
save_csv <- function(x, name) utils::write.csv(x, file.path(out_dir, name), row.names = FALSE, na = "")

subtypes <- c("IL7R Naive T", "GNLY Cytotoxic T", "FOXP3 Treg")
statuses <- c("Bacteria-positive", "Bacteria-free")
status_colors <- c(
  "Bacteria-positive" ="#7A142C" ,  # green
  "Bacteria-free"     = "#6B705C"   # golden yellow
)
# Gene sets form the dot plot facets; genes absent from the panel go into the coverage table, so unmeasured is not mistaken for low expression.
gene_sets <- list(
  "Naive / memory" = c("SELL", "TCF7", "IL7R","CCR7"),
  "Cytotoxicity" = c("GZMK","GNLY", "NKG7", "PRF1","GZMH", "GZMB"),
  "Treg" = c("FOXP3", "IL2RA", "TGFB1"),
  "Exhaustion" = c("PDCD1", "LAG3", "HAVCR2", "TOX")
)
gene_table <- data.frame(function_group = rep(names(gene_sets), lengths(gene_sets)),
                         gene = unlist(gene_sets, use.names = FALSE), stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(gene_table$gene))

obj <- T_subset_new
if (!inherits(obj, "Seurat") || !"subtype" %in% colnames(obj[[]])) stop("A Seurat object with a subtype column is required.")
meta <- obj[[]]
cells <- rownames(meta)[!is.na(meta$subtype) & as.character(meta$subtype) %in% subtypes]
if (!length(cells)) stop("None of the three specified T cell subtypes were found.")

status <- as.character(meta[cells, "bacteria_status"])
if (anyNA(status) || !all(status %in% statuses)) stop("bacteria_status of the target T cells has missing or unknown categories.")
meta_t <- data.frame(cell_id = cells, subtype = as.character(meta[cells, "subtype"]),
                     bacteria_status = status, stringsAsFactors = FALSE)
groups <- as.vector(t(outer(subtypes, statuses, paste, sep = " | ")))
meta_t$group <- paste(meta_t$subtype, meta_t$bacteria_status, sep = " | ")
counts <- as.data.frame(table(subtype = factor(meta_t$subtype, levels = subtypes),
                              bacteria_status = factor(meta_t$bacteria_status, levels = statuses)),
                        stringsAsFactors = FALSE)
names(counts)[3] <- "n_cells"
save_csv(counts, "01_subtype_bacteria_cell_counts.csv")
if (any(counts$n_cells == 0)) stop("At least one group has no cells; cannot draw the 6-row control dot plot.")
message("Target subtype counts: ", paste(paste(counts$subtype, counts$bacteria_status, counts$n_cells, sep = ": "), collapse = "; "))
if (any(counts$n_cells < 10)) warning("Some groups have fewer than 10 cells; the FOXP3 Treg-positive group is exploratory only.")

# Left side shows subtype names only; the bacterial status for each color is explained in the legend on the right.
labels <- stats::setNames(
  as.character(counts$subtype),
  paste(counts$subtype, counts$bacteria_status, sep = " | ")
)
colors <- stats::setNames(
  unname(status_colors[as.character(counts$bacteria_status)]),
  names(labels)
)
row_statuses <- stats::setNames(
  as.character(counts$bacteria_status),
  names(labels)
)

assay_name <- if ("RNA" %in% SeuratObject::Assays(obj)) "RNA" else SeuratObject::DefaultAssay(obj)
assay <- obj[[assay_name]]
layer_names <- grep("^counts(\\.|$)", SeuratObject::Layers(assay), value = TRUE)
if (!length(layer_names)) stop("assay ", assay_name, " is missing the counts layer.")
gene_table$in_assay <- gene_table$gene %in% rownames(assay)
save_csv(gene_table, "02_function_genes_assay_availability.csv")
genes <- gene_table$gene[gene_table$in_assay]
if (!length(genes)) stop("None of the specified genes are in the ", assay_name, " assay.")
message("Panel check: ", length(genes), "/", nrow(gene_table), " genes; assay = ", assay_name)

detected <- matrix(0, length(genes), length(groups), dimnames = list(genes, groups))
sum_log <- detected
n_group <- stats::setNames(integer(length(groups)), groups)
covered <- character()
layer_info <- list()
for (ly in layer_names) {
  ly_cells <- intersect(cells, SeuratObject::Cells(assay, layer = ly))
  if (!length(ly_cells)) next
  if (any(ly_cells %in% covered)) stop("Cells appear in more than one counts layer: ", ly)
  mat <- SeuratObject::LayerData(obj, assay = assay_name, layer = ly, cells = ly_cells)
  if (!setequal(colnames(mat), ly_cells)) stop("Cells returned by the counts layer are incomplete: ", ly)
  mat <- mat[, ly_cells, drop = FALSE]
  lib <- Matrix::colSums(mat)
  if (any(!is.finite(lib)) || any(lib <= 0)) stop("Cells with invalid total counts: ", ly)
  available <- intersect(genes, rownames(mat))
  layer_info[[ly]] <- data.frame(layer = ly, gene = genes, in_layer = genes %in% available)
  if (length(available) != length(genes)) stop("Some genes are missing from the counts layer, cannot compute consistently: ", ly)
  for (grp in groups) {
    selected <- ly_cells[meta_t$group[match(ly_cells, meta_t$cell_id)] == grp]
    if (!length(selected)) next
    n_group[grp] <- n_group[grp] + length(selected)
    x <- mat[genes, selected, drop = FALSE]
    detected[, grp] <- detected[, grp] + Matrix::rowSums(x > 0)
    x_norm <- x %*% Matrix::Diagonal(x = 10000 / lib[selected])
    if (!inherits(x_norm, "dgCMatrix")) x_norm <- methods::as(x_norm, "dgCMatrix")
    x_norm@x <- log1p(x_norm@x)
    sum_log[, grp] <- sum_log[, grp] + Matrix::rowSums(x_norm)
  }
  covered <- c(covered, ly_cells)
  rm(mat)
  message(ly, ": ", length(ly_cells), " target T cells")
}
if (!setequal(covered, cells) || any(n_group == 0)) stop("Not all target T cells are in a valid counts layer.")
save_csv(do.call(rbind, layer_info), "02_function_genes_by_counts_layer.csv")

summary <- expand.grid(gene = genes, niche = groups, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
summary$function_group <- gene_table$function_group[match(summary$gene, gene_table$gene)]
summary$subtype <- meta_t$subtype[match(summary$niche, meta_t$group)]
summary$bacteria_status <- meta_t$bacteria_status[match(summary$niche, meta_t$group)]
summary$n_cells <- unname(n_group[summary$niche])
summary$n_positive <- as.integer(detected[cbind(summary$gene, summary$niche)])
summary$pct_positive <- 100 * summary$n_positive / summary$n_cells
summary$mean_log1p_10k <- sum_log[cbind(summary$gene, summary$niche)] / summary$n_cells
# Keep the original colour rule: each gene is scaled across all displayed rows; do not read the colour as a statistical test.
summary$color_z <- 0
for (g in genes) {
  ix <- which(summary$gene == g)
  v <- summary$mean_log1p_10k[ix]
  if (is.finite(stats::sd(v)) && stats::sd(v) > 0) summary$color_z[ix] <- (v - mean(v)) / stats::sd(v)
}
summary$color_z_clipped <- pmax(-1, pmin(1, summary$color_z))
save_csv(summary, "03_function_gene_expression_by_subtype_status.csv")

summary$gene <- factor(summary$gene, levels = gene_table$gene)
summary$function_group <- factor(summary$function_group, levels = names(gene_sets))
size_max <- max(5, ceiling(max(summary$pct_positive) / 2) * 2)
size_breaks <- pretty(c(0, size_max), n = 5)
size_breaks <- size_breaks[size_breaks >= 0 & size_breaks <= size_max]
p <- plot_banksy_niche_markers(
  data = summary, niche_ids = groups, gene_col = "gene", group_col = "function_group",
  size_max = size_max, size_breaks = size_breaks,
  label_width = 4, right_width = 17, base_size = 14,
  row_labels = labels, row_colors = colors,
  row_statuses = row_statuses, status_colors = status_colors,
  row_header = "T cell subtype", label_size = 5.8
)

ggplot2::ggsave("04_Tcell_bacteria_function_dotplot.pdf", p, width = 15, height = 6)
ggplot2::ggsave("04_Tcell_bacteria_function_dotplot.png", p, width = 15, height = 6, dpi = 300)
