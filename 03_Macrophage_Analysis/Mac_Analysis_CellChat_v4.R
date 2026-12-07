# ============================================================
# Intra-niche cell-cell communication analysis with CellChat v2 (Xenium + BANKSY)
# v4: unified scale.distance so communication probabilities are comparable across niches
# ============================================================
# Input: the object written by BANKSY_Niche_CrossSample_Fixed.R
#   Xenium assay: counts / data after JoinLayers (LogNormalize, scale 1e4)
#   meta: sample_id, subtype_merged, banksy_niche, spatial_x, spatial_y (μm)
# Methods:
#   1. Stratify by banksy_niche and build a separate CellChat object for each niche (datatype = "spatial")
#   2. Drop cell types with fewer than min_cells cells in that niche
#   3. meta$samples distinguishes samples; between-group distances are computed within each sample and averaged
#   4. truncatedMean(trim = 0.05); interaction.range = 250 μm; contact.range = 10 μm
#   5. p values from nboot = 100 permutations; filterCommunication(min.cells = 10); p < 0.05
#   6. Global Top5 L-R pairs -> alluvial plot (Niche -> L-R -> Receiver)
#   7. All niches share one scale.distance (max of the values needed per niche)

suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(CellChat)
  library(Matrix); library(RANN)
  library(ggplot2); library(dplyr); library(tidyr); library(ggalluvial)
})

CFG <- list(
  input_file = "C:/WorkStation/Station1/Project8_NECC/Space/BANKSY_results_cross_sample/subtype_new_combined_BANKSY_niche.rds",
  output_dir = "C:/WorkStation/Station1/Project8_NECC/Space/Mac_Analysis_CellChat_v4_Results",
  sample_col = "sample_id", celltype_col = "subtype_merged", niche_col = "banksy_niche",
  x_col = "spatial_x", y_col = "spatial_y",
  tumor_label = "SCNECC", mac_label = "Mac", t_label = "T cell",
  min_cells = 10,
  max_cells_per_type = 3000,
  db_search = c("Secreted Signaling", "ECM-Receptor", "Cell-Cell Contact"),
  trim = 0.05, nboot = 100,
  interaction_range = 250,
  contact_range = 10,
  spot_tol = 5,
  scale_distance = NULL,  # NULL = use the maximum of the values required by each niche
  pval_thresh = 0.05,
  top_n_pairs = 5,
  focus_niche = "3",
  seed = 42
)

niche_labels <- c("0" = "CN_NECC1", "1" = "CN_NECC2", "2" = "CN_NECC_CAF",
                  "3" = "CN_NECC_Mac", "4" = "CN_NECC_Immune",
                  "5" = "CN_NECC_End", "6" = "CN_NECC_SCC")
niche_colors <- c(CN_NECC1 = "#D73A38", CN_NECC2 = "#F2A541", CN_NECC_CAF = "#435DAB",
                  CN_NECC_Mac = "#D6BB38", CN_NECC_Immune = "#42A56D",
                  CN_NECC_End = "#43AEC3", CN_NECC_SCC = "#9B65AD")
niche_name <- function(id) ifelse(id %in% names(niche_labels), niche_labels[id], paste0("Niche_", id))

dir.create(CFG$output_dir, showWarnings = FALSE, recursive = TRUE)
out <- function(f) file.path(CFG$output_dir, f)
write_out <- function(x, f) {
  ok <- tryCatch({ utils::write.csv(x, out(f), row.names = FALSE, fileEncoding = "UTF-8"); TRUE },
                 error = function(e) FALSE, warning = function(w) FALSE)
  if (!ok) {
    f2 <- sub("\\.csv$", paste0("_", format(Sys.time(), "%H%M%S"), ".csv"), f)
    utils::write.csv(x, out(f2), row.names = FALSE, fileEncoding = "UTF-8")
    warning(f, " is in use (it may be open in Excel), saved as ", f2, call. = FALSE)
    f <- f2
  }
  message("Saved: ", f)
}
safe_name <- function(x) gsub("[^A-Za-z0-9_]+", "_", x)
set.seed(CFG$seed)
options(future.globals.maxSize = 32 * 1024^3)
future::plan("sequential")

# ============================================================
# 1. Read the object and pull the data layer, meta and coordinates in one go
# ============================================================
message("Reading object: ", CFG$input_file)
if (!file.exists(CFG$input_file)) stop("Input file not found: ", CFG$input_file)
obj <- readRDS(CFG$input_file)
if (!"Xenium" %in% Assays(obj)) stop("No Xenium assay in the object.")

meta_all <- obj[[]]
need_cols <- c(CFG$sample_col, CFG$celltype_col, CFG$niche_col, CFG$x_col, CFG$y_col)
miss_cols <- setdiff(need_cols, colnames(meta_all))
if (length(miss_cols)) stop("meta.data is missing columns: ", paste(miss_cols, collapse = ", "),
                            "\nExisting columns: ", paste(colnames(meta_all), collapse = ", "))

layers_x <- Layers(obj[["Xenium"]])
if ("data" %in% layers_x) {
  expr_all <- LayerData(obj, assay = "Xenium", layer = "data")
  message("Using the Xenium data layer (LogNormalize)")
} else {
  obj <- JoinLayers(obj, assay = "Xenium")
  obj <- NormalizeData(obj, assay = "Xenium", normalization.method = "LogNormalize",
                       scale.factor = 10000, verbose = FALSE)
  expr_all <- LayerData(obj, assay = "Xenium", layer = "data")
  message("Re-ran LogNormalize from counts")
}
if (!inherits(expr_all, "dgCMatrix")) expr_all <- methods::as(expr_all, "dgCMatrix")

cell_meta <- data.frame(
  cell = colnames(obj),
  sample = as.character(meta_all[colnames(obj), CFG$sample_col]),
  celltype = as.character(meta_all[colnames(obj), CFG$celltype_col]),
  niche = as.character(meta_all[colnames(obj), CFG$niche_col]),
  x = as.numeric(meta_all[colnames(obj), CFG$x_col]),
  y = as.numeric(meta_all[colnames(obj), CFG$y_col]),
  row.names = colnames(obj), stringsAsFactors = FALSE
)
rm(obj, meta_all); invisible(gc())

bad_cell <- is.na(cell_meta$sample) | is.na(cell_meta$celltype) | is.na(cell_meta$niche) |
  !is.finite(cell_meta$x) | !is.finite(cell_meta$y)
if (any(bad_cell)) {
  warning("Removing ", sum(bad_cell), " cells with missing annotation or coordinates")
  cell_meta <- cell_meta[!bad_cell, , drop = FALSE]
}
message("Number of cells: ", nrow(cell_meta), "; Samples: ", paste(unique(cell_meta$sample), collapse = ", "))
print(table(Niche = cell_meta$niche, CellType = cell_meta$celltype))

sample_levels <- sort(unique(cell_meta$sample))
x_span <- diff(range(cell_meta$x)) + 10 * CFG$interaction_range
cell_meta$x_cc <- cell_meta$x + (match(cell_meta$sample, sample_levels) - 1) * x_span
cell_meta$y_cc <- cell_meta$y

# ============================================================
# 2. Helper functions
# ============================================================
downsample_niche <- function(cm, cap) {
  if (!is.finite(cap)) return(rownames(cm))
  keep <- character(0)
  for (ct in unique(cm$celltype)) {
    ct_cells <- rownames(cm)[cm$celltype == ct]
    if (length(ct_cells) <= cap) { keep <- c(keep, ct_cells); next }
    near_d <- setNames(rep(Inf, length(ct_cells)), ct_cells)
    for (s in unique(cm[ct_cells, "sample"])) {
      q <- ct_cells[cm[ct_cells, "sample"] == s]
      ref <- rownames(cm)[cm$sample == s & cm$celltype != ct]
      if (!length(ref)) next
      nn <- RANN::nn2(as.matrix(cm[ref, c("x", "y")]), as.matrix(cm[q, c("x", "y")]), k = 1)
      near_d[q] <- nn$nn.dists[, 1]
    }
    near <- names(near_d)[near_d <= CFG$interaction_range]
    far <- setdiff(ct_cells, near)
    pick <- if (length(near) >= cap) sample(near, cap) else
      c(near, sample(far, cap - length(near)))
    keep <- c(keep, pick)
  }
  keep
}

# ============================================================
# 3. Ligand-receptor database
# ============================================================
db_use <- subsetDB(CellChatDB.human, search = CFG$db_search, key = "annotation")
db_genes <- tryCatch(unique(CellChat::extractGene(db_use)),
                     error = function(e) rownames(expr_all))
message("CellChatDB.human subset: ", paste(CFG$db_search, collapse = " / "),
        "; L-R pairs: ", nrow(db_use$interaction))
panel_genes <- rownames(expr_all)
message("Xenium panel genes: ", length(panel_genes), ", of which those present in CellChatDB: ",
        length(intersect(panel_genes, db_genes)), " genes")
expr_all <- expr_all[intersect(panel_genes, db_genes), , drop = FALSE]
invisible(gc())

# ============================================================
# 4. Run CellChat for each niche separately (two stages: precompute the scale first, then run them together)
# ============================================================
message("CellChat version: ", utils::packageVersion("CellChat"))
make_spatial_factors <- function(lv) {
  data.frame(ratio = rep(1, length(lv)), tol = rep(CFG$spot_tol, length(lv)), row.names = lv)
}
use_presto <- requireNamespace("presto", quietly = TRUE)

# Compute the minimum scale.distance required for a given niche
compute_scale_for_niche <- function(nid) {
  cm <- cell_meta[cell_meta$niche == nid, , drop = FALSE]
  ct_n <- table(cm$celltype)
  keep_ct <- names(ct_n)[ct_n > CFG$min_cells]
  if (length(keep_ct) < 2) return(NA_real_)
  cm <- cm[cm$celltype %in% keep_ct, , drop = FALSE]
  cm <- cm[downsample_niche(cm, CFG$max_cells_per_type), , drop = FALSE]
  
  meta_cc <- data.frame(labels = factor(cm$celltype, levels = sort(keep_ct)),
                        samples = factor(cm$sample), row.names = rownames(cm))
  locs <- as.matrix(cm[, c("x_cc", "y_cc")])
  
  cc <- createCellChat(object = expr_all[, rownames(cm), drop = FALSE], meta = meta_cc,
                       group.by = "labels", datatype = "spatial", coordinates = locs,
                       spatial.factors = make_spatial_factors(levels(meta_cc$samples)))
  
  meta_t <- data.frame(group = cc@idents, samples = cc@meta$samples,
                       row.names = rownames(cc@meta))
  sf <- cc@images$spatial.factors
  res <- CellChat:::computeRegionDistance(
    coordinates = cc@images$coordinates, meta = meta_t,
    interaction.range = CFG$interaction_range,
    ratio = sf$ratio, tol = sf$tol, k.min = 10,
    contact.dependent = TRUE, contact.range = CFG$contact_range, contact.knn.k = NULL)
  d <- res$d.spatial
  diag(d) <- NaN
  d_min <- suppressWarnings(min(d, na.rm = TRUE))
  if (!is.finite(d_min) || d_min <= 0) return(0.01)
  1.5 / d_min
}

# Stage 1: compute scale.distance for each niche
niches <- sort(unique(cell_meta$niche))
niches <- niches[order(suppressWarnings(as.numeric(niches)), niches)]
message("\n========== Stage 1: precompute scale.distance for each niche ==========")
scale_per_niche <- setNames(rep(NA_real_, length(niches)), niches)
for (nid in niches) {
  message("Niche ", nid, " (", niche_name(nid), "): precomputing scale.distance")
  scale_per_niche[nid] <- tryCatch(compute_scale_for_niche(nid),
                                   error = function(e) { message("  Failed: ", conditionMessage(e)); NA_real_ })
  if (is.finite(scale_per_niche[nid])) message("  requires scale.distance >= ", signif(scale_per_niche[nid], 3))
  invisible(gc())
}

# Unify scale.distance: take the maximum of the values required by all niches
scale_global <- if (is.null(CFG$scale_distance)) {
  valid_scales <- scale_per_niche[is.finite(scale_per_niche)]
  if (length(valid_scales) == 0) {
    warning("Scale computation failed for all niches, using default 0.1")
    0.1
  } else {
    max(valid_scales)
  }
} else {
  CFG$scale_distance
}
message("\n========== Unified scale.distance = ", signif(scale_global, 3), " ==========\n")

# Stage 2: run CellChat with the unified scale.distance
run_niche <- function(nid, sd_global) {
  cm <- cell_meta[cell_meta$niche == nid, , drop = FALSE]
  ct_n <- table(cm$celltype)
  keep_ct <- names(ct_n)[ct_n > CFG$min_cells]
  if (length(keep_ct) < 2) { message("  Fewer than 2 valid cell types, skipping"); return(NULL) }
  cm <- cm[cm$celltype %in% keep_ct, , drop = FALSE]
  cm <- cm[downsample_niche(cm, CFG$max_cells_per_type), , drop = FALSE]
  message("  Cells included: ", nrow(cm), " (", paste(names(table(cm$celltype)),
          table(cm$celltype), sep = "=", collapse = ", "), ")")

  meta_cc <- data.frame(labels = factor(cm$celltype, levels = sort(keep_ct)),
                        samples = factor(cm$sample), row.names = rownames(cm))
  locs <- as.matrix(cm[, c("x_cc", "y_cc")])

  cc <- createCellChat(object = expr_all[, rownames(cm), drop = FALSE], meta = meta_cc,
                       group.by = "labels", datatype = "spatial", coordinates = locs,
                       spatial.factors = make_spatial_factors(levels(meta_cc$samples)))
  cc@DB <- db_use
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc, do.fast = use_presto)
  cc <- identifyOverExpressedInteractions(cc, variable.both = FALSE)

  message("  scale.distance = ", signif(sd_global, 3), " (unified value)")
  cc <- computeCommunProb(cc, type = "truncatedMean", trim = CFG$trim,
                          nboot = CFG$nboot, seed.use = CFG$seed,
                          distance.use = TRUE, interaction.range = CFG$interaction_range,
                          scale.distance = sd_global, contact.dependent = TRUE,
                          contact.range = CFG$contact_range)
  cc <- filterCommunication(cc, min.cells = CFG$min_cells)
  cc <- computeCommunProbPathway(cc, thresh = CFG$pval_thresh)
  cc <- aggregateNet(cc, thresh = CFG$pval_thresh)
  cc@options$run_info <- list(niche = nid, scale_distance = sd_global,
                              n_cells_total = sum(cell_meta$niche == nid))
  cc
}

cellchat_list <- list(); lr_list <- list(); pw_list <- list(); run_log <- list()
message("========== Stage 2: run CellChat (unified scale.distance) ==========")
for (nid in niches) {
  nm <- niche_name(nid)
  message("\n---------- Niche ", nid, " (", nm, ") ----------")
  t0 <- Sys.time()
  cc <- tryCatch(run_niche(nid, scale_global), error = function(e) {
    message("  CellChat failed: ", conditionMessage(e)); NULL
  })
  status <- if (is.null(cc)) "skipped/failed" else "ok"
  n_lr <- 0
  if (!is.null(cc)) {
    cellchat_list[[nid]] <- cc
    lr <- tryCatch(subsetCommunication(cc, thresh = CFG$pval_thresh),
                   error = function(e) data.frame())
    if (NROW(lr) > 0) {
      lr$niche <- nid; lr$niche_name <- nm
      lr_list[[nid]] <- lr; n_lr <- nrow(lr)
    }
    pw <- tryCatch(subsetCommunication(cc, slot.name = "netP", thresh = CFG$pval_thresh),
                   error = function(e) data.frame())
    if (NROW(pw) > 0) { pw$niche <- nid; pw$niche_name <- nm; pw_list[[nid]] <- pw }
    message("  Significant L-R communication: ", n_lr, " pairs")
  }
  run_log[[nid]] <- data.frame(
    niche = nid, niche_name = nm, n_cells_niche = sum(cell_meta$niche == nid),
    n_cells_used = if (is.null(cc)) NA_integer_ else ncol(cc@data),
    scale_distance = scale_global,
    n_sig_LR = n_lr, status = status,
    minutes = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
  )
  invisible(gc())
}
write_out(do.call(rbind, run_log), "00_CellChat_run_log.csv")
saveRDS(cellchat_list, out("CellChat_objects_by_niche.rds"))
if (!length(lr_list)) stop("No significant communication in any niche; see 00_CellChat_run_log.csv")

lr_all <- bind_rows(lr_list)
write_out(lr_all, "01_All_Niche_LR_Communications.csv")
pw_all <- bind_rows(pw_list)
if (nrow(pw_all)) write_out(pw_all, "01_All_Niche_Pathway_Communications.csv")

# ============================================================
# 5. Global Top5 L-R pairs
# ============================================================
comm_types <- data.frame(
  key = c("Mac_to_Tumor", "Mac_to_Tcell", "Tumor_to_Tcell", "Tumor_to_Mac"),
  sender = c(CFG$mac_label, CFG$mac_label, CFG$tumor_label, CFG$tumor_label),
  receiver = c(CFG$tumor_label, CFG$t_label, CFG$t_label, CFG$mac_label),
  title = c("Mac to Tumor", "Mac to T cell", "Tumor to T cell", "Tumor to Mac"),
  stringsAsFactors = FALSE
)
n_niche_run <- length(cellchat_list)
top_list <- list(); river_list <- list()
for (i in seq_len(nrow(comm_types))) {
  ct <- comm_types[i, ]
  sub <- lr_all %>% filter(source == ct$sender, target == ct$receiver)
  if (!nrow(sub)) { message(ct$title, ": no significant communication"); next }
  top <- sub %>%
    group_by(interaction_name, interaction_name_2, ligand, receptor, pathway_name) %>%
    summarise(mean_prob = sum(prob) / n_niche_run, max_prob = max(prob),
              n_niches = n_distinct(niche),
              niches = paste(sort(unique(niche_name)), collapse = ";"), .groups = "drop") %>%
    arrange(desc(mean_prob)) %>% slice_head(n = CFG$top_n_pairs) %>%
    mutate(comm_type = ct$key, sender = ct$sender, receiver = ct$receiver)
  top_list[[ct$key]] <- top
  river_list[[ct$key]] <- sub %>%
    filter(interaction_name %in% top$interaction_name) %>%
    transmute(comm_type = ct$key, niche, niche_name, sender = source, receiver = target,
              interaction = trimws(interaction_name_2), ligand, receptor, pathway_name,
              prob, pval)
}
top_all <- bind_rows(top_list); river_all <- bind_rows(river_list)
if (nrow(top_all)) write_out(top_all, "02_Top_LR_Pairs_Global.csv")
if (nrow(river_all)) write_out(river_all, "03_River_Plot_Data.csv")

# ============================================================
# 6. Alluvial plot
# ============================================================
fill_cols <- niche_colors
extra_n <- setdiff(unique(lr_all$niche_name), names(fill_cols))
if (length(extra_n)) fill_cols <- c(fill_cols, setNames(grDevices::hcl.colors(length(extra_n)), extra_n))

river_theme <- theme_classic(base_size = 10) + theme(
  legend.position = "right", legend.title = element_text(size = 9, face = "bold"),
  legend.text = element_text(size = 8), legend.key.size = unit(0.4, "cm"),
  axis.line = element_blank(), axis.ticks = element_blank(),
  axis.text.x = element_text(size = 9, face = "bold", color = "black"),
  axis.text.y = element_blank(), axis.title = element_blank(),
  plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
  plot.subtitle = element_text(size = 9, hjust = 0.5, color = "grey30"),
  plot.background = element_rect(fill = "white", color = NA),
  plot.margin = margin(10, 10, 10, 10)
)
save_plot <- function(p, base, w, h) {
  save_one <- function(ext, ...) {
    f <- out(paste0(base, ext))
    ok <- tryCatch({ ggsave(f, p, width = w, height = h, ...); TRUE },
                   error = function(e) FALSE)
    if (!ok) {
      f2 <- out(paste0(base, "_", format(Sys.time(), "%H%M%S"), ext))
      ggsave(f2, p, width = w, height = h, ...)
      warning(basename(f), " is in use (possibly open in another program); saved as ", basename(f2),
              call. = FALSE)
    }
  }
  save_one(".pdf", device = cairo_pdf)
  save_one(".png", dpi = 600, bg = "white")
  message("Saved: ", base, ".pdf/.png")
}

for (i in seq_len(nrow(comm_types))) {
  ct <- comm_types[i, ]
  rd <- river_all %>% filter(comm_type == ct$key) %>% mutate(freq = prob * 100)
  if (!nrow(rd)) next
  rd$niche_name <- factor(rd$niche_name, levels = intersect(names(fill_cols), unique(rd$niche_name)))
  p <- ggplot(rd, aes(axis1 = niche_name, axis2 = interaction, y = freq)) +
    geom_alluvium(aes(fill = niche_name), width = 1/8, alpha = 0.7, color = "white", linewidth = 0.3) +
    geom_stratum(width = 1/8, fill = "white", color = "black", linewidth = 0.8) +
    geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 2.8, fontface = "bold") +
    scale_x_discrete(limits = c("Niche", "Interaction"), expand = c(0.1, 0.05)) +
    scale_fill_manual(values = fill_cols, name = "Spatial Niche") +
    river_theme +
    labs(title = paste0(ct$title, " Communication (CellChat)"),
         subtitle = paste0("Top", CFG$top_n_pairs, " L-R pairs, p < ", CFG$pval_thresh,
                           "; flow width = communication probability"))
  save_plot(p, paste0("04_river_plot_", tolower(ct$key)), 10, 10)
}

if (nrow(river_all)) {
  rd <- river_all %>% mutate(freq = prob * 100)
  rd$niche_name <- factor(rd$niche_name, levels = intersect(names(fill_cols), unique(rd$niche_name)))
  p <- ggplot(rd, aes(axis1 = niche_name, axis2 = sender, axis3 = interaction,
                      axis4 = receiver, y = freq)) +
    geom_alluvium(aes(fill = niche_name), width = 1/10, alpha = 0.7, color = "white", linewidth = 0.2) +
    geom_stratum(width = 1/10, fill = "white", color = "black", linewidth = 0.6) +
    geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 2.4, fontface = "bold") +
    scale_x_discrete(limits = c("Niche", "Sender", "Interaction", "Receiver"), expand = c(0.08, 0.05)) +
    scale_fill_manual(values = fill_cols, name = "Spatial Niche") +
    river_theme + labs(title = "Mac / Tumor / T cell Communication Across Niches (CellChat)")
  save_plot(p, "05_river_plot_combined", 12, 12)
}

# ============================================================
# 7. Heatmap
# ============================================================
all_niche_names <- vapply(names(cellchat_list), niche_name, character(1))
for (i in seq_len(nrow(comm_types))) {
  ct <- comm_types[i, ]
  rd <- river_all %>% filter(comm_type == ct$key)
  if (!nrow(rd)) next
  hm <- expand.grid(niche_name = all_niche_names, interaction = unique(rd$interaction),
                    stringsAsFactors = FALSE) %>%
    left_join(rd %>% select(niche_name, interaction, prob, pval),
              by = c("niche_name", "interaction")) %>%
    mutate(prob = ifelse(is.na(prob), 0, prob),
           label = ifelse(prob > 0, formatC(prob, format = "e", digits = 1), ""),
           niche_name = factor(niche_name, levels = all_niche_names))
  p <- ggplot(hm, aes(niche_name, interaction, fill = prob)) +
    geom_tile(color = "grey70") +
    geom_text(aes(label = label), size = 2.5) +
    scale_fill_gradient(low = "white", high = "#B2182B", name = "Comm. prob") +
    theme_classic(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.title = element_blank()) +
    labs(title = paste0(ct$title, ": Top", CFG$top_n_pairs, " L-R pairs (CellChat)"))
  save_plot(p, paste0("06_heatmap_", tolower(ct$key)), 8, 5)
}

if (nrow(pw_all)) {
  pw_sum <- pw_all %>% group_by(niche_name, pathway_name) %>%
    summarise(total_prob = sum(prob), n_pairs = n(), .groups = "drop")
  write_out(pw_sum, "07_Pathway_Summary_by_Niche.csv")
  top_pw <- pw_sum %>% group_by(pathway_name) %>% summarise(s = sum(total_prob)) %>%
    arrange(desc(s)) %>% slice_head(n = 30) %>% pull(pathway_name)
  pd <- pw_sum %>% filter(pathway_name %in% top_pw) %>%
    group_by(pathway_name) %>% mutate(rel = total_prob / max(total_prob)) %>% ungroup() %>%
    mutate(niche_name = factor(niche_name, levels = all_niche_names),
           pathway_name = factor(pathway_name, levels = rev(top_pw)))
  p <- ggplot(pd, aes(niche_name, pathway_name, fill = rel)) +
    geom_tile(color = "grey70") +
    scale_fill_gradient(low = "white", high = "#2166AC", name = "Relative\nstrength") +
    theme_classic(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.title = element_blank()) +
    labs(title = "Top30 signaling pathways across niches (row-scaled)")
  save_plot(p, "07_pathway_heatmap_across_niches", 7, 9)
}

# ============================================================
# 8. CellChat built-in plots
# ============================================================
if (CFG$focus_niche %in% names(cellchat_list)) {
  cc <- cellchat_list[[CFG$focus_niche]]
  fn <- safe_name(niche_name(CFG$focus_niche))
  try({
    pdf(out(paste0("08_circle_", fn, ".pdf")), width = 12, height = 6)
    par(mfrow = c(1, 2), xpd = TRUE)
    gs <- as.numeric(table(cc@idents))
    netVisual_circle(cc@net$count, vertex.weight = gs, weight.scale = TRUE,
                     label.edge = FALSE, title.name = "Number of interactions")
    netVisual_circle(cc@net$weight, vertex.weight = gs, weight.scale = TRUE,
                     label.edge = FALSE, title.name = "Interaction strength")
    dev.off()
  }, silent = FALSE)
  grp <- levels(cc@idents)
  src <- intersect(c(CFG$mac_label, CFG$tumor_label), grp)
  tgt <- intersect(c(CFG$mac_label, CFG$tumor_label, CFG$t_label), grp)
  if (length(src) && length(tgt)) try({
    p <- netVisual_bubble(cc, sources.use = src, targets.use = tgt,
                          remove.isolate = TRUE, thresh = CFG$pval_thresh, angle.x = 45)
    ggsave(out(paste0("08_bubble_", fn, ".pdf")), p, width = 10, height = 12)
  }, silent = FALSE)
  if (length(cc@netP$pathways)) try({
    pdf(out(paste0("08_spatial_", fn, "_", cc@netP$pathways[1], ".pdf")), width = 8, height = 8)
    smp_use <- names(which.max(table(cc@meta$samples)))
    print(netVisual_aggregate(cc, signaling = cc@netP$pathways[1], layout = "spatial",
                              sample.use = smp_use, edge.width.max = 2, vertex.size.max = 1,
                              alpha.image = 0.2, vertex.label.cex = 3.5))
    dev.off()
  }, silent = FALSE)
}

# ============================================================
# 9. Methods notes
# ============================================================
writeLines(c(
  "CellChat cell communication analysis (niche-stratified, v4: unified scale.distance)",
  paste0("CellChat version: ", as.character(utils::packageVersion("CellChat"))),
  "Expression matrix: Xenium data layer (LogNormalize, scale.factor = 1e4)",
  paste0("Grouping: ", CFG$celltype_col, "; stratification: ", CFG$niche_col),
  paste0("Database: CellChatDB.human (", paste(CFG$db_search, collapse = " / "), ")"),
  paste0("computeCommunProb: truncatedMean, trim = ", CFG$trim, ", nboot = ", CFG$nboot,
         ", interaction.range = ", CFG$interaction_range, " μm, contact.range = ",
         CFG$contact_range, " μm"),
  paste0("All niches use a unified scale.distance = ", signif(scale_global, 3),
         "(taking the maximum of the per-niche values so that communication probabilities are comparable across niches)"),
  "meta$samples distinguishes samples; between-group distances are computed within each section",
  paste0("Cell types with ≤ ", CFG$min_cells, " cells within a niche are excluded; filterCommunication(min.cells = ",
         CFG$min_cells, "); significance p < ", CFG$pval_thresh),
  paste0("Cell types with more than ", CFG$max_cells_per_type, " cells are downsampled (prioritizing ",
         CFG$interaction_range, " μm had an atypical neighboring cell), seed = ", CFG$seed),
  paste0("Alluvial plot: for each Sender→Receiver pair, the Top", CFG$top_n_pairs, " L-R pairs with the highest mean communication probability across niches"),
  paste0("Completed at: ", format(Sys.time()))
), out("00_Methods.txt"))
message("\nAll done. Results directory: ", CFG$output_dir)
