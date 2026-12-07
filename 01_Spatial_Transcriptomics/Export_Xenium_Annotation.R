# Export a cell grouping CSV importable into Xenium Explorer (format: cell_id,group)
# Export two files per chip: <chip>_celltype.csv (cell type), <chip>_niche.csv (niche)
# Multiple samples on the same chip are merged into one file; see chip_map for the mapping
# Cell names in the object are "SampleID_original_cell_id"; strip the sample prefix on export so they match the original Xenium cell_ids
suppressPackageStartupMessages(library(Seurat))
in_file <- 'C:/WorkStation/Station1/Project8_NECC/Space/BANKSY_results_cross_sample/subtype_new_combined_BANKSY_niche.rds'
out_dir <- 'C:/WorkStation/Station1/Project8_NECC/Space/Xenium_Explorer_Annotation'
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
niche_labels <- c('0' = 'CN_NECC1', '1' = 'CN_NECC2', '2' = 'CN_NECC_CAF', '3' = 'CN_NECC_Mac', '4' = 'CN_NECC_Immune', '5' = 'CN_NECC_End', '6' = 'CN_NECC_SCC')
# Sample -> chip (i.e. output file name). 0100098_43/44/45 are on the same chip and merge into one file
chip_map <- c('0100098_43' = '0100098', '0100098_44' = '0100098', '0100098_45' = '0100098',
              '0100101_1' = '0100101_1')

obj <- readRDS(in_file)
meta <- obj[[]]
rm(obj); invisible(gc())
need <- c('sample_id', 'subtype_merged', 'banksy_niche')
if (!all(need %in% colnames(meta))) stop('meta.data is missing columns: ', paste(setdiff(need, colnames(meta)), collapse = ', '))

nm <- rownames(meta)
sid <- as.character(meta$sample_id)
message('Number of cells: ', nrow(meta))
message('Example cell names: ', paste(head(nm, 3), collapse = ', '))
message('Samples: ', paste(sort(unique(sid)), collapse = ', '))
miss_s <- setdiff(unique(sid), names(chip_map))
if (length(miss_s)) stop('chip_map has no entry for these samples: ', paste(miss_s, collapse = ', '))
chip <- unname(chip_map[sid])

pref <- paste0(sid, '_')
has_pref <- startsWith(nm, pref)
message('Cells starting with sample_id_: ', sum(has_pref), ' / ', length(nm))
if (all(has_pref)) {
  cell_id <- substring(nm, nchar(pref) + 1)
} else if (!any(has_pref)) {
  cell_id <- nm
  message('Cell names have no sample prefix, using them directly')
} else stop('Some cell names carry the sample prefix and some do not; please check first')

bad <- !grepl('^[a-p]+-[0-9]+$', cell_id)
message('IDs not in Xenium cell_id format (e.g. aaaanbjb-1): ', sum(bad))
if (any(bad)) message('Example: ', paste(head(cell_id[bad], 5), collapse = ', '))

ct <- as.character(meta$subtype_merged)
ct[is.na(ct) | ct == ''] <- 'Unannotated'
nc <- as.character(meta$banksy_niche)
nc <- ifelse(nc %in% names(niche_labels), niche_labels[nc], paste0('Niche_', nc))
nc[is.na(meta$banksy_niche)] <- 'Unannotated'

write_group <- function(id, grp, f) {
  if (any(grepl(',', grp, fixed = TRUE))) stop('Group name contains a comma: ', f)
  # cell_id must be unique after merging; duplicates mean the samples are not the same Xenium output and cannot be merged
  if (anyDuplicated(id)) stop('Duplicated cell_id, cannot merge into the same file: ', f)
  utils::write.csv(data.frame(cell_id = id, group = grp), f, row.names = FALSE, quote = FALSE, fileEncoding = 'UTF-8')
}
files <- character(0)
for (cp in sort(unique(chip))) {
  i <- which(chip == cp)
  f1 <- file.path(out_dir, paste0(cp, '_celltype.csv'))
  f2 <- file.path(out_dir, paste0(cp, '_niche.csv'))
  write_group(cell_id[i], ct[i], f1)
  write_group(cell_id[i], nc[i], f2)
  files <- c(files, f1, f2)
  message(cp, ' (', paste(sort(unique(sid[i])), collapse = ' + '), '): ', length(i), ' cells')
}
message('Cell type counts per sample:')
print(table(Sample = sid, CellType = ct))
for (f in files) { x <- readLines(f, n = 3, encoding = 'UTF-8'); message(basename(f), ': ', paste(x, collapse = ' | ')) }
message('Done. Output directory: ', out_dir)
