library(tidyverse)
library(combinat)
library(clusterProfiler)
library(ggplot2)
library(Seurat)
library(dplyr)
library(patchwork)
library(reshape2)
library(RColorBrewer)
library(ggrepel) # for annotating text
library(magrittr)
library(harmony)
library(cowplot)
library(monocle)
library(SCP)
source("C:/WorkStation/Resource/Function/ProcessSingleCellData.R")
source("C:/WorkStation/Resource/Function/FindClusterMarkersParallel.R")
source("C:/WorkStation/Resource/Function/plot_umap_axis.R")
source("C:/WorkStation/Resource/Function/plot_combined_features.R")
source("C:/WorkStation/Resource/Function/Enrich_all.R")

colors_dark <- c(
  "#223D6C",  # deep navy blue
  "#B53E2B",  # brick red
  "#E7BA52",  # muted gold
  "#408444",  # forest green
  "#431A3D",  # dark purple
  "#7A142C",  # burgundy
  
  "#5D90BA",  # steel blue
  "#91612D",  # dark brown
  "#6E568C",  # muted violet
  "#355070",  # slate blue
  "#588157",  # moss green
  "#C06C84",  # dusty rose
  "#8D6E63",  # taupe brown
  "#4F6D7A",  # blue gray
  "#6B705C"   # olive gray
)
all_celltype <- UpdateSeuratObject("all_celltype")
saveRDS(all_celltype,file = "all_celltype.rds")
# > unique(all_celltype$new_celltype)
# [1] NSH         T_cell      Myeloid     Fibroblast  B_cell      Endothelial Mast_cell  
# Levels: B_cell Endothelial Fibroblast Mast_cell Myeloid NSH T_cell
# Figure1 ##############
## Figure1B Major subtype UMAP plot########
table(all_celltype_new$main_type)
table(all_celltype_new$orig.ident)

all_celltype <- RenameIdents(all_celltype,
                    "B_cell"="B/Plasma cells",
                    "Endothelial"="Endothelial cells", 
                    "Fibroblast"="Fibroblasts", 
                    "Mast_cell"= "Mast cells", 
                    "T_cell"= "T cells", 
                    "Myeloid"= "Myeloid cells")

all_celltype_new$main_type <- Idents(all_celltype_new)

Idents(all_celltype_new) <- all_celltype_new$main_type

unique(all_celltype_new$main_type)

DimPlot(all_celltype_new)

library(cowplot)  # needed to extract the legend


# Colour palette collection
colors2 <- c("#223D6C",'#B53E2B','#408444',
             "#7A142C","#5D90BA","#91612D",
             "#64495D")

# Create the full plot with legend
plot1 <- DimPlot(all_celltype_new, label = F, cols = colors2)

# Save the UMAP without legend as TIFF
plot1_no_legend <- plot1 + NoLegend()
ggsave(plot1_no_legend, filename = "Figure1B_UMAP.tiff", 
       width = 6, height = 5, dpi = 800, compression = "lzw")

# Extract the legend and save it as PDF
legend <- get_legend(plot1)
ggsave(legend, filename = "Figure1B_legend.pdf", 
       width = 2, height = 2.5)

all_celltype_new$batchid

Idents(all_celltype_new) <- "batchid"


top_journal_colors6 = c("#223D6C",'#B53E2B','#408444',
                        "#7A142C","#5D90BA","#91612D",
                        "#64495D")
plot2 <- DimPlot(all_celltype_new,cols = top_journal_colors6)

# Save the UMAP without legend as TIFF
plot1_no_legend <- plot2 + NoLegend()
ggsave(plot1_no_legend, filename = "Figure1B_UMAP_by_sample.tiff", 
       width = 6, height = 5, dpi = 800, compression = "lzw")

# Extract the legend and save it as PDF
legend <- get_legend(plot2)
ggsave(legend, filename = "Figure1B_UMAP_by_sample_legend.pdf", 
       width = 2, height = 2.5)


all_celltype_new$Tissue <- ifelse(all_celltype_new$sampleid_xj == "xumeijin", 
                              "Metastatic", 
                              "Primary")

Idents(all_celltype_new) <- "Tissue"

top_journal_colors5 = c(
  "#223D6C",'#B53E2B'
)

plot3 <- DimPlot(all_celltype_new,cols = top_journal_colors5)


# Save the UMAP without legend as TIFF
plot1_no_legend <- plot3 + NoLegend()
ggsave(plot1_no_legend, filename = "Figure1B_by_tissue.tiff", 
       width = 6, height = 5, dpi = 800, compression = "lzw")

# Extract the legend and save it as PDF
legend <- get_legend(plot3)
ggsave(legend, filename = "Figure1B_by_tissue_legend.pdf", 
       width = 3, height = 2.5)


## FigureS1_split_sample#######


Idents(all_celltype_new) <- "batchid"
unique(all_celltype_new$batchid)
all_celltype_new <- RenameIdents(all_celltype_new,
                             "1"="Sample 1",
                             "2"="Sample 2", 
                             "3"="Sample 3", 
                             "4"="Sample 4", 
                             "5"="Sample 5", 
                             "6"="Sample 6")

all_celltype$batchid <-Idents(all_celltype)
top_journal_colors6 = c(
  "#223D6C",  # dark blue
  '#F7C394',  # dark red
  "#088247",  # dark green
  '#625D9E',  # purple
  "#91612D",  # brown
  "#58CDD9"   # light blue
)
Idents(all_celltype_new) <- "main_type"

P1 <- DimPlot(all_celltype_new,split.by = "batchid",cols = colors2,ncol = 2)

ggsave(P1,filename = "FigureS1_by_sample.pdf", width = 8, height = 12, dpi = 500)



## Figure1D UMAP of bacteria-positive cells###########
unique(all_celltype_new@meta.data)
colnames(all_celltype_new@meta.data)

colnames(all_celltype_bacteria@meta.data)

unique(all_celltype_bacteria@meta.data$bacteria_status_num)

all_celltype_bacteria$bacteria_status_num <- ifelse(all_celltype_bacteria$bacteria_status == "Bacteria-positive", 1, 0)

unique(all_celltype_bacteria$bacteria_status)
unique(all_celltype_bacteria$bacteria_status_num)
unique(all_celltype_bacteria$total_bacteria)

FeaturePlot(all_celltype_bacteria,features = "bacteria_status_num")

# Extract UMAP coordinates and merge in bacteria_status_num
df1 <- all_celltype_bacteria@reductions$umap@cell.embeddings %>%
  as.data.frame() %>%
  cbind(bacteria_status = all_celltype_bacteria@meta.data$bacteria_status_num)

# Ensure bacteria_status is a factor and set the labels
df1$bacteria_status <- factor(df1$bacteria_status, 
                              levels = c(0, 1),
                              labels = c("Bacteria-free", "Bacteria-positive"))

unique(df1$bacteria_status)

# Define two colors: 0 (bacteria-free) in grey, 1 (bacteria-positive) in red
colors_bacteria <- c("Bacteria-free" =  "#223D6C", "Bacteria-positive" = "#B53E2B")
# Or you can also use:
# colors_bacteria <- c("Bacteria-free" = "#4DBBD5", "Bacteria-positive" = "#E64B35")

colnames(df1)


# Reorder the data frame so bacteria-positive cells come last (they are drawn on top)
df1_sorted <- df1 %>%
  arrange(bacteria_status)

plot2 <- ggplot(df1_sorted, aes(x = UMAP_1, y = UMAP_2, color = bacteria_status)) +
  geom_point(size = 0.3, alpha = 0.6) +
  theme_classic() +
  scale_color_manual(values = colors_bacteria) +
  guides(color = guide_legend(title = NULL, override.aes = list(size = 4, alpha = 1))) +
  theme(
    legend.key.size = unit(1, "cm"),            # set the legend key size
    legend.text = element_text(size = 14),      # set the legend text size
    axis.line = element_line(arrow = arrow(type = "closed", length = unit(0.15, "inches"))),  # add axis arrows
    axis.text = element_blank(),                # remove the numbers on the axes
    axis.ticks = element_blank(),               # remove the tick marks
    axis.title.x = element_text(hjust = 0, vjust = -0.5, size = 14),  # move the x-axis title
    axis.title.y = element_text(hjust = 0, vjust = 1.5, size = 14)    # move the y-axis title
  )

# Show the figure
print(plot2) 

# Save the UMAP without legend as TIFF
plot2_no_legend <- plot2 + theme(legend.position = "none")
ggsave("Figure1C_UMAP.tiff", plot2_no_legend, 
       width = 6, height = 5, dpi = 500, compression = "lzw")

# Extract the legend and save it as PDF
legend2 <- get_legend(plot2)
ggsave("Figure1C_legend.pdf", legend2, 
       width = 2, height = 2)


## Figure1C marker dot plot #############
DimPlot(all_celltype_new)
Idents(all_celltype_new) <- "main_type"
all_celltype_new$main_type <- Idents(all_celltype_new)
unique(all_celltype_new$main_type)



DotPlot(all_celltype_new,features = "EPCAM")

DotPlot(all_celltype_new,features = "PCP4")

DotPlot(all_celltype_new,features = "PEG10")

DotPlot(all_celltype_new,features = "BEX3")

DotPlot(all_celltype_new,features = "TPSAB1")



Idents(all_celltype_new) <- factor(Idents(all_celltype_new), 
                                   levels = c("B/Plasma cells",
                                              "Endothelial cells", "Fibroblasts",
                                              "Mast cells", "Myeloid cells", 
                                              "Fibroblasts", 
                                              "NSH"))
ggsave(P1,filename = "Figure1D_Dotplot.pdf", width = 8, height = 5, dpi = 500)

levels(Idents(all_celltype_new))

P1 <- DotPlot(all_celltype_new,features = c("CD19",'CD79A',
                                            "VWF","PECAM1",
                                            "COL1A1","COL1A2",
                                            "TPSAB1","TPSB2",
                                            "CD3D","CD3E",
                                            "S100A8","AIF1",
                                            "EPCAM","PEG10"
                                      ), 
        cols = c('#CCE0F5', "#223D6C"), 
        dot.scale = 5)+
  RotatedAxis()+
  theme(axis.text.y = element_text(size = 15))+
  theme(axis.text.x = element_text(size = 15))

ggsave(P1,filename = "Figure1D_Dotplot.pdf", width = 8, height = 5, dpi = 500)


## Figure1E Pie chart - bacterial group proportions ################
main_type_bacteria_stat <- all_celltype_bacteria@meta.data %>%
  group_by(main_type, bacteria_status) %>%
  summarise(cell_count = n(), .groups = 'drop') %>%
  group_by(main_type) %>%
  mutate(total_cells = sum(cell_count),
         percentage = cell_count / total_cells * 100) %>%
  ungroup()


p1 <- ggplot(main_type_bacteria_stat, aes(x = reorder(main_type, -percentage), 
                                          y = percentage, 
                                          fill = bacteria_status)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 15, color = "black"),
        axis.text.y = element_text(size = 11, color = "black"),
        axis.title = element_text(size = 12, face = "bold"),
        legend.position = "top",
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        panel.grid.major.y = element_line(color = "grey90", linetype = "dashed")) +
  labs(title = "Bacterial Detection Status Across Cell Types",
       x = "Cell Type", 
       y = "Percentage of Cells (%)") +
  scale_fill_manual(values = c("Bacteria-positive" = "#B53E2B", "Bacteria-free" ='#223D6C'))

print(p1)

ggsave(p1,filename = "Figure1E.pdf", width = 7, height = 5, dpi = 500)

# Figure2 ##########   

## Figure2A NSH normal UMAP dimensionality reduction plot ############
NSH_subset <- subset(all_celltype_new,main_type=="NSH")
DimPlot(NSH_subset)
all_celltype_new$main_type

Idents(all_celltype_new)
DimPlot(NSH)
NSH <- UpdateSeuratObject(NSH)


meta.data <- NSH_subset@meta.data

# Drop all columns starting with RNA_snn_res
meta.data <- meta.data[, !grepl("^RNA_snn_res", colnames(meta.data))]

NSH_subset@meta.data <- meta.data

meta.data <- NSH_subset@meta.data

colnames(NSH_subset@meta.data)
VlnPlot(NSH_subset, features = c("nFeature_RNA", "nCount_RNA", "percent.mt","percent.HB"),pt.size = 0, ncol = 3)

# Step 1: data normalization
NSH_subset <- NormalizeData(NSH_subset, normalization.method = "LogNormalize")
print("Data normalization complete")

# Step 2: select highly variable features, excluding the specified genes
# First find all highly variable genes
NSH_subset <- FindVariableFeatures(NSH_subset, selection.method = "vst", nfeatures = 2000)
print("Initial highly variable gene selection complete")

# Get the current highly variable genes
var_genes <- VariableFeatures(NSH_subset)
print(paste("Number of initially selected highly variable genes:", length(var_genes)))
print(var_genes)
# Prepare the list of genes to remove
Gene_Delet <- unlist(Gene_Delet)
Gene_Delet <- Gene_Delet[!is.na(Gene_Delet)]
Gene_Delet <- unique(Gene_Delet)


IG_genes <- rownames(NSH_subset)[grepl("^IG[HLKMVJ]", rownames(NSH_subset), ignore.case = TRUE)]


# Match all TCR genes with a regex pattern
identify_tcr_genes <- function(gene_names) {
  # define prefix patterns for TCR gene families
  tcr_patterns <- c(
    # Alpha chain
    "^TRAC",           # TRAC
    "^TRAV",           # TRAV1, TRAV1-1, TRAV1-2, TRAV41, etc.
    "^TRAJ",           # TRAJ1, TRAJ2, etc.
    
    # Beta chain  
    "^TRBC",           # TRBC1, TRBC2
    "^TRBV",           # TRBV1, TRBV1-1, TRBV11-1, TRBV11-2, etc.
    "^TRBJ",           # TRBJ1-1, TRBJ1-2, TRBJ2-1, etc.
    
    # Gamma chain
    "^TRGC",           # TRGC1, TRGC2 (constant region)
    "^TRGV",           # TRGV1, TRGV2, etc.
    "^TRGJ",           # TRGJ1, TRGJ2
    
    # Delta chain
    "^TRDC",           # TRDC (constant region)
    "^TRDV",           # TRDV1, TRDV2, etc.
    "^TRDJ"            # TRDJ1, TRDJ2, etc.
  )
  
  # match with regular expressions
  tcr_genes <- character(0)
  for (pattern in tcr_patterns) {
    matches <- gene_names[grepl(pattern, gene_names, ignore.case = TRUE)]
    tcr_genes <- c(tcr_genes, matches)
  }
  
  return(unique(tcr_genes))
}

# Usage example
# Assume the gene names of your single-cell data are in the gene_names vector
gene_names <- rownames(NSH_subset@assays$RNA)

# Identify all TCR genes
Tcr_genes <- identify_tcr_genes(gene_names)


all_genes_to_remove <- c(IG_genes,Gene_Delet,Tcr_genes)

print(paste("Total number of genes to exclude from the highly variable genes:", length(all_genes_to_remove)))


# Remove unwanted genes from the highly variable genes
current_var_genes <- VariableFeatures(NSH_subset)
clean_var_genes <- setdiff(current_var_genes, all_genes_to_remove)
print(paste("Number of highly variable genes after removing blacklisted genes:", length(clean_var_genes)))

# Set the cleaned highly variable genes back in the Seurat object
VariableFeatures(NSH_subset) <- clean_var_genes
print(paste("Number of highly variable genes used:", length(VariableFeatures(NSH_subset))))

### Equivalent to NSH_subset@assays$RNA@var.features
top10 <- head(VariableFeatures(NSH_subset))
### Plot with VariableFeaturePlot
plot1 <- VariableFeaturePlot(NSH_subset)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot2
# Step 3: scale the data
# Also regress out counts, mitochondrial content and cell cycle
NSH_subset <- ScaleData(NSH_subset, vars.to.regress = c("percent.mt", "nCount_RNA"))

print("Data scaling complete")

# Step 4: run PCA
NSH_subset <- RunPCA(NSH_subset, features = VariableFeatures(object = NSH_subset))
print("PCA complete")
DimPlot(NSH_subset, reduction = "pca")
### Choose a suitable number of PCA dimensions
##Inspect genes across different dimensions
VizDimLoadings(object = NSH_subset)

## Method 1
ElbowPlot(NSH_subset)
## Method 2
# Load the required packages
library(findPC)

# Assume scRNA is your Seurat object

# Extract PCA standard deviations (stdev) in descending order
stdev_sorted <- sort(NSH_subset@reductions$pca@stdev, decreasing = TRUE)

# Inspect the standard deviations after sorting
print(stdev_sorted)

# Use findPC to determine the optimal number of PCs
# Note: number should be a range or a vector of values, not a single value
# Below we inspect the first 50 PCs

result <- findPC(
  sdev = stdev_sorted, # standard deviations already sorted in descending order
  number = 50,       # examine the first 1 to 50 PCs
  method = "all",      # evaluate all available methods; default is "perpendicular line"
  figure = TRUE        # draw the result figure
)

# Print the findPC results
print(result)

## Method 3

library(PCAtools)
elbow <- findElbowPoint(stdev_sorted)

## Method 4
DimHeatmap(NSH_subset, dims = 1:15, cells = 500, balanced = TRUE)

unique(meta.data$orig.ident)
# Step 5: run Harmony for batch correction
dims_use <- 1:15
group_by_vars <- "orig.ident"  # change this variable as needed

unique(NSH_subset$orig.ident)

NSH_subset <- RunHarmony(NSH_subset, reduction = "pca",
                                 group.by.vars = group_by_vars,
                                 reduction.save = "harmony",
                                 dims.use = dims_use)
print("Harmony batch correction complete")


# Step 6: build the neighbor graph
NSH_subset <- FindNeighbors(NSH_subset,reduction = "harmony", dims = dims_use)
print("Neighbor graph construction complete")

# Step 7: run clustering at different resolutions
resolution_seq <- seq(0,0.8, 0.1)
for (res in resolution_seq) {
  NSH_subset <- FindClusters(NSH_subset,resolution = res)
  print(paste("Clustering at resolution", res, "completed"))
}

# Step 8: run UMAP for dimensionality reduction
NSH_subset <- RunUMAP(NSH_subset, reduction = "harmony", dims = dims_use, reduction.name = "umap")
print("UMAP dimensionality reduction complete")
DimPlot(NSH_subset)

Idents(NSH_subset) <- "batchid"

NSH_subset$batchid

saveRDS(NSH_subset, file = "NSH_subset.rds")


# Extract UMAP coordinates and merge in cluster information
df1 <- NSH_subset@reductions$umap@cell.embeddings %>%
  as.data.frame() %>%
  cbind(cluster = NSH_subset@meta.data$batchid)

colnames(df1) <- c("UMAP_1","UMAP_2","cluster")

colnames(df1) 

# Define colors (assuming you have a color vector)
colors2 <- c("#223D6C",'#B53E2B','#E7BA52', '#408444',"#431A3D",
             "#7A142C","#5D90BA","#91612D",
             "#6E568C",'#c4612f',"#64495D")

colors2 <- c("#223D6C",'#B53E2B','#408444',
             "#7A142C","#5D90BA","#91612D",
             "#64495D")

library(cowplot)
library(grid)

plot_umap <- ggplot(df1, 
                    aes(x = UMAP_1, 
                        y = UMAP_2, 
                        color = factor(NSH_subset@meta.data$batchid))) +
  geom_point(size = 0.5, alpha = 0.5) +
  theme_classic() +
  scale_color_manual(values = colors2) +
  guides(
    color = "none",
    x = ggh4x::guide_axis_truncated(
      trunc_lower = unit(0, "npc"),
      trunc_upper = unit(3, "cm")
    ),
    y = ggh4x::guide_axis_truncated(
      trunc_lower = unit(0, "npc"),
      trunc_upper = unit(3, "cm")
    )
  ) +
  theme(
    axis.line = element_line(
      arrow = arrow(type = "closed", length = unit(0.2, "cm"))
    ),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.title.x = element_text(hjust = 0, vjust = -0.5),
    axis.title.y = element_text(hjust = 0, vjust = 1.5),
    axis.title = element_text(size = 14)
  )



# Generate the legend separately
plot_legend <- ggplot(df1, 
                      aes(x = UMAP_1, 
                          y = UMAP_2, 
                          color = factor(NSH_subset@meta.data$batchid))) +
  geom_point(size = 0.5, alpha = 0.5) +
  scale_color_manual(values = colors2) +
  theme_classic() +
  guides(
    color = guide_legend(
      title = NULL,
      override.aes = list(
        size = 5,
        alpha = 1,
        shape = 16
      )
    )
  ) +
  theme(
    legend.key.size = unit(1, "cm"),
    legend.text = element_text(size = 10),
    legend.position = "right"
  )


# Extract legend
legend <- cowplot::get_legend(plot_legend)


# Save UMAP
ggsave(
  filename = "Figure1A_NSH_umap.tiff",
  plot = plot_umap,
  width = 6,
  height = 5,
  dpi = 500
)


# Save the legend
ggsave(
  filename = "Figure1A_NSH_umap_legend.pdf",
  plot = cowplot::ggdraw(legend),
  width = 2,
  height = 5,
  dpi = 500
)

## Figure2B Dimensionality reduction plot after NMF clustering #############
DimPlot(NSH)
NSH$sampleid
colnames(NSH@meta.data)
Idents(NSH) <- "new_celltype"
DimPlot(NSH,label = T)

NSH@meta.data <- NSH@meta.data[, c("orig.ident", "nCount_RNA", "nFeature_RNA", 
                                   "sampleid_xj", "new_celltype","batchid")]
NSH$batchid
# Inspect the results
colnames(NSH@meta.data)

saveRDS(NSH,file = "NSH_NMF.rds")


df1 <- NSH_NMF@reductions$umap@cell.embeddings %>%
  as.data.frame() %>%
  cbind(cluster = NSH_NMF@meta.data$new_celltype)
colors_extend1 <- c(
  "#223D6C",  # deep blue
  "#B53E2B",  # brick red
  "#E7BA52",  # gold
  "#408444",  # green
  "#431A3D",  # purple
  "#7A142C",  # burgundy
  "#5D90BA",  # muted blue
  "#91612D",  # brown
  "#6E568C",  # lavender purple
  "#6B8E23",  # olive green
  "#A65E3F"   # clay
)
colors_dark <- c(
  "#223D6C",  # deep navy blue
  "#B53E2B",  # brick red
  "#E7BA52",  # muted gold
  "#408444",  # forest green
  "#431A3D",  # dark purple
  "#7A142C",  # burgundy
  
  "#5D90BA",  # steel blue
  "#91612D",  # dark brown
  "#6E568C",  # muted violet
  "#355070",  # slate blue
  "#588157",  # moss green
  "#C06C84",  # dusty rose
  "#8D6E63",  # taupe brown
  "#4F6D7A",  # blue gray
  "#6B705C"   # olive gray
)
# Define colors (assuming you have a color vector)
colors2 <- c(  "#91612D",
               "#6E568C",
               "#5D90BA",
               "#355070",
               "#588157")  # define your own color here

library(cowplot)
library(ggh4x)
library(grid)

# 1. UMAP body (no legend)

plot_umap <- ggplot(
  df1, 
  aes(
    x = UMAP_1, 
    y = UMAP_2, 
    color = factor(NSH_NMF@meta.data$new_celltype)
  )
) +
  geom_point(size = 0.5, alpha = 0.5) +
  theme_classic() +
  scale_color_manual(values = colors2) +
  guides(
    color = "none",
    x = ggh4x::guide_axis_truncated(
      trunc_lower = unit(0, "npc"),
      trunc_upper = unit(3, "cm")
    ),
    y = ggh4x::guide_axis_truncated(
      trunc_lower = unit(0, "npc"),
      trunc_upper = unit(3, "cm")
    )
  ) +
  theme(
    axis.line = element_line(
      arrow = arrow(type = "closed", length = unit(0.2, "cm"))
    ),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.title.x = element_text(hjust = 0, vjust = -0.5),
    axis.title.y = element_text(hjust = 0, vjust = 1.5),
    axis.title = element_text(size = 14)
  )


# 2. Generate the legend separately

plot_legend <- ggplot(
  df1, 
  aes(
    x = UMAP_1, 
    y = UMAP_2, 
    color = factor(NSH_NMF@meta.data$new_celltype)
  )
) +
  geom_point(size = 0.5, alpha = 0.5) +
  theme_classic() +
  scale_color_manual(values = colors2) +
  guides(
    color = guide_legend(
      title = NULL,
      override.aes = list(
        size = 5,
        alpha = 1,
        shape = 16
      )
    )
  ) +
  theme(
    legend.key.size = unit(1, "cm"),
    legend.text = element_text(size = 10),
    legend.position = "right"
  )


# Extract legend
legend <- cowplot::get_legend(plot_legend)



# 3. Save the UMAP

ggsave(
  filename = "Figure2B_NSH_NMF_umap.tiff",
  plot = plot_umap,
  width = 6,
  height = 5,
  dpi = 500
)


# 4. Save the legend

ggsave(
  filename = "Figure2B_NSH_NMF_umap_legend.pdf",
  plot = cowplot::ggdraw(legend),
  width = 3,
  height = 5,
  dpi = 500
)

## Figure2C NMF subtype proportion bar chart##############
NSH_NMF <-UpdateSeuratObject(NSH)
NSH_NMF@meta.data <- NSH_NMF@meta.data[, c("orig.ident", "nCount_RNA", "nFeature_RNA", 
                                   "sampleid_xj", "new_celltype","batchid")]

library(Seurat) 
library(dplyr)   
library(tidyverse)  
library(ggalluvial) 
library(reshape2)
DimPlot(NSH_NMF)

unique(NSH_NMF$sampleid_xj)
# Add a Tissue column matched on sampleid_xj
NSH_NMF$Tissue <- ifelse(NSH_NMF$sampleid_xj == "xumeijin", 
                              "Lymph node metastasis", 
                              "Primary cervical lesion")
Idents(NSH_NMF) <- "Tissue"

Idents(NSH_NMF) <- "batchid"

NSH_NMF <- RenameIdents(NSH_NMF,
                             "1"="Sample 1",
                             "2"="Sample 2", 
                             "3"="Sample 3", 
                             "4"="Sample 4", 
                             "5"="Sample 5", 
                             "6"="Sample 6")

NSH_NMF$batchid <-Idents(NSH_NMF)

x=NSH_NMF@meta.data$new_celltype
table(x)
pB2_df <- table(NSH_NMF@meta.data$new_celltype,NSH_NMF@meta.data$batchid) %>% melt()
colnames(pB2_df) <- c("Cluster","Sample","Number")
#cluster=c("Adipocytes",  "Fibroblasts", "Granulocytes", "Macrophages","Monocytes","T cells" )
#pB2_df$Cluster <- factor(pB2_df$Cluster,levels = cluster)

sample_color <- c("#91612D",
               "#6E568C",
               "#5D90BA",
               "#355070",
               "#588157")  # define your own color here

### Subtype proportions within each group, so they are not biased by per-sample cell counts
pB4 <- ggplot(data = pB2_df, 
              aes(x = Number, y = Sample, fill = Cluster)) +
  geom_bar(
    stat = "identity",
    width = 0.8,
    position = "fill"
  ) +
  scale_fill_manual(values = sample_color) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    
    # x-axis tick font
    axis.text.x = element_text(
      size = 16,
      colour = "black"
    ),
    
    # y-axis Sample font
    axis.text.y = element_text(
      size = 16,
      colour = "black"
    ),
    
    # axis title font
    axis.title.x = element_text(
      size = 16,
      colour = "black"
    ),
    
    axis.title.y = element_text(
      size = 16,
      colour = "black"
    ),
    
    # legend text size
    legend.text = element_text(
      size = 16,
      colour = "black"
    ),
    
    # legend title size
    legend.title = element_text(
      size = 16,
      colour = "black"
    )
  ) +
  labs(
    x = "",
    y = "Ratio"
  )

pB4

ggsave(pB4,filename = "Figure2C_NSH_subtype_proportion.pdf", width = 8, height = 5, dpi = 500)




x=NSH_NMF@meta.data$new_celltype
table(x)
pB2_df <- table(NSH_NMF@meta.data$new_celltype,NSH_NMF@meta.data$Tissue) %>% melt()
colnames(pB2_df) <- c("Cluster","Tissue","Number")
#cluster=c("Adipocytes",  "Fibroblasts", "Granulocytes", "Macrophages","Monocytes","T cells" )
#pB2_df$Cluster <- factor(pB2_df$Cluster,levels = cluster)

sample_color <- mycol <- c("#D20A13","#FFD121","#088247"
                           ,"#7A142C","#5D90BA","#431A3D","#91612D",
                           "#6E568C","#E0367A","#D8D155","#64495D","#7CC767")

pB2 <- ggplot(data = pB2_df, aes(x = Tissue, y = Number, fill = Cluster)) +
  geom_bar(stat = "identity", width=0.8,position="fill")+
  scale_fill_manual(values=sample_color) +
  theme_bw()+
  theme(panel.grid =element_blank()) +
  labs(x="",y="Ratio")+
  ####Used to shift the y-axis position
  theme(axis.text.y = element_text(size=12, colour = "black"))+
  theme(axis.text.x = element_text(size=12, colour = "black"))
pB2

ggsave(pB2,filename = "Figure2C_NSH_lesion_proportion.pdf", width = 6, height = 5, dpi = 500)


## Figure2D RSS heatmap of transcription factors#########
RSS1 <- read_excel("C:/WorkStation/Station1/Project8_NECC/NSH/RSS1.xlsx")

# Extract the top 10 for each subtype
library(dplyr)
library(pheatmap)
library(ComplexHeatmap)

# Extract the top 10 for each subtype
top10_list <- list()
for(i in 1:5) {
  subtype <- paste0("NSH_", i)
  # sort by the specified column
  sorted_indices <- order(RSS1[[subtype]], decreasing = TRUE)
  # take the top 10
  top10_regulons <- RSS1$regulon[sorted_indices[1:10]]
  top10_list[[subtype]] <- top10_regulons
}

# Merge in order (top 10 of NSH_1, top 10 of NSH_2, ...)
top_regulons_ordered <- unlist(top10_list)

# Deduplicate while keeping the first occurrence
top_regulons_unique <- top_regulons_ordered[!duplicated(top_regulons_ordered)]

# Build the matrix
heatmap_df <- RSS1 %>%
  dplyr::filter(regulon %in% top_regulons_unique) %>%
  dplyr::select(regulon, NSH_1, NSH_2, NSH_3, NSH_4, NSH_5)
# Order rows as we defined
heatmap_df <- heatmap_df[match(top_regulons_unique, heatmap_df$regulon), ]

heatmap_mat <- as.matrix(heatmap_df[, -1])
rownames(heatmap_mat) <-heatmap_df$regulon

pdf("Figure2D_NSH_Rg_heatmap.pdf", width = 3, height =10)

str(heatmap_mat)

P1 <- pheatmap(
  t(heatmap_mat),                    # transpose matrix
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  scale = "none",
  color = colorRampPalette(c("#355070", "#F7F7F7", "#C06C84"))(100),
  fontsize_row = 11,                 # former column font size (now rows)
  fontsize_col = 8,                  # former row font size (now columns)
  border_color = "grey70",
  cellwidth = 12,                    # cell width
  cellheight = 12,                   # cell height
  main = "Top 10 Regulons per Subtype"
)


pdf("Figure2D_NSH_Rg_heatmap.pdf", width = 10, height =3)

print(P1)
class(P1)
dev.off()


## Figure2E Transcription factor RSS ranking#######
library(tidyr)
library(dplyr)

# Convert RSS1 from wide to long format
RSS2 <- RSS1 %>%
  pivot_longer(
    cols = starts_with("NSH_"),        # select the NSH_1 to NSH_5 columns
    names_to = "new_celltype",         # column name becomes new_celltype
    values_to = "RSS"                  # value column becomes RSS
  ) %>%
  # Create ordering and Top5 markers for each subtype
  group_by(new_celltype) %>%
  arrange(new_celltype, desc(RSS)) %>%
  mutate(
    rank = row_number(),               # rank within this subtype
    is_top5 = rank <= 5                # flag whether this is a top 5 row
  ) %>%
  ungroup()

# Plot each subtype
library(ggplot2)
library(dplyr)
library(ggrepel)
# Plot each subtype
plot_list <- lapply(unique(RSS2$new_celltype), function(cell_type) {
  
  # subset the current subtype data, keeping only the top 20
  df_subset <- RSS2 %>%
    filter(new_celltype == cell_type, rank <= 20)
  
  # compute y-axis range (show only the relevant negative range)
  max_rss <- max(df_subset$RSS)
  min_rss <- min(df_subset$RSS)
  y_min <- max(min_rss, -0.5)  # negative values shown down to -0.5 at most
  
  # plotting
  p <- ggplot(df_subset, aes(x = rank, y = RSS)) +
    geom_point(aes(color = is_top5, size = is_top5), alpha = 0.6) +
    scale_color_manual(values = c('#968175', '#D20A13')) +
    scale_size_manual(values = c(2, 4)) +
    scale_x_continuous(breaks = seq(1, 20, by = 2), limits = c(1, 20)) +  # x-axis shows only 1-20
    guides(color = "none", size = "none") +
    geom_text_repel(
      data = df_subset %>% filter(is_top5),  # label only the top 5
      aes(label = regulon),
      size = 3.5,
      fontface = "bold",
      box.padding = 0.5,
      point.padding = 0.3,
      segment.color = "grey50",
      max.overlaps = 20,
      force = 2,              # increase the repulsion force
      force_pull = 0.5        # reduce the pull force so labels spread out
    ) +
    coord_cartesian(ylim = c(y_min, max_rss * 1.1)) +  # limit the y-axis range
    labs(
      title = paste("Regulon RSS Ranking -", cell_type),
      x = "Rank (by RSS)",
      y = "RSS Score"
    ) +
    theme_classic() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10)
    )
  
  return(p)
})


# Plot each subtype
ggsave("Figure2S_NSH_1_regulon.pdf", plot_list[[1]], width = 4, height = 5)
ggsave("Figure2S_NSH_2_regulon.pdf", plot_list[[2]], width = 4, height = 5)
ggsave("Figure2S_NSH_3_regulon.pdf", plot_list[[3]], width = 4, height = 5)
ggsave("Figure2S_NSH_4_regulon.pdf", plot_list[[4]], width = 4, height = 5)
ggsave("Figure2S_NSH_5_regulon.pdf", plot_list[[5]], width = 4, height = 5)



## Figure2F Pathway enrichment across NSH subtypes - old version, failed because CSPA could not connect########## 
# Hallmark, KEGG, GO; the scoring algorithm uses AddModclure 
# How to present pathway enrichment?? GSVA??
options(BioC_mirror = "https://mirrors.tuna.tsinghua.edu.cn/bioconductor")
options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
# Verify the installation
library(curl)

NSH_NMF$new_celltype
pancreas_sub <- RunDEtest(srt = NSH_NMF, group_by = "new_celltype", fc.threshold = 1.5, only.pos = FALSE)
VolcanoPlot(srt = pancreas_sub, group_by = "new_celltype")


DEGs <- pancreas_sub@tools$DEtest_new_celltype$AllMarkers_wilcox

write.csv(DEGs,file = "DEGs.csv")

DEGs <- DEGs[with(DEGs, avg_log2FC > 1.5 & p_val_adj < 0.05), ]

# Annotate features with transcription factors and surface proteins
pancreas_sub <- AnnotateFeatures(
  pancreas_sub, 
  species = "Homo_sapiens", 
  db = "CSPA"  # use only the CSPA database
)

unique(DEGs$group1)
library(SCP)


ht <- FeatureHeatmap(
  srt = pancreas_sub, group.by = "new_celltype", features = DEGs$gene, feature_split = DEGs$group1,
  species = "Homo_sapiens", db = c("GO_BP", "KEGG", "WikiPathway"), anno_terms = TRUE,
feature_annotation_palcolor = list(c("gold", "steelblue"), c("forestgreen")),
  height = 5, width = 4
)

print(ht$plot)

plot_pathy <- ht$plot

ggsave(plot_pathy,filename = "Figure2F_NSH_pathway_enrichment.pdf", width = 18, height = 6, dpi = 500)


?infercnv::plot_cnv
DotPlot(NSH_NMF,features = "NCAM")

meta.data <- NSH_NMF@meta.data


Idents(NSH) <- "batchid"
DotPlot(NSH,features = "NCAM")

pancreas_sub <- RunEnrichment(
  srt = pancreas_sub, group_by = "new_celltype", db = "GO_BP", species = "Homo_sapiens",
  DE_threshold = "avg_log2FC > log2(1.5) & p_val_adj < 0.05"
)

EnrichmentPlot(
  srt = pancreas_sub, group_by = "new_celltype", group_use = c("NSH_4"),
  plot_type = "bar",topTerm=10
)
?EnrichmentPlot

EnrichmentPlot(
  srt = pancreas_sub, group_by = "new_celltype", group_use = c("NSH_5"),
  plot_type = "network")


DotPlot(NSH_NMF,features = "KRT13")
## Figure2 Pathway enrichment ###############
### Figure2-GO pathway enrichment #############
Idents(NSH_NMF) <- "new_celltype"

marker=FindAllMarkers(NSH_NMF,logfc.threshold = 1,only.pos = T,min.pct = 0.2)

write.csv(marker,file = "marker.csv")

rownames(NSH_NMF)

str(marker)


# Get all cluster names
clusters <- unique(marker$cluster)

# Extract significant genes for each subgroup
marker_list <- lapply(clusters, function(clust) {
  marker[marker$cluster == clust, "gene"]
})
names(marker_list) <- clusters

# Global gene set (background set)
global_gene <- rownames(NSH_NMF)

marker_list$NSH_1
marker_list[["NSH_1"]]
str(marker_list)
sapply(marker_list, length)


# Example with GO enrichment
enrich_all_clusters <- lapply(names(marker_list), function(clust_name) {
  interest_gene <- marker_list[[clust_name]]$gene
  
  cat("Processing:", clust_name, "- Genes:", length(interest_gene), "\n")
  
  # call enrichment function
  result <- Enrich_all(
    interest_gene = interest_gene,
    global_gene = global_gene,
    species = "human",  # change to "mouse" as appropriate
    db = "GO"            # options: "KEGG" or "Reactome"
  )
  
  return(result)
})
names(enrich_all_clusters) <- names(marker_list)

# Inspect enrichment results for one subgroup
enrich_all_clusters$NSH_1$result

# Plot enrichment results for all subgroups
for (clust in names(enrich_all_clusters)) {
  cat("\n===", clust, "===\n")
  
  # enrichment result table
  print(enrich_all_clusters[[clust]]$result@result[1:10, ])
  
  # plotting
  print(enrich_all_clusters[[clust]]$p2)
}

# Save figures
pdf("enrichment_all_clusters.pdf", width = 12, height = 8)

for (clust in names(enrich_all_clusters)) {
  print(enrich_all_clusters[[clust]]$p2)
}

dev.off()

library(openxlsx)

# Create the workbook
wb <- createWorkbook()

# Loop over subgroups and write results to separate sheets
for (clust in names(enrich_all_clusters)) {
  
  # Extract the enrichment results data frame
  enr_df <- enrich_all_clusters[[clust]]$result@result
  
  # Select key columns and rename (adjust as needed)
  enr_df_export <- enr_df[, c("ID", "Description", "GeneRatio", "BgRatio", 
                              "pvalue", "p.adjust", "qvalue", "geneID")]
  
  # Add a new sheet
  addWorksheet(wb, sheetName = clust)
  
  # Write data
  writeData(wb, sheet = clust, x = enr_df_export, startRow = 1, startCol = 1)
  
  # formatting (optional)
  setColWidths(wb, sheet = clust, cols = 1:ncol(enr_df_export), widths = "auto")
}

# Save file
saveWorkbook(wb, "enrichment_results.xlsx", overwrite = TRUE)

str(enrich_all_clusters)
## Radar plot showing GO BP enrichment results 
library(fmsb)
library(dplyr)
library(scales)

# Vertex angles exactly matching fmsb
radar_coords <- function(n_var, values_norm) {
  angles <- seq(90, 450, length.out = n_var + 1)[1:n_var] * pi / 180
  x <- values_norm * cos(angles)
  y <- values_norm * sin(angles)
  data.frame(x = x, y = y)
}

plot_radar_single <- function(enrich_result, cluster_name, top_n = 6,
                              line_color = "#64299C",
                              fill_color = "#64299C",
                              wrap_width = 20) {  # wrap_width controls characters per line
  enr_df <- enrich_result$result@result
  enr_df <- enr_df[, c("Description", "p.adjust", "Count")]
  # Filter by significance threshold first
  enr_df <- enr_df[enr_df$p.adjust < 0.05, ]
  
  if (nrow(enr_df) == 0) {
    cat("Warning: No results for", cluster_name, "\n")
    return(invisible(NULL))
  }
  # Then sort by a combined metric of significance and Count
  enr_df$ranking_score <- -log10(enr_df$p.adjust) * enr_df$Count
  
  enr_df <- enr_df[
    order(enr_df$ranking_score, decreasing = TRUE),
  ]
  
  enr_df <- head(enr_df, top_n)
  
  # Wrap pathway names, avoiding truncation where possible
  enr_df$label <- vapply(
    enr_df$Description,
    function(s) paste(strwrap(s, width = wrap_width), collapse = "\n"),
    FUN.VALUE = character(1)
  )
  
  # enrichment score
  enr_df$score <- -log10(enr_df$p.adjust)
  
  # fmsb data format
  df1 <- as.data.frame(t(enr_df$score))
  colnames(df1) <- enr_df$label
  rownames(df1) <- cluster_name
  
  max_val <- ceiling(max(df1) * 1.1)
  p_line  <- -log10(0.05)
  
  my.data <- rbind(
    max = rep(max_val, ncol(df1)),
    min = rep(0,       ncol(df1)),
    df1,
    p   = rep(p_line,  ncol(df1))
  )
  colnames(my.data) <- colnames(df1)
  
  # base radar chart
  radarchart(my.data,
             axistype    = 1,
             pcol        = c(line_color, "black"),
             pfcol       = c(scales::alpha(fill_color, 0.35), NA),
             plwd        = c(3, 1.5),
             plty        = c(1, 2),
             pty         = 32,
             cglcol      = "grey65",
             cglty       = 1,
             cglwd       = 0.8,
             axislabcol  = "grey50",
             vlcex       = 1.5,# label size
             vlabels     = colnames(my.data),
             caxislabels = round(seq(0, max_val, length.out = 5), 1),
             calcex      = 0.72)
  
  # overlay Count bubbles (aligned at the vertex)
  n_var      <- ncol(df1)
  score_norm <- as.numeric(df1[1, ]) / max_val
  coords     <- radar_coords(n_var, score_norm)
  
  count_vals  <- enr_df$Count
  bubble_size <- rescale(count_vals, to = c(1.2, 4.5))
  
  points(coords$x, coords$y,
         pch = 21,
         bg  = scales::alpha(fill_color, 0.85),
         col = "white",
         lwd = 1.2,
         cex = bubble_size,
         xpd = TRUE)
  
  # title
  title(main = paste0("GO BP Enrichment — ", cluster_name),
        cex.main = 1.15,
        font.main = 2)
  
  # Line legend
  legend("bottomright",
         legend = c(cluster_name, "p.adjust = 0.05"),
         col    = c(line_color, "black"),
         lwd    = c(3, 1.5),
         lty    = c(1, 2),
         bty    = "n",
         cex    = 1.5)# tweak here: larger value, bigger text
  
  # Count bubble legend, horizontal layout
  count_breaks  <- round(seq(min(count_vals), max(count_vals), length.out = 3))
  bubble_breaks <- rescale(count_breaks, from = range(count_vals), to = c(1.2, 4.5))
  legend("bottomleft",
         legend = paste0("n=", count_breaks),
         pt.bg  = scales::alpha(fill_color, 0.85),
         col    = "white",
         pch    = 21,
         pt.cex = bubble_breaks,# bubble size; 0.9 can go up or down
         bty    = "n",
         cex    = 1.5, # text size
         title  = "Gene Count",
         horiz  = TRUE,
         x.intersp = 1.2)
}

# Output a separate PDF per cluster (can switch to PNG)
color_list <- c("#91612D",
                  "#6E568C",
                  "#5D90BA",
                  "#355070",
                  "#588157")  # define your own color here


names(color_list) <- names(enrich_all_clusters)

for (clust in names(enrich_all_clusters)) {
  if (is.null(enrich_all_clusters[[clust]])) next
  col_use <- ifelse(is.na(color_list[clust]), "#64299C", color_list[clust])
  
  pdf(paste0("enrichment_radar_", clust, ".pdf"), width = 11, height = 10)
  plot_radar_single(
    enrich_result = enrich_all_clusters[[clust]],
    cluster_name  = clust,
    top_n         = 6,
    line_color    = col_use,
    fill_color    = col_use,
    wrap_width    = 20   # if truncation persists, increase to 24-28
  )
  dev.off()
}

# Inspect the top n pathway names for a given cluster

for (clust in names(enrich_all_clusters)) {
  enr_df <- enrich_all_clusters[[clust]]$result@result
  enr_df <- enr_df[enr_df$p.adjust < 0.05, ]
  enr_df$ranking_score <- -log10(enr_df$p.adjust) * enr_df$Count
  enr_df <- enr_df[order(enr_df$ranking_score, decreasing = TRUE), ]
  
  cat("\n", clust, "Top pathways:\n")
  print(head(enr_df$Description, 8))
}

GO_name_change <- c(
  # NSH_1
  "pattern specification process" = "Pattern specification",
  "regionalization" = "Regionalization",
  "neurotransmitter transport" = "Neurotransmitter transport",
  "regulation of neuron differentiation" = "Neuron differentiation",
  "microtubule-based transport" = "Microtubule transport",
  "regulation of neurotransmitter levels" = "Neurotransmitter regulation",
  "neurotransmitter secretion" = "Neurotransmitter secretion",
  "signal release from synapse" = "Synaptic signal release",
  
  # NSH_2
  "regulation of neuron projection development" = "Neuronal projection development",
  "positive regulation of cell projection organization" = "Cell projection organization",
  "modulation of chemical synaptic transmission" = "Synaptic transmission",
  "regulation of trans-synaptic signaling" = "Trans-synaptic signaling",
  "synapse organization" = "Synapse organization",
  "dendrite development" = "Dendrite development",
  "axonogenesis" = "Axonogenesis",
  "cell junction assembly" = "Cell junction assembly",
  
  # NSH_3
  "gland development" = "Gland development",
  "pattern specification process" = "Pattern specification",
  "kidney development" = "Kidney development",
  "renal system development" = "Renal system development",
  "regionalization" = "Regionalization",
  "Wnt signaling pathway" = "Wnt signaling",
  "cell-cell signaling by Wnt" = "Wnt cell-cell signaling",
  "canonical Wnt signaling pathway" = "Canonical Wnt signaling",
  
  # NSH_4
  "viral process" = "Viral process",
  "positive regulation of apoptotic process" = "Apoptosis activation",
  "response to virus" = "Antiviral response",
  "regulation of response to biotic stimulus" = "Biotic stimulus response",
  "regulation of peptidase activity" = "Peptidase regulation",
  "viral life cycle" = "Viral life cycle",
  "cytokine-mediated signaling pathway" = "Cytokine signaling",
  "regulation of cysteine-type endopeptidase activity" = "Caspase activity regulation",
  
  # NSH_5
  "cell-substrate adhesion" = "Cell-substrate adhesion",
  "positive regulation of cell adhesion" = "Cell adhesion",
  "cell-cell junction organization" = "Cell junction organization",
  "actin filament organization" = "Actin organization",
  "cell junction assembly" = "Cell junction assembly",
  "ameboidal-type cell migration" = "Amoeboid migration",
  "regulation of cell-substrate adhesion" = "Substrate adhesion regulation"
)

### Figure2-Hallmark pathway scoring#####

library("clusterProfiler")
sc_tl_average <- function(matrix_data, group_vector) {
  # ensure the input data is a matrix
  if (!is.matrix(matrix_data)) matrix_data <- as.matrix(matrix_data)
  
  # check that the grouping vector and data dimensions match
  if (length(group_vector) != ncol(matrix_data)) {
    stop("Group length must equal the number of columns in the data matrix!")
  }
  
  # column indices splitting the data matrix by group
  group_list <- split(seq_along(group_vector), group_vector)
  
  # Compute row means per group (NA skipped automatically)
  average_matrix <- sapply(group_list, function(cell_indices) {
    # handle the edge case of empty groups (skip invalid groups)
    if (length(cell_indices) == 0) return(rep(NA, nrow(matrix_data)))
    rowMeans(matrix_data[, cell_indices, drop = FALSE], na.rm = TRUE)
  })
  
  # keep row names (feature names), with column names as the group categories
  rownames(average_matrix) <- rownames(matrix_data)
  
  # clean all-NA columns (in case of invalid categories in the grouping)
  average_matrix <- average_matrix[, colSums(is.na(average_matrix)) < nrow(average_matrix), drop = FALSE]
  
  return(average_matrix)
}

hallmarks <- read.gmt("C:\\WorkStation\\Resource\\Genelist\\h.all.v2025.1.Hs.symbols.gmt")

hallmarks <- split(hallmarks$gene, hallmarks$term)

NSH_NMF <- AddModuleScore(NSH_NMF, features = hallmarks, name = names(hallmarks))
names(NSH_NMF@meta.data)[8:57] <- names(hallmarks)

hm_data <- t(NSH_NMF@meta.data[,8:57])

sc_tl_score_diff_analysis <- function(score_result, cluster_annot){
  
  clusters <- unique(cluster_annot)
  result <- list()
  
  
  for(i in clusters){
    print(paste(i, ' is doing', sep=""))
    tmp_annot <- cluster_annot
    tmp_annot[!tmp_annot==i] <- 'others'
    grouP <- tmp_annot %>% as.factor()
    desigN <- model.matrix(~ grouP + 0)
    # rownames(desigN) <- tmp_annot
    comparE <- makeContrasts(contrasts = paste('grouP', i, "-", "grouPothers", sep=""), levels = desigN)
    fiT <- lmFit(score_result, desigN)
    fiT2 <- contrasts.fit(fiT, comparE)
    fiT3 <- eBayes(fiT2)
    resultDiff <- topTable(fiT3, coef=1, number=Inf)
    
    resultDiff <- resultDiff[resultDiff$adj.P.Val<0.05 & resultDiff$logFC > 0, ]
    
    if(nrow(resultDiff)==0){
      
      resultDiff <- NULL
      print('NO DEGs')
      
    }else{
      
      resultDiff$cluster <- i
      resultDiff$term <- rownames(resultDiff)
    }
    
    result[[i]] <- resultDiff
  }
  
  return(result)
  
}

library(limma)
diff_score <- sc_tl_score_diff_analysis(score_result = hm_data, 
                                        cluster_annot = as.character(NSH_NMF$new_celltype))

diff_score <- Reduce(rbind, diff_score)


hallmark_average <- sc_tl_average(t(NSH_NMF@meta.data[8:57]), NSH_NMF$new_celltype)

str(hallmark_average)

library(pheatmap)

("#5D90BA",  # steel blue
"#91612D",  # dark brown
"#6E568C",  # muted violet
"#355070",  # slate blue
"#588157",  # moss green
"#C06C84",  # dusty rose
"#8D6E63",  # taupe brown
"#4F6D7A",  # blue gray
"#6B705C"   # olive gray
)

str(hallmark_average)
str(diff_score)

rownames(hallmark_average) <- gsub("HALLMARK_", "", rownames(hallmark_average))
diff_score$term <- gsub("HALLMARK_", "", diff_score$term)

pathway_short <- c(
  "Adipogenesis",
  "Allograft rejection",
  "Androgen response",
  "Angiogenesis",
  "Apical junction",
  "Apical surface",
  "Apoptosis",
  "Bile acid metabolism",
  "Cholesterol homeostasis",
  "Coagulation",
  "Complement",
  "DNA repair",
  "E2F targets",
  "EMT",
  "Estrogen response early",
  "Estrogen response late",
  "Fatty acid metabolism",
  "G2M checkpoint",
  "Glycolysis",
  "Hedgehog signaling",
  "Heme metabolism",
  "Hypoxia",
  "IL2-STAT5 signaling",
  "IL6-JAK-STAT3 signaling",
  "Inflammatory response",
  "IFN-α response",
  "IFN-γ response",
  "KRAS signaling down",
  "KRAS signaling up",
  "Mitotic spindle",
  "mTORC1 signaling",
  "MYC targets V1",
  "MYC targets V2",
  "Myogenesis",
  "Notch signaling",
  "Oxidative phosphorylation",
  "p53 pathway",
  "Pancreas beta cells",
  "Peroxisome",
  "PI3K-AKT-mTOR",
  "Protein secretion",
  "ROS pathway",
  "Spermatogenesis",
  "TGF-β signaling",
  "TNFα-NFκB signaling",
  "Unfolded protein response",
  "UV response down",
  "UV response up",
  "WNT-β-catenin signaling",
  "Xenobiotic metabolism"
)
library(dplyr)


diff_score <- diff_score %>%
  mutate(
    term_short = recode(
      term,
      
      "ADIPOGENESIS" = "Adipogenesis",
      "ALLOGRAFT_REJECTION" = "Allograft rejection",
      "ANDROGEN_RESPONSE" = "Androgen response",
      "ANGIOGENESIS" = "Angiogenesis",
      "APICAL_JUNCTION" = "Apical junction",
      "APICAL_SURFACE" = "Apical surface",
      "APOPTOSIS" = "Apoptosis",
      "BILE_ACID_METABOLISM" = "Bile acid metabolism",
      "CHOLESTEROL_HOMEOSTASIS" = "Cholesterol homeostasis",
      "COAGULATION" = "Coagulation",
      "COMPLEMENT" = "Complement",
      "DNA_REPAIR" = "DNA repair",
      "E2F_TARGETS" = "E2F targets",
      "EPITHELIAL_MESENCHYMAL_TRANSITION" = "EMT",
      "ESTROGEN_RESPONSE_EARLY" = "Estrogen response early",
      "ESTROGEN_RESPONSE_LATE" = "Estrogen response late",
      "FATTY_ACID_METABOLISM" = "Fatty acid metabolism",
      "G2M_CHECKPOINT" = "G2M checkpoint",
      "GLYCOLYSIS" = "Glycolysis",
      "HEDGEHOG_SIGNALING" = "Hedgehog signaling",
      "HEME_METABOLISM" = "Heme metabolism",
      "HYPOXIA" = "Hypoxia",
      "IL2_STAT5_SIGNALING" = "IL2-STAT5 signaling",
      "IL6_JAK_STAT3_SIGNALING" = "IL6-JAK-STAT3 signaling",
      "INFLAMMATORY_RESPONSE" = "Inflammatory response",
      "INTERFERON_ALPHA_RESPONSE" = "IFN-α response",
      "INTERFERON_GAMMA_RESPONSE" = "IFN-γ response",
      "KRAS_SIGNALING_DN" = "KRAS signaling down",
      "KRAS_SIGNALING_UP" = "KRAS signaling up",
      "MITOTIC_SPINDLE" = "Mitotic spindle",
      "MTORC1_SIGNALING" = "mTORC1 signaling",
      "MYC_TARGETS_V1" = "MYC targets V1",
      "MYC_TARGETS_V2" = "MYC targets V2",
      "MYOGENESIS" = "Myogenesis",
      "NOTCH_SIGNALING" = "Notch signaling",
      "OXIDATIVE_PHOSPHORYLATION" = "Oxidative phosphorylation",
      "P53_PATHWAY" = "p53 pathway",
      "PANCREAS_BETA_CELLS" = "Pancreas beta cells",
      "PEROXISOME" = "Peroxisome",
      "PI3K_AKT_MTOR_SIGNALING" = "PI3K-AKT-mTOR",
      "PROTEIN_SECRETION" = "Protein secretion",
      "REACTIVE_OXYGEN_SPECIES_PATHWAY" = "ROS pathway",
      "SPERMATOGENESIS" = "Spermatogenesis",
      "TGF_BETA_SIGNALING" = "TGF-β signaling",
      "TNFA_SIGNALING_VIA_NFKB" = "TNFα-NFκB signaling",
      "UNFOLDED_PROTEIN_RESPONSE" = "Unfolded protein response",
      "UV_RESPONSE_DN" = "UV response down",
      "UV_RESPONSE_UP" = "UV response up",
      "WNT_BETA_CATENIN_SIGNALING" = "WNT-β-catenin signaling",
      "XENOBIOTIC_METABOLISM" = "Xenobiotic metabolism"
    )
  )
rownames(hallmark_average) <- pathway_short

setdiff(unique(diff_score$term_short), rownames(hallmark_average))
blue_white_red <- colorRampPalette(c("#355070", "#F7F7F7", "#C06C84"))(100)
pdf("Hallmar_NSH.pdf", width = 9, height = 3)

pheatmap(t(t(scale(t(hallmark_average)))[unique(diff_score$term_short), c('NSH_1','NSH_2',"NSH_3","NSH_4","NSH_5")]),
         cluster_rows = F,  # rows are samples, so no clustering
         cluster_cols = T,  # columns are pathways, so cluster them
         color = blue_white_red,
         cellwidth = 10,   # cell width
         cellheight = 10,  # cell height
         treeheight_col = 10)  # column dendrogram height

dev.off()






# Figure3-clinical cohort subtyping #######
## Figure3-Subtype assignment and prognosis based on H_SCORE#################
# Load all required packages
library(tidyverse)
library(factoextra)
library(cluster)
library(NbClust)
library(pheatmap)
library(mclust)
library(ggplot2)
library(ComplexHeatmap)
library(viridis)
library(gridExtra)
library(survival)
library(survminer)

### Figure3-Part 1: clustering with multiple algorithms =============

# 1. Data preparation
data <- Result_IH %>%
  column_to_rownames("ID")

# Normalize the data so all metrics are on a comparable scale
data_scaled <- scale(data)

# 2. Determine the optimal number of clusters
set.seed(123) # set the seed to make results reproducible

# 2.1 Silhouette method
sil_plot <- fviz_nbclust(data_scaled, kmeans, method = "silhouette", k.max = 8) +
  labs(title = "Silhouette method for determining the optimal number of clusters")

# 2.2 Gap statistic

# Save the plot from the gap statistic method

pdf("best_subtype_cutoff_screening.pdf", width = 4, height = 6)

gap_plot <- fviz_nbclust(
  data_scaled,
  kmeans,
  method = "gap_stat",
  k.max = 8,
  nboot = 50
)
print(gap_plot)

dev.off()

# 2.3 Elbow method
wss_plot <- fviz_nbclust(data_scaled, kmeans, method = "wss", k.max = 8) +
  labs(title = "Elbow method for determining the optimal number of clusters")

# Show the plot for choosing the optimal number of clusters
grid.arrange(sil_plot, gap_plot, wss_plot, ncol = 3)

# 3. Run several clustering algorithms
k <- 4  # can be adjusted based on the results above

# 3.1 K-means clustering
set.seed(123)
km_res <- kmeans(data_scaled, centers = k)
km_clusters <- paste0("Modle", km_res$cluster)

# 3.2 Hierarchical clustering
hc_complete <- hclust(dist(data_scaled), method = "complete")
hc_average <- hclust(dist(data_scaled), method = "average")
hc_ward <- hclust(dist(data_scaled), method = "ward.D2")

# Cut the tree to get the clustering
hc_complete_clusters <- paste0("HC_C", cutree(hc_complete, k = k))
hc_average_clusters <- paste0("HC_A", cutree(hc_average, k = k))
hc_ward_clusters <- paste0("HC_W", cutree(hc_ward, k = k))

# 3.3 PAM clustering (Partitioning Around Medoids)
pam_res <- pam(data_scaled, k = k)
pam_clusters <- paste0("PAM", pam_res$clustering)

# 3.4 Model clustering (Model-based clustering)
mclust_res <- Mclust(data_scaled, G = k)
mclust_clusters <- paste0("MC", mclust_res$classification)

# 4. Combine all clustering results
cluster_results <- data.frame(
  ID = rownames(data),
  K_means = km_clusters,
  HC_Complete = hc_complete_clusters,
  HC_Average = hc_average_clusters,
  HC_Ward = hc_ward_clusters,
  PAM = pam_clusters,
  Mclust = mclust_clusters
)

# Add the original data columns
cluster_results <- cluster_results %>%
  left_join(Result_IH, by = "ID")

# 5. Bubble plot for each clustering method
generate_bubble_plot <- function(data, cluster_col, title) {
  data[[cluster_col]] <- factor(data[[cluster_col]])
  
  # compute statistics for each cluster
  gene_avg <- data %>%
    group_by(!!sym(cluster_col)) %>%
    summarise(
      NeuroD1 = mean(NeuroD1_Score, na.rm = TRUE),
      ASCL2 = mean(ASCL2_Score, na.rm = TRUE),
      SMAD9 = mean(SMAD9_Score, na.rm = TRUE),
      HOXC10 = mean(HOXC10_Score, na.rm = TRUE),
      n = n()
    )
  
  # Convert to long format, keeping the sample count
  gene_long <- gene_avg %>%
    pivot_longer(cols = c(NeuroD1, ASCL2, SMAD9, HOXC10),
                 names_to = "Gene", values_to = "Expression") %>%
    mutate(Gene = factor(Gene, levels = c("NeuroD1", "ASCL2", "SMAD9", "HOXC10")))
  
  # plotting
  p <- ggplot(gene_long, aes(x = !!sym(cluster_col), y = Gene)) +
    # bubble: size = expression, color = sample count
    geom_point(aes(size = Expression, fill = n), 
               shape = 21, color = "black", stroke = 0.5, alpha = 0.85) +
    
    # size range
    scale_size_continuous(
      range = c(4, 20),
      name = "H-score\n(mean)",
      breaks = scales::pretty_breaks(n = 4)
    ) +
    
    # color: gradient encodes sample count (Cell style usually uses red-blue or a single-hue gradient)
    scale_fill_gradient(
      low = "#deebf7", 
      high = "#08519c",
      name = "Sample\nsize (n)"
    ) +
    
    # Cell-style theme
    theme_classic(base_size = 12) +
    theme(
      # axes
      axis.line = element_line(linewidth = 0.8, color = "black"),
      axis.ticks = element_line(linewidth = 0.6, color = "black"),
      axis.ticks.length = unit(0.15, "cm"),
      axis.text = element_text(color = "black", size = 11),
      axis.text.x = element_text(angle = 0, hjust = 0.5, face = "bold",size = 14),
      axis.text.y = element_text(face = "bold",size = 14),
      axis.title = element_text(size = 14, face = "bold", color = "black"),
      
      # title
      plot.title = element_text(size = 13, face = "bold", hjust = 0, 
                                margin = margin(b = 10)),
      
      # legend
      legend.position = "right",
      legend.title = element_text(size = 10, face = "bold"),
      legend.text = element_text(size = 9),
      legend.key.size = unit(0.5, "cm"),
      legend.background = element_blank(),
      legend.box.spacing = unit(0.3, "cm"),
      
      # background
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA),
      panel.grid = element_blank(),
      
      # margins
      plot.margin = margin(10, 10, 10, 10)
    ) +
    
    labs(
      title = title,
      x = "Subtype",
      y = NULL
    ) +
    
    # adjust the y-axis range to fit the labels
    coord_cartesian(ylim = c(0.8, 4.5), clip = "off")
  
  return(p)
}

# Generate bubble plots for the various clustering methods
plot_data <- cluster_results
km_plot <- generate_bubble_plot(plot_data, "K_means", "K-means clustering")
hc_c_plot <- generate_bubble_plot(plot_data, "HC_Complete", "Hierarchical clustering (Complete)")
hc_a_plot <- generate_bubble_plot(plot_data, "HC_Average", "Hierarchical clustering (Average)")
hc_w_plot <- generate_bubble_plot(plot_data, "HC_Ward", "Hierarchical clustering (Ward)")
pam_plot <- generate_bubble_plot(plot_data, "PAM", "PAM clustering")
mc_plot <- generate_bubble_plot(plot_data, "Mclust", "Model-based clustering")

# Generate the figure
mc_plot <- generate_bubble_plot(plot_data, "Mclust", "Transcription Factor Expression Pattern")

# Save a high-resolution version
ggsave("Mclust_bubble_Cell_style.pdf", mc_plot, 
       width = 6, height = 4.5, dpi = 300)

# 6. Fix the heatmap code
for (method in c("K_means", "HC_Complete", "HC_Average", "HC_Ward", "PAM", "Mclust")) {
  # order data by cluster
  ordered_data <- plot_data %>%
    arrange(!!sym(method))
  
  # create expression matrix
  mat <- ordered_data %>%
    select(NeuroD1_Score, ASCL2_Score, SMAD9_Score, HOXC10_Score) %>%
    as.matrix()
  
  # Create colors for each clustering level
  cluster_levels <- unique(ordered_data[[method]])
  cluster_colors <- setNames(rainbow(length(cluster_levels)), cluster_levels)
  
  # create correct row annotation
  row_anno <- rowAnnotation(
    Cluster = ordered_data[[method]],
    col = list(Cluster = cluster_colors),
    show_legend = TRUE
  )
  
  # plot heatmap
  print(
    Heatmap(
      t(mat),  # transpose to 4 genes × n samples
      name = "H-score",
      column_title = paste("Sample clustering heatmap -", method),
      column_split = ordered_data[[method]],  # split "columns" (samples) by clustering
      cluster_columns = FALSE,
      cluster_rows = TRUE,
      show_column_names = FALSE,
      col = circlize::colorRamp2(c(0, 150, 300), c("blue", "white", "red")),
      top_annotation = HeatmapAnnotation(
        Cluster = ordered_data[[method]],
        col = list(Cluster = cluster_colors)
      ),
      row_names_side = "left"
    )
  )
}

### Figure3-Part 2: survival analysis  ############

# 7. Merge the clustering results with clinical data
merged_data_list <- list()

for (method in c("K_means", "HC_Complete", "HC_Average", "HC_Ward", "PAM", "Mclust")) {
  
  current_clusters <- cluster_results %>%
    dplyr::select(ID, !!rlang::sym(method))
  
  names(current_clusters)[2] <- "Subtype"
  
  merged_data <- Clinical %>%
    dplyr::left_join(current_clusters, by = c("ID" = "ID"))
  
  cat("\n", method, " clustering method:\n")
  cat("Samples successfully matched:", sum(!is.na(merged_data$Subtype)), "\n")
  cat("Samples without a matched subtype:", sum(is.na(merged_data$Subtype)), "\n")
  
  merged_data_list[[method]] <- merged_data
}
generate_survival_plots <- function(merged_data, method_name) {
  # Remove samples with unmatched subtype or missing survival data
  surv_data <- merged_data %>%
    filter(!is.na(Subtype)) %>%
    filter(!is.na(os_months) & !is.na(OS_event))
  
  dfs_data <- merged_data %>%
    filter(!is.na(Subtype)) %>%
    filter(!is.na(dfs_months) & !is.na(dfs_state))
  
  cat("\n", method_name, " OS analysis sample count:\n")
  print(table(surv_data$Subtype))
  
  cat("\n", method_name, " DFS analysis sample count:\n")
  print(table(dfs_data$Subtype))
  
  # Cell-style palette
  subtype_pal <- c(
    "MC1" = "#B53E2B",  # brick red
    "MC2" = "#355070",  # slate blue
    "MC3" = "#408444",  # forest green
    "MC4" = "#6E568C"   # muted violet
  )
  
  # Cell-style theme
  cell_theme <- theme_classic(base_size = 12) +
    theme(
      # title
      plot.title = element_text(size = 14, face = "bold", hjust = 0,
                                margin = margin(b = 10), color = "black"),
      
      # axis lines
      axis.line = element_line(linewidth = 0.8, color = "black"),
      axis.ticks = element_line(linewidth = 0.6, color = "black"),
      axis.ticks.length = unit(0.15, "cm"),
      
      # axis text
      axis.text = element_text(size = 11, color = "black"),
      axis.title = element_text(size = 12, face = "bold", color = "black"),
      axis.title.x = element_text(margin = margin(t = 10)),
      axis.title.y = element_text(margin = margin(r = 10)),
      
      # legend
      legend.title = element_text(size = 11, face = "bold"),
      legend.text = element_text(size = 10),
      legend.position = c(0.82, 0.85),
      legend.background = element_rect(fill = "white", color = NA),
      legend.key.size = unit(0.5, "cm"),
      legend.key = element_blank(),
      legend.spacing.y = unit(0.15, "cm"),
      
      # background
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA),
      panel.grid = element_blank(),
      plot.margin = margin(15, 15, 15, 15)
    )
  
  # risk table theme - with border lines
  risk_table_theme <- theme_cleantable() +
    theme(
      # risk table text
      axis.text.y = element_text(face = "bold", size = 10, color = "black"),
      axis.text.x = element_text(size = 10, color = "black"),
      plot.title = element_text(size = 10, face = "bold", hjust = 0),
      
      # add a border
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
      panel.background = element_rect(fill = "white", color = NA),
      
      # add grid lines
      panel.grid.major.x = element_line(color = "grey90", linewidth = 0.5),
      panel.grid.major.y = element_line(color = "grey90", linewidth = 0.5),
      
      plot.margin = margin(5, 5, 5, 5)
    )
  
  # OS survival curve
  if (length(unique(surv_data$Subtype)) < 2 || min(table(surv_data$Subtype)) < 1) {
    cat("Warning: too few samples or too few groups for OS analysis\n")
    os_plot <- NULL
  } else {
    fit_os <- survfit(Surv(os_months, OS_event) ~ Subtype, data = surv_data)
    
    os_plot <- ggsurvplot(
      fit_os,
      data = surv_data,
      
      # p-value settings
      pval = TRUE,
      pval.size = 4.5,
      pval.coord = c(2, 0.08),
      pval.method = FALSE,
      
      # confidence interval
      conf.int = FALSE,
      
      # risk table
      risk.table = TRUE,
      risk.table.height = 0.30,
      risk.table.y.text = TRUE,
      risk.table.fontsize = 4,
      risk.table.title = "Number at risk",
      tables.theme = risk_table_theme,
      
      # colors and lines
      palette = subtype_pal,
      linetype = "solid",
      size = 1.3,
      
      # labels
      title = "Overall Survival",
      xlab = "Time (months)",
      ylab = "Survival probability",
      legend.title = "Subtype",
      legend.labs = paste0("MC", 1:length(unique(surv_data$Subtype))),
      
      # theme
      ggtheme = cell_theme,
      
      # axes
      xlim = c(0, max(surv_data$os_months, na.rm = TRUE)),
      ylim = c(0, 1),
      break.x.by = 20,
      break.y.by = 0.25,
      
      # censoring marks
      surv.median.line = "none",
      censor = TRUE,
      censor.shape = "|",
      censor.size = 3.5
    )
    
    # OS pairwise comparisons
    if (length(unique(surv_data$Subtype)) > 2) {
      os_pairwise <- pairwise_survdiff(
        Surv(os_months, OS_event) ~ Subtype,
        data = surv_data,
        p.adjust.method = "BH"
      )
      cat("\n", method_name, "OS subtype pairwise comparison p-values:\n")
      print(os_pairwise$p.value)
    }
  }
  
  # DFS survival curve
  if (length(unique(dfs_data$Subtype)) < 2 || min(table(dfs_data$Subtype)) < 1) {
    cat("Warning: too few samples or too few groups for DFS analysis\n")
    dfs_plot <- NULL
  } else {
    fit_dfs <- survfit(Surv(dfs_months, dfs_state) ~ Subtype, data = dfs_data)
    
    dfs_plot <- ggsurvplot(
      fit_dfs,
      data = dfs_data,
      
      # p-value settings
      pval = TRUE,
      pval.size = 4.5,
      pval.coord = c(2, 0.08),
      pval.method = FALSE,
      
      # confidence interval
      conf.int = FALSE,
      
      # risk table
      risk.table = TRUE,
      risk.table.height = 0.30,
      risk.table.y.text = TRUE,
      risk.table.fontsize = 4,
      risk.table.title = "Number at risk",
      tables.theme = risk_table_theme,
      
      # colors and lines
      palette = subtype_pal,
      linetype = "solid",
      size = 1.3,
      
      # labels
      title = "Disease-Free Survival",
      xlab = "Time (months)",
      ylab = "Survival probability",
      legend.title = "Subtype",
      legend.labs = paste0("MC", 1:length(unique(dfs_data$Subtype))),
      
      # theme
      ggtheme = cell_theme,
      
      # axes
      xlim = c(0, max(dfs_data$dfs_months, na.rm = TRUE)),
      ylim = c(0, 1),
      break.x.by = 20,
      break.y.by = 0.25,
      
      # censoring marks
      surv.median.line = "none",
      censor = TRUE,
      censor.shape = "|",
      censor.size = 3.5
    )
    
    # DFS pairwise comparisons
    if (length(unique(dfs_data$Subtype)) > 2) {
      dfs_pairwise <- pairwise_survdiff(
        Surv(dfs_months, dfs_state) ~ Subtype,
        data = dfs_data,
        p.adjust.method = "BH"
      )
      cat("\n", method_name, "DFS subtype pairwise comparison p-values:\n")
      print(dfs_pairwise$p.value)
    }
  }
  
  return(list(os_plot = os_plot, dfs_plot = dfs_plot))
}

# Run survival analysis (unchanged)
survival_plots <- list()
for (method in names(merged_data_list)) {
  cat("\n\n===== Survival differences by", method, "clustering method =====\n")
  survival_plots[[method]] <- generate_survival_plots(merged_data_list[[method]], method)
}



# Show all survival curves (unchanged)
for (method in names(survival_plots)) {
  cat("\n\nShowing survival curves for", method, "\n")
  
  if (!is.null(survival_plots[[method]]$os_plot)) {
    print(survival_plots[[method]]$os_plot)
  } else {
    cat(method, "OS curve cannot be plotted\n")
  }
  
  if (!is.null(survival_plots[[method]]$dfs_plot)) {
    print(survival_plots[[method]]$dfs_plot)
  } else {
    cat(method, "DFS curve cannot be plotted\n")
  }
}
dev.off()
# Extra: save the Mclust PDF (optional)
if ("Mclust" %in% names(survival_plots)) {
  if (!is.null(survival_plots$Mclust$os_plot)) {
    pdf("Mclust_OS_Cell_style.pdf", width = 7, height = 7)
    print(survival_plots$Mclust$os_plot)
    dev.off()
  }
  
  if (!is.null(survival_plots$Mclust$dfs_plot)) {
    pdf("Mclust_DFS_Cell_style.pdf", width = 7, height = 7)
    print(survival_plots$Mclust$dfs_plot)
    dev.off()
  }
  
  cat("\n✓ Mclust survival curves saved to PDF\n")
}

# 11. Save clustering results
write.csv(cluster_results, "multi_clustering_results.csv", row.names = FALSE)

# Print the sample distribution of clusters for each method
for (method in c("K_means", "HC_Complete", "HC_Average", "HC_Ward", "PAM", "Mclust")) {
  cat("\n", method, " clustering sample distribution:\n")
  print(table(cluster_results[[method]]))
}

## Figure3
## Figure3-Clinical information heatmap###########
library(openxlsx)
str(Result_IH)
str(merged_data)

library(dplyr)

merged_data2 <- merged_data %>%
  left_join(Result_IH, by = "ID")

write.xlsx(
  merged_data2,
  file = "merged_data2.xlsx",
  rowNames = FALSE
)

str(merged_data2)


suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})



# Clean data
anno_df <- merged_data2 %>%
  mutate(
    sample_id = ID,
    # handle FIGO stage: keep only Roman numerals I-IV
    FIGO_stage = case_when(
      is.na(FIGO_detail) | FIGO_detail == "/" ~ NA_character_,
      grepl("^I[^IV]|^IA|^IB", FIGO_detail, ignore.case = TRUE) ~ "I",
      grepl("^II", FIGO_detail, ignore.case = TRUE) ~ "II",
      grepl("^III", FIGO_detail, ignore.case = TRUE) ~ "III",
      grepl("^IV", FIGO_detail, ignore.case = TRUE) ~ "IV",
      TRUE ~ NA_character_
    ),
    # convert to an ordered factor
    FIGO_stage = factor(FIGO_stage, levels = c("I", "II", "III", "IV")),
    # convert the survival event to a factor
    OS_status = factor(ifelse(OS_event == 1, "Dead", "Alive"), 
                       levels = c("Alive", "Dead")),
    # Subtype
    Subtype = factor(Subtype, levels = paste0("MC", 1:4)),
    # Age continuous variable
    Age_num = as.numeric(Age)
  ) %>%
  dplyr::select(sample_id, Subtype, OS_status, os_months, dfs_months, 
         FIGO_stage, SMAD9_Score, HOXC10_Score, NeuroD1_Score, 
         ASCL2_Score, Age_num)

# Convert to a data frame and set rownames
anno_df <- as.data.frame(anno_df)
rownames(anno_df) <- anno_df$sample_id

# Sample order: group by Subtype, then sort by age within group
anno_df <- anno_df %>%
  arrange(Subtype, Age_num)


# Subtype colors (dark, refined palette)
subtype_pal <- c(
  "MC1" = "#B53E2B",  # brick red
  "MC2" = "#355070",  # slate blue
  "MC3" = "#408444",  # forest green
  "MC4" = "#6E568C"   # muted violet
)

os_pal <- c(
  "Alive" = "#4F6D7A",  
  "Dead"  = "#C06C56"
)

# FIGO stage colors (light blue→dark blue)
figo_pal <- c(
  "I"   = "#BFD7EA",
  "II"  = "#5D90BA",
  "III" = "#355070",
  "IV"  = "#223D6C"
)


# H-score continuous gradient
# SMAD9: blue scale
smad9_col <- colorRamp2(
  c(0, 150, 300),
  c("#E8EEF3", "#5D90BA", "#223D6C")
)


# HOXC10: brown-purple scale
hoxc10_col <- colorRamp2(
  c(0, 150, 300),
  c("#F4E6D7", "#91612D", "#431A3D")
)


# NEUROD1: green scale
neurod1_col <- colorRamp2(
  c(0, 150, 300),
  c("#E6F0E6", "#408444", "#1B4332")
)


# ASCL2: rose-burgundy scale
ascl2_col <- colorRamp2(
  c(0, 150, 300),
  c("#F5E5E8", "#C06C84", "#7A142C")
)


# Continuous OS time gradient
# short survival -> long survival
os_months_col <- colorRamp2(
  c(
    0,
    median(anno_df$os_months, na.rm = TRUE),
    max(anno_df$os_months, na.rm = TRUE)
  ),
  c(
    "#F3E8C8",
    "#B53E2B",
    "#431A3D"
  )
)


# DFS time continuous gradient
dfs_months_col <- colorRamp2(
  c(
    0,
    median(anno_df$dfs_months, na.rm = TRUE),
    max(anno_df$dfs_months, na.rm = TRUE)
  ),
  c(
    "#E8F0E8",
    "#588157",
    "#223D6C"
  )
)


# Age continuous gradient
age_col <- colorRamp2(
  c(
    min(anno_df$Age_num, na.rm = TRUE),
    median(anno_df$Age_num, na.rm = TRUE),
    max(anno_df$Age_num, na.rm = TRUE)
  ),
  c(
    "#355070",
    "#E7BA52",
    "#B53E2B"
  )
)

# Color for NA
na_col <- "grey85"


ha_top <- HeatmapAnnotation(
  # row 1: Subtype
  Subtype = anno_df$Subtype,
  
  # row 2: survival status
  `OS status` = anno_df$OS_status,
  
  # row 3: OS time
  `OS (months)` = anno_df$os_months,
  
  # row 4: DFS time
  `DFS (months)` = anno_df$dfs_months,
  
  # row 5: FIGO stage (simplified)
  `FIGO stage` = anno_df$FIGO_stage,
  
  # row 6: SMAD9 H-score
  SMAD9 = anno_df$SMAD9_Score,
  
  # row 7: HOXC10 H-score
  HOXC10 = anno_df$HOXC10_Score,
  
  # row 8: NeuroD1 H-score
  NeuroD1 = anno_df$NeuroD1_Score,
  
  # row 9: ASCL2 H-score
  ASCL2 = anno_df$ASCL2_Score,
  
  # row 10: age
  Age = anno_df$Age_num,
  
  # Color mapping
  col = list(
    Subtype       = subtype_pal,
    `OS status`   = os_pal,
    `OS (months)` = os_months_col,
    `DFS (months)`= dfs_months_col,
    `FIGO stage`  = figo_pal,
    SMAD9         = smad9_col,
    HOXC10        = hoxc10_col,
    NeuroD1       = neurod1_col,
    ASCL2         = ascl2_col,
    Age           = age_col
  ),
  
  na_col = na_col,
  annotation_name_side = "left",
  annotation_name_gp = gpar(fontsize = 11, fontface = "bold"),
  
  # adjust row height
  height = unit(10, "cm"),
  gap = unit(1.5, "mm"),
  
  # Legend parameters
  annotation_legend_param = list(
    Subtype = list(
      title = "Subtype",
      title_gp = gpar(fontsize = 11, fontface = "bold"),
      labels_gp = gpar(fontsize = 10),
      grid_height = unit(5, "mm"),
      grid_width = unit(5, "mm")
    ),
    `OS status` = list(
      title = "OS status",
      title_gp = gpar(fontsize = 11, fontface = "bold"),
      labels_gp = gpar(fontsize = 10),
      grid_height = unit(5, "mm"),
      grid_width = unit(5, "mm")
    ),
    `FIGO stage` = list(
      title = "FIGO stage",
      title_gp = gpar(fontsize = 11, fontface = "bold"),
      labels_gp = gpar(fontsize = 10),
      grid_height = unit(5, "mm"),
      grid_width = unit(5, "mm"),
      # set the legend order explicitly
      at = c("I", "II", "III", "IV")
    ),
    `OS (months)` = list(
      title = "OS (months)",
      title_gp = gpar(fontsize = 11, fontface = "bold"),
      at = pretty(anno_df$os_months, n = 3)
    ),
    `DFS (months)` = list(
      title = "DFS (months)",
      title_gp = gpar(fontsize = 11, fontface = "bold"),
      at = pretty(anno_df$dfs_months, n = 3)
    ),
    SMAD9 = list(
      title = "SMAD9\nH-score",
      title_gp = gpar(fontsize = 11, fontface = "bold"),
      at = c(0, 150, 300)
    ),
    HOXC10 = list(
      title = "HOXC10\nH-score",
      title_gp = gpar(fontsize = 11, fontface = "bold"),
      at = c(0, 150, 300)
    ),
    NeuroD1 = list(
      title = "NeuroD1\nH-score",
      title_gp = gpar(fontsize = 11, fontface = "bold"),
      at = c(0, 150, 300)
    ),
    ASCL2 = list(
      title = "ASCL2\nH-score",
      title_gp = gpar(fontsize = 11, fontface = "bold"),
      at = c(0, 150, 300)
    ),
    Age = list(
      title = "Age",
      title_gp = gpar(fontsize = 11, fontface = "bold"),
      at = pretty(anno_df$Age_num, n = 3)
    )
  )
)


dummy_mat <- matrix(0, nrow = 1, ncol = nrow(anno_df))
colnames(dummy_mat) <- rownames(anno_df)
rownames(dummy_mat) <- " "

ht <- Heatmap(
  dummy_mat,
  name = " ",
  col = c("0" = "white"),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = FALSE,
  show_column_names = FALSE,
  column_split = anno_df$Subtype,  # split columns by Subtype
  column_title_gp = gpar(fontsize = 12, fontface = "bold"),
  top_annotation = ha_top,
  width = ncol(dummy_mat) * unit(3, "mm"),
  show_heatmap_legend = FALSE,
  border = TRUE
)


pdf("Clinical_Annotation_Cell_style.pdf", width = 18, height = 8)
draw(ht, 
     heatmap_legend_side = "right",
     annotation_legend_side = "right",
     padding = unit(c(2, 15, 2, 2), "mm"))
dev.off()

cat("\n✅ Clinical sample information plot saved to: Clinical_Annotation_Cell_style.pdf\n")

# Also save a PNG (optional)
png("Clinical_Annotation_Cell_style.png", width = 18, height = 8, 
    units = "in", res = 300, bg = "white")
draw(ht, 
     heatmap_legend_side = "right",
     annotation_legend_side = "right",
     padding = unit(c(2, 15, 2, 2), "mm"))
dev.off()

cat("✅ Also saved PNG: Clinical_Annotation_Cell_style.png\n")



cat("\n========== Sample distribution summary ==========\n")
cat("\nNumber of samples per subtype:\n")
print(table(anno_df$Subtype))

cat("\nSurvival status by subtype:\n")
print(table(anno_df$Subtype, anno_df$OS_status))

cat("\nFIGO stage by subtype (simplified):\n")
print(table(anno_df$Subtype, anno_df$FIGO_stage, useNA = "ifany"))

cat("\nMedian age by subtype:\n")
print(
  anno_df %>%
    group_by(Subtype) %>%
    summarise(
      n = n(),
      Age_median = median(Age_num, na.rm = TRUE),
      OS_median = median(os_months, na.rm = TRUE),
      DFS_median = median(dfs_months, na.rm = TRUE)
    )
)

## Figure3-H-score survival analysis#########
# Combine median-split and optimal-cutpoint grouping

suppressPackageStartupMessages({
  library(tidyverse)
  library(survival)
  library(survminer)
  library(gridExtra)
})

##### ============ 1. Data preparation ============

colnames(Result_IH)

analysis_data <- Result_IH %>%
  dplyr::rename(
    SMAD9 = SMAD9_Score,
    HOXC10 = HOXC10_Score,
    NeuroD1 = NeuroD1_Score,
    ASCL2 = ASCL2_Score
  ) %>%
  dplyr::left_join(Clinical, by = "ID")

colnames(analysis_data)


# OS data
os_data <- analysis_data %>%
  filter(!is.na(os_months) & !is.na(OS_event))

# DFS data
dfs_data <- analysis_data %>%
  filter(!is.na(dfs_months) & !is.na(dfs_state))

cat("\n========== Number of samples ==========\n")
cat("Samples for OS analysis:", nrow(os_data), "\n")
cat("Samples for DFS analysis:", nrow(dfs_data), "\n\n")

# Marker list
markers <- c("NeuroD1", "ASCL2", "SMAD9", "HOXC10")


##### ============ 2. Cell-style theme ============

cell_theme <- theme_classic(base_size = 12) +
  theme(
    # title
    plot.title = element_text(size = 14, face = "bold", hjust = 0,
                              margin = margin(b = 10), color = "black"),
    
    # axis lines
    axis.line = element_line(linewidth = 0.8, color = "black"),
    axis.ticks = element_line(linewidth = 0.6, color = "black"),
    axis.ticks.length = unit(0.15, "cm"),
    
    # axis text
    axis.text = element_text(size = 11, color = "black"),
    axis.title = element_text(size = 12, face = "bold", color = "black"),
    axis.title.x = element_text(margin = margin(t = 10)),
    axis.title.y = element_text(margin = margin(r = 10)),
    
    # legend
    legend.title = element_text(size = 11, face = "bold"),
    legend.text = element_text(size = 10),
    legend.position = c(0.82, 0.85),
    legend.background = element_rect(fill = "white", color = NA),
    legend.key.size = unit(0.5, "cm"),
    legend.key = element_blank(),
    legend.spacing.y = unit(0.15, "cm"),
    
    # background
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    panel.grid = element_blank(),
    plot.margin = margin(15, 15, 15, 15)
  )

# Risk table theme - with frame lines
risk_table_theme <- theme_cleantable() +
  theme(
    # risk table text
    axis.text.y = element_text(face = "bold", size = 10, color = "black"),
    axis.text.x = element_text(size = 10, color = "black"),
    plot.title = element_text(size = 10, face = "bold", hjust = 0),
    
    # add a border
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    panel.background = element_rect(fill = "white", color = NA),
    
    # add grid lines
    panel.grid.major.x = element_line(color = "grey90", linewidth = 0.5),
    panel.grid.major.y = element_line(color = "grey90", linewidth = 0.5),
    
    plot.margin = margin(5, 5, 5, 5)
  )


##### ============ 3. Grouping functions (two cutoff modes supported)============

create_groups <- function(data, markers, cutoff_method = "median",
                          time_var = "os_months", event_var = "OS_event") {
  
  result_data <- data
  cutpoints <- list()
  
  for (marker in markers) {
    if (cutoff_method == "median") {
      # median split
      cutpoint <- median(data[[marker]], na.rm = TRUE)
      
    } else if (cutoff_method == "optimal") {
      # optimal cutoff (requires the survminer package)
      tryCatch({
        res.cut <- surv_cutpoint(
          data = data,
          time = time_var,
          event = event_var,
          variables = marker,
          minprop = 0.1,
          progressbar = FALSE
        )
        cutpoint <- res.cut$cutpoint[1, "cutpoint"]
      }, error = function(e) {
        warning(paste(marker, "failed to compute the optimal cutoff; using the median"))
        cutpoint <- median(data[[marker]], na.rm = TRUE)
      })
    }
    
    # save the cutoff
    cutpoints[[marker]] <- cutpoint
    
    # create the groups
    group_var <- paste0(marker, "_group")
    result_data[[group_var]] <- ifelse(
      result_data[[marker]] >= cutpoint,
      "High", "Low"
    )
    result_data[[group_var]] <- factor(
      result_data[[group_var]],
      levels = c("Low", "High")
    )
  }
  
  return(list(data = result_data, cutpoints = cutpoints))
}


##### ============ 4. Survival analysis plotting functions (optimized)============

create_survival_plot <- function(data, marker, cutpoint,
                                 survival_type = "OS",
                                 time_var, event_var) {
  
  group_var <- paste0(marker, "_group")
  
  # Remove missing values
  complete_data <- data %>%
    filter(!is.na(.data[[time_var]]) &
             !is.na(.data[[event_var]]) &
             !is.na(.data[[group_var]]))
  
  # check sample size
  if (nrow(complete_data) < 10) {
    warning(paste(marker, survival_type, "insufficient sample size"))
    return(NULL)
  }
  
  # Extract the actual column data
  time_data <- complete_data[[time_var]]
  event_data <- complete_data[[event_var]]
  group_data <- complete_data[[group_var]]
  
  # create survival object
  surv_obj <- Surv(time_data, event_data)
  
  # Cox model
  cox_model <- coxph(surv_obj ~ group_data)
  
  # Extract HR and CI
  if (length(coef(cox_model)) > 0 && !is.na(coef(cox_model)[1])) {
    hr <- round(exp(coef(cox_model)), 2)
    ci <- round(exp(confint(cox_model)), 2)
    hr_text <- paste0("HR = ", hr, "\n95% CI: ", ci[1], "-", ci[2])
  } else {
    hr_text <- "HR not available"
  }
  
  # Prepare plotting data
  plot_data <- complete_data
  plot_data$group <- group_data
  plot_data$surv_time <- time_data
  plot_data$surv_event <- event_data
  
  # create survfit object
  fit <- survfit(Surv(surv_time, surv_event) ~ group, data = plot_data)
  
  # palette (by survival type)
  if (survival_type == "OS") {
    colors <- c("#4DBBD5", "#E64B35")  # blue-red
    ylab <- "Overall survival probability"
  } else {
    colors <- c("#00A087", "#DC0000")  # green-red
    ylab <- "Disease-free survival probability"
  }
  
  # create survival curve
  p <- ggsurvplot(
    fit,
    data = plot_data,
    
    # p-value settings
    pval = TRUE,
    pval.size = 4.5,
    pval.coord = c(2, 0.08),
    pval.method = FALSE,
    
    # confidence interval
    conf.int = TRUE,
    conf.int.alpha = 0.15,
    
    # risk table
    risk.table = TRUE,
    risk.table.height = 0.30,
    risk.table.y.text = TRUE,
    risk.table.fontsize = 4,
    risk.table.title = "Number at risk",
    tables.theme = risk_table_theme,
    
    # colors and lines
    palette = colors,
    linetype = "solid",
    size = 1.3,
    
    # labels
    title = paste0(survival_type, ": ", marker, " H-score"),
    xlab = "Time (months)",
    ylab = ylab,
    legend.title = paste0(marker, " H-score"),
    legend.labs = c("Low", "High"),
    
    # theme
    ggtheme = cell_theme,
    
    # axes
    xlim = c(0, max(time_data, na.rm = TRUE)),
    ylim = c(0, 1),
    break.x.by = 20,
    break.y.by = 0.25,
    
    # censoring marks
    surv.median.line = "none",
    censor = TRUE,
    censor.shape = "|",
    censor.size = 3.5
  )
  
  # Add HR annotation (bottom right)
  max_time <- max(time_data, na.rm = TRUE)
  p$plot <- p$plot +
    annotate(
      "text",
      x = max_time * 0.75,
      y = 0.15,
      label = hr_text,
      size = 4,
      fontface = "bold",
      hjust = 0
    ) +
    # annotate the cutoff
    annotate(
      "text",
      x = max_time * 0.02,
      y = 0.95,
      label = paste0("Cutpoint = ", round(cutpoint, 1)),
      size = 3.5,
      fontface = "bold",
      hjust = 0
    )
  
  return(p)
}


##### ============ 5. Batch survival analysis function ============

batch_survival_analysis <- function(data, markers, cutoff_method = "median",
                                    survival_type = "OS") {
  
  # determine time and event variables
  if (survival_type == "OS") {
    time_var <- "os_months"
    event_var <- "OS_event"
  } else {
    time_var <- "dfs_months"
    event_var <- "dfs_state"
  }
  
  # create groups
  cat("\n========== Creating groups for", cutoff_method, " (", survival_type, ") ==========\n")
  grouped <- create_groups(data, markers, cutoff_method, time_var, event_var)
  group_data <- grouped$data
  cutpoints <- grouped$cutpoints
  
  # print cutpoint
  cat("\nCutoff values:\n")
  print(data.frame(
    Marker = names(cutpoints),
    Cutpoint = round(unlist(cutpoints), 2)
  ))
  
  # print group statistics
  cat("\nSamples per group:\n")
  for (marker in markers) {
    group_var <- paste0(marker, "_group")
    cat(marker, ":\n")
    print(table(group_data[[group_var]], useNA = "ifany"))
  }
  
  # create survival curve
  plots <- list()
  results <- data.frame(
    Marker = character(),
    Cutpoint = numeric(),
    HR = numeric(),
    CI_lower = numeric(),
    CI_upper = numeric(),
    P_value = numeric(),
    stringsAsFactors = FALSE
  )
  
  for (marker in markers) {
    cat("\nAnalyzing", marker, "...\n")
    
    # create the plot
    p <- tryCatch({
      create_survival_plot(
        data = group_data,
        marker = marker,
        cutpoint = cutpoints[[marker]],
        survival_type = survival_type,
        time_var = time_var,
        event_var = event_var
      )
    }, error = function(e) {
      warning(paste("Failed to create", marker, "survival curve:", e$message))
      return(NULL)
    })
    
    if (!is.null(p)) {
      plots[[marker]] <- p
      cat("✓", marker, "done\n")
      
      # extract the statistics
      group_var <- paste0(marker, "_group")
      complete_data <- group_data %>%
        filter(!is.na(.data[[time_var]]) &
                 !is.na(.data[[event_var]]) &
                 !is.na(.data[[group_var]]))
      
      time_data <- complete_data[[time_var]]
      event_data <- complete_data[[event_var]]
      group_vec <- complete_data[[group_var]]
      
      surv_obj <- Surv(time_data, event_data)
      
      cox <- coxph(surv_obj ~ group_vec)
      log_rank <- survdiff(surv_obj ~ group_vec)
      
      if (length(coef(cox)) > 0) {
        hr <- exp(coef(cox))
        ci <- exp(confint(cox))
        p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
        
        results <- rbind(results, data.frame(
          Marker = marker,
          Cutpoint = round(cutpoints[[marker]], 3),
          HR = round(hr, 3),
          CI_lower = round(ci[1], 3),
          CI_upper = round(ci[2], 3),
          P_value = round(p_value, 4)
        ))
      }
    }
  }
  
  return(list(
    plots = plots,
    results = results,
    cutpoints = cutpoints
  ))
}


##### ============ 6. Run the analysis ============

# --- 6.1 Median grouping ---
cat("\n\n########## Median grouping analysis ##########\n")


str(os_data)

# OS - median
os_median <- batch_survival_analysis(
  data = os_data,
  markers = markers,
  cutoff_method = "median",
  survival_type = "OS"
)

# DFS - median
dfs_median <- batch_survival_analysis(
  data = dfs_data,
  markers = markers,
  cutoff_method = "median",
  survival_type = "DFS"
)

# --- 6.2 Optimal cutoff grouping ---
cat("\n\n########## Optimal cutoff grouping analysis ##########\n")

# OS - optimal cutoff
os_optimal <- batch_survival_analysis(
  data = os_data,
  markers = markers,
  cutoff_method = "optimal",
  survival_type = "OS"
)

# DFS - optimal cutoff
dfs_optimal <- batch_survival_analysis(
  data = dfs_data,
  markers = markers,
  cutoff_method = "optimal",
  survival_type = "DFS"
)

##### ============ 7. Save results ============

# --- 7.1 Save the statistics table ---
write.csv(os_median$results, "OS_Hscore_median_results.csv", row.names = FALSE)
write.csv(dfs_median$results, "DFS_Hscore_median_results.csv", row.names = FALSE)
write.csv(os_optimal$results, "OS_Hscore_optimal_results.csv", row.names = FALSE)
write.csv(dfs_optimal$results, "DFS_Hscore_optimal_results.csv", row.names = FALSE)

cat("\n✓ Summary table saved\n")

# --- 7.2 Save the cutoffs ---
cutpoints_summary <- data.frame(
  Marker = markers,
  OS_median = sapply(markers, function(m) os_median$cutpoints[[m]]),
  OS_optimal = sapply(markers, function(m) os_optimal$cutpoints[[m]]),
  DFS_median = sapply(markers, function(m) dfs_median$cutpoints[[m]]),
  DFS_optimal = sapply(markers, function(m) dfs_optimal$cutpoints[[m]])
)
write.csv(cutpoints_summary, "Hscore_cutpoints_summary.csv", row.names = FALSE)

cat("✓ Cutoff summary saved\n")

# --- 7.3 Save survival curves as PDF ---
# OS - median grouping (one PDF per marker)
for (marker in names(os_median$plots)) {
  filename <- paste0("OS_Hscore_median_", marker, "_Cell_style.pdf")
  pdf(filename, width = 7, height = 7)
  print(os_median$plots[[marker]])
  dev.off()
  cat("✓", filename, "\n")
}

# DFS - median grouping (one PDF per marker)
for (marker in names(dfs_median$plots)) {
  filename <- paste0("DFS_Hscore_median_", marker, "_Cell_style.pdf")
  pdf(filename, width = 7, height = 7)
  print(dfs_median$plots[[marker]])
  dev.off()
  cat("✓", filename, "\n")
}

# OS - optimal cutoff (one PDF per marker)
for (marker in names(os_optimal$plots)) {
  filename <- paste0("OS_Hscore_optimal_", marker, "_Cell_style.pdf")
  pdf(filename, width = 7, height = 7)
  print(os_optimal$plots[[marker]])
  dev.off()
  cat("✓", filename, "\n")
}

# DFS - optimal cutoff (one PDF per marker)
for (marker in names(dfs_optimal$plots)) {
  filename <- paste0("DFS_Hscore_optimal_", marker, "_Cell_style.pdf")
  pdf(filename, width = 7, height = 7)
  print(dfs_optimal$plots[[marker]])
  dev.off()
  cat("✓", filename, "\n")
}

## Figure3-InfCNV analysis########
unique(all_celltype_new$main_type)
unique(NSH_NMF$new_celltype)

table(NSH_NMF$new_celltype)
table(all_celltype_new$main_type)

# Method 1: find shared cells and filter
# Get all cell barcodes in the NSH object
NSH_cells <- colnames(NSH_NMF)

# Get the NSH subtype cells from all_celltype_new
all_NSH_cells <- colnames(all_celltype_new)[all_celltype_new$main_type == "NSH"]

# Find the shared cells
common_cells <- intersect(all_NSH_cells, NSH_cells)

# Find the NSH cells to remove from all_celltype_new
cells_to_remove <- setdiff(all_NSH_cells, common_cells)

# Inspect the statistics
cat("Total NSH cells in all_celltype_new:", length(all_NSH_cells), "\n")
cat("Total cells in NSH object:", length(NSH_cells), "\n")
cat("Shared cells:", length(common_cells), "\n")
cat("Number of cells to remove:", length(cells_to_remove), "\n")

# Keep shared cells and drop the rest
# Get all cells to keep from all_celltype_new (non-NSH cells + shared NSH cells)
cells_to_keep <- c(
  colnames(all_celltype_new)[all_celltype_new$main_type != "NSH"],  # all non-NSH cells
  common_cells  # shared NSH cells
)

# Filter the object
all_celltype_new <- subset(all_celltype_new, cells = cells_to_keep)

# Verify the results
table(all_celltype_new$main_type)


all_celltype_new$NSH_subtype <- as.character(all_celltype_new$main_type)

# Get the cell barcodes and matching subtypes from NSH_NMF
NSH_cells <- data.frame(
  barcode = rownames(NSH_NMF@meta.data),
  subtype = as.character(NSH_NMF$new_celltype),
  stringsAsFactors = FALSE
)

# Find the cells that also exist in all_celltype_new
common_cells <- intersect(rownames(all_celltype_new@meta.data), NSH_cells$barcode)

# Update only these shared cells
all_celltype_new@meta.data[common_cells, "NSH_subtype"] <- 
  NSH_cells$subtype[match(common_cells, NSH_cells$barcode)]

# Verify the results
table(all_celltype_new$NSH_subtype)
table(all_celltype_new$main_type)
table(all_celltype_new$subtype)


# Inspect the distribution of NSH cells
table(all_celltype_new$NSH_subtype[all_celltype_new$main_type == "NSH"])

library(dplyr)
library(Seurat)
library(tidyverse)
library(patchwork)
library(infercnv)
Sys.setenv(JAGS_HOME= "C:/Program Files/JAGS/JAGS-4.3.1")


## Gene position file
pos=read.table("human.gene.positions")
pos1=distinct(pos,V7,.keep_all = TRUE)
rownames(pos1)=pos1$V7
pos2=select(pos1,V7,V2,V3,V4)
View(pos2)

write.table(pos2, 'geneLocate.txt', row.names=F, col.names=F, sep='\t')


## Expression matrix file
Idents(all_celltype_new) <-  "main_type"

target_types <- c("NSH", "T/NK cells", "Endothelial cells")

scRNA1 <- subset(all_celltype_new, subset = main_type %in% target_types)

unique(scRNA1$NSH_subtype)

exprMatrix <- as.matrix(GetAssayData(scRNA1, slot='counts'))
colnames(scRNA1@meta.data)

groupFiles='groupFiles.txt'

dim(exprMatrix)
colnames(exprMatrix)
scRNA1$batchid
dim(scRNA1)
## Cell classification file (annotation)
NSH_subtype
cellAnnota <- subset(scRNA1@meta.data, select='NSH_subtype')

dim(cellAnnota)

table(cellAnnota$NSH_subtype)

write.table(cellAnnota,file ="groupFiles.txt",sep = '\t',col.names = F)

## Final run

infercnv_obj = CreateInfercnvObject(raw_counts_matrix=exprMatrix,
                                    annotations_file="groupFiles.txt",
                                    delim="\t",
                                    gene_order_file= "geneLocate.txt",
                                    ref_group_names=c("Endothelial cells","T/NK cells"))


#The ref_group_names argument is filled from the cell annotation file; in the example these two cell groups are non-malignant, so they serve as the reference;
#ref_group_names=NULL uses the mean expression of all cells as the reference; in this mode it is best to ensure enough variation between cells

# Check the number of physical cores (works on some Linux/Mac systems)
parallel::detectCores(logical = FALSE)

infercnv_obj2 = infercnv::run(infercnv_obj,
                              write_expr_matrix=T,
                              cutoff=0.1, # use 1 for smart-seq, 0.1 for 10x-genomics 
                              out_dir=  'cnv/' ,  # output
                              cluster_by_groups=T,   # split by cell source first, then hierarchical clustering
                              hclust_method="ward.D2",
                              denoise=T,
                              HMM=F,           # remove background noise; slow
                              plot_steps=F,
                              num_threads = 40)# multithreading



### Boxplot visualization
cnv_score_table = data.table::fread("cnv/infercnv.observations.txt", 
                                    data.table = F) %>% column_to_rownames(var = 'V1')

cellAnnota <- read.table(
  "groupFiles.txt",
  sep = "\t",
  header = FALSE,
  stringsAsFactors = FALSE
)

library(scales)

cnvScore <- function(data){
  data <- data %>% as.matrix() %>%
    t() %>% 
    scale() %>% 
    rescale(to=c(-1, 1)) %>% 
    t()
  cnv_score <- as.data.frame(colSums(data * data))
  return(cnv_score)
}

cnv_score <- cnvScore(cnv_score_table)
library(ggpubr)
# Merge CNV scores with cell type information
cnv_score <- cbind(cnv_score, cellAnnota[row.names(cnv_score),])

names(cnv_score) <- c('cnv_score', 'celltype')

## Extract the metadata mapping to plot subtypes and mutation status
# Extract the group and cluster columns from metadata_epi4

metadata <- all_celltype_new@meta.data

metadata$subtype

metadata_subset <- metadata[, c("batchid", "subtype")]

# Make rownames consistent, merge, and keep the shared rownames
merged_data <- merge(metadata_subset, cnv_score, by = "row.names", all = FALSE)

rownames(merged_data) <- merged_data$Row.names

# Drop the Row.names column if not needed
merged_data <- merged_data[, -1]

# Inspect the results
head(merged_data)

library(dplyr)

subtype_map <- c(
  "NSH_1" = "NECC-S",
  "NSH_2" = "NECC-N",
  "NSH_3" = "NECC-H",
  "NSH_4" = "NECC-A",
  "NSH_5" = "CSCC"
)

x <- as.character(merged_data$subtype)
matched <- match(x, names(subtype_map))
x[!is.na(matched)] <- unname(subtype_map[matched[!is.na(matched)]])

merged_data$subtype <- x

unique(merged_data$subtype)
unique(merged_data$subtype)

# Plot a boxplot
color <- ggsci::pal_aaas()(10)

unique(merged_data$subtype)

ggplot(merged_data, aes(reorder(subtype, cnv_score), cnv_score, color = subtype)) +
  geom_boxplot() +
  # scale_color_manual(values = color) +
  theme(panel.background = element_blank()) +
  theme(axis.line = element_line(colour = "black")) +
  theme(axis.title.x = element_blank()) +
  theme(legend.position = "NA") +
  labs(x = '', y = 'CNV Scores', title = '') +
  theme(axis.title.y = element_text(size = 15)) +
  theme(axis.text.x = element_text(size = 15, angle = 45, vjust = 1, hjust = 1)) +
  stat_compare_means()


subtype_map2 <- c(
  "SMAD9 subtype"    = "NECC-S",
  "NEUROD1 subtype"  = "NECC-N",
  "HOXC10 subtype"   = "NECC-H",
  "ASCL2 subtype"    = "NECC-A",
  "Squamous cell"    = "CSCC"
)

merged_data$subtype_short <- subtype_map2[
  as.character(merged_data$subtype)
]

unique(merged_data$subtype_short)
library(ggplot2)
library(ggridges)

str(cnv_score)

ggplot(cnv_score, aes(x = cnv_score, y = celltype)) + geom_density_ridges()


pdf("Figure3_NSH_CNV.pdf", width = 9, height =10)

P2 <- ggplot(
  merged_data,
  aes(
    x = cnv_score,
    y = subtype_short,
    fill = after_stat(0.5 - abs(0.5 - ecdf))
  )
) +
  stat_density_ridges(
    geom = "density_ridges_gradient",
    calc_ecdf = TRUE
  ) +
  scale_fill_viridis_c(
    name = "Tail probability",
    option = "cividis",  # options: viridis, plasma, magma, inferno, cividis
    direction = -1
  ) +
  theme_bw(base_size = 20) +
  theme(axis.text = element_text(colour = "black")) +
  coord_cartesian(xlim = c(0, 300))

P2

print(P2)

dev.off()

library(RColorBrewer)


# Redraw the CNV heatmap (optional)
infercnv::plot_cnv(infercnv_obj2, 
                   plot_chr_scale = T, 
                   output_filename = "better_plot", 
                   cluster_by_groups=TRUE,
                   output_format = "pdf")
#  cluster_references = FALSE, keep in sync with the code above
saveRDS(infercnv_obj2,file = "infercnv_obj2.rds")


# Figure4-exploration of T cells and B cells###############
## Figure4-T subtype annotation in NECC##########
all_celltype$new_celltype
T_cell <- subset(all_celltype, subset = new_celltype == "T_cell")


meta.data <- T_cell@meta.data

# Drop all columns starting with RNA_snn_res
meta.data <- meta.data[, !grepl("^RNA_snn_res", colnames(meta.data))]

T_cell@meta.data <- meta.data

meta.data <- T_cell@meta.data

VlnPlot(T_cell, features = c("nFeature_RNA", "nCount_RNA", "percent.mt","percent.HB"),pt.size = 0, ncol = 3)

# Step 1: data normalization
T_cell <- NormalizeData(T_cell, normalization.method = "LogNormalize", scale.factor = 10000)
print("Data normalization complete")

# Step 2: select highly variable features, excluding the specified genes
# First find all highly variable genes
T_cell <- FindVariableFeatures(T_cell, selection.method = "vst", nfeatures = 2000)
print("Initial highly variable gene selection complete")

# Get the current highly variable genes
var_genes <- VariableFeatures(T_cell)
print(paste("Number of initially selected highly variable genes:", length(var_genes)))
print(var_genes)
# Prepare the list of genes to remove
Gene_Delet <- unlist(Gene_Delet)
Gene_Delet <- Gene_Delet[!is.na(Gene_Delet)]
Gene_Delet <- unique(Gene_Delet)


IG_genes <- rownames(T_cell)[grepl("^IG[HLKMVJ]", rownames(T_cell), ignore.case = TRUE)]


# Match all TCR genes with a regex pattern

# Usage example
# Assume the gene names of your cell data are in the gene_names vector
gene_names <- rownames(T_cell@assays$RNA)

# Identify all TCR genes
Tcr_genes <- identify_tcr_genes(gene_names)


all_genes_to_remove <- c(IG_genes,Tcr_genes,Gene_Delet)

print(paste("Total number of genes to exclude from the highly variable genes:", length(all_genes_to_remove)))


# Remove unwanted genes from the highly variable genes
current_var_genes <- VariableFeatures(T_cell)
clean_var_genes <- setdiff(current_var_genes, all_genes_to_remove)
print(paste("Number of highly variable genes after removing blacklisted genes:", length(clean_var_genes)))

# Set the cleaned highly variable genes back in the Seurat object
VariableFeatures(T_cell) <- clean_var_genes
print(paste("Number of highly variable genes used:", length(VariableFeatures(T_cell))))

### Equivalent to T_cell@assays$RNA@var.features
top10 <- head(VariableFeatures(T_cell))
### Plot with VariableFeaturePlot
plot1 <- VariableFeaturePlot(T_cell)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot2
# Step 3: scale the data
# Also regress out counts, mitochondrial content and cell cycle
T_cell <- ScaleData(T_cell, vars.to.regress = c("S.Score", "G2M.Score", "percent.mt", "nCount_RNA"))

print("Data scaling complete")

# Step 4: run PCA
T_cell <- RunPCA(T_cell, features = VariableFeatures(object = T_cell))
print("PCA complete")
DimPlot(T_cell, reduction = "pca")
### Choose a suitable number of PCA dimensions
##Inspect genes across different dimensions
VizDimLoadings(object = T_cell)

## Method 1
ElbowPlot(T_cell)
## Method 2
# Load the required packages
library(findPC)

# Assume scRNA is your Seurat object

# Extract PCA standard deviations (stdev) in descending order
stdev_sorted <- sort(T_cell@reductions$pca@stdev, decreasing = TRUE)

# Inspect the standard deviations after sorting
print(stdev_sorted)

# Use findPC to determine the optimal number of PCs
# Note: number should be a range or a vector of values, not a single value
# Below we inspect the first 50 PCs

result <- findPC(
  sdev = stdev_sorted, # standard deviations already sorted in descending order
  number = 50,       # examine the first 1 to 50 PCs
  method = "all",      # evaluate all available methods; default is "perpendicular line"
  figure = TRUE        # draw the result figure
)

# Print the findPC results
print(result)

## Method 3

library(PCAtools)
elbow <- findElbowPoint(stdev_sorted)

## Method 4
DimHeatmap(T_cell, dims = 1:12, cells = 500, balanced = TRUE)

unique(meta.data$orig.ident)
# Step 5: run Harmony for batch correction
dims_use <- 1:16
unique(T_cell$orig.ident)
group_by_vars <- "orig.ident"  # change this variable as needed
T_cell <- RunHarmony(T_cell, reduction = "pca",
                     group.by.vars = group_by_vars,
                     reduction.save = "harmony",
                     dims.use = dims_use)
print("Harmony batch correction complete")


# Step 6: build the neighbor graph
T_cell <- FindNeighbors(T_cell,reduction = "harmony", dims = dims_use)
print("Neighbor graph construction complete")

# Step 7: run clustering at different resolutions
resolution_seq <- seq(0,0.8, 0.1)
for (res in resolution_seq) {
  T_cell <- FindClusters(T_cell,resolution = res)
  print(paste("Clustering at resolution", res, "completed"))
}

# Step 8: run UMAP for dimensionality reduction
T_cell <- RunUMAP(T_cell, reduction = "harmony", dims = dims_use, reduction.name = "umap")
print("UMAP dimensionality reduction complete")
DimPlot(T_cell)

Idents(T_cell) <- "RNA_snn_res.0.2"
T_cell$RNA_snn_res.0.3

DotPlot(T_cell,features = "CLEC10A")
DimPlot(T_cell,label = T)

FeaturePlot(T_cell,features = "CD8A")

table(T_cell$RNA_snn_res.0.7)
library(clustree)



FindClusterMarkersParallel(
  T_cell,
  output_prefix = "T_cells_",
  output_dir = "Findmarker",
  workers = 50,
  resolution_columns = paste0("RNA_snn_res.", seq(0.1, 0.8, by = 0.1))
)

metadata <- T_cell@meta.data
colnames(T_cell@meta.data)
saveRDS(T_cell, file = "T_cell.rds")

gen <- c("CD4","CD8A","FOXP3","CCR8","KLRK1","CD27","IKZF3")

DotPlot(T_cell,features = nive)
DotPlot(T_cell,features = "FCGR3A")
DotPlot(T_cell,features = "KLRC1")
DotPlot(T_cell,features = "STMN1")


Idents(T_cell)
table(T_cell$RNA_snn_res.0.2)
clustree(T_cell)
nive <- c("TCF7", "CD27", "CD28","IL7R")

## Subtype 0 CD8
## Subtype 1 Treg CD4
## Subtype 6 NK/T
## Subtype 2 Naive CD4
## Subtype 3 Naive CD4

table(T_cell$orig.ident)

T_subset <- subset(T_cell,subset = !orig.ident=="xumeijin")

DimPlot(T_subset,label = T)
DotPlot(T_subset,features = nive)

# > table(T_cell$orig.ident)
# 
# lichunsheng  linjiufeng    linzhili    xumeijin   yanchazhi     zhangyu 
# 1374         285          78        2280         133          82 
########### Remove lymph node metastases before T cell analysis 

table(T_subset$orig.ident)

# > table(T_subset$orig.ident)
# 
# lichunsheng  linjiufeng    linzhili    xumeijin   yanchazhi     zhangyu 
# 1374         285          78        2280         133          82 

T_subset <- subset(T_subset,subset = !orig.ident=="xumeijin")

unique(T_subset$orig.ident)

DimPlot(T_subset,label = T)

meta.data <- T_subset@meta.data

# Drop all columns starting with RNA_snn_res
meta.data <- meta.data[, !grepl("^RNA_snn_res", colnames(meta.data))]

T_subset@meta.data <- meta.data

meta.data <- T_subset@meta.data

DimPlot(T_subset)

VlnPlot(T_subset, features = c("nFeature_RNA", "nCount_RNA", "percent.mt","percent.HB"),pt.size = 0, ncol = 3)

# Step 1: data normalization
T_subset <- NormalizeData(T_subset, normalization.method = "LogNormalize", scale.factor = 10000)
print("Data normalization complete")

# Step 2: select highly variable features, excluding the specified genes
# First find all highly variable genes
T_subset <- FindVariableFeatures(T_subset, selection.method = "vst", nfeatures = 2000)
print("Initial highly variable gene selection complete")

# Get the current highly variable genes
var_genes <- VariableFeatures(T_subset)
print(paste("Number of initially selected highly variable genes:", length(var_genes)))
print(var_genes)
# Prepare the list of genes to remove
Gene_Delet <- unlist(Gene_Delet)
Gene_Delet <- Gene_Delet[!is.na(Gene_Delet)]
Gene_Delet <- unique(Gene_Delet)


IG_genes <- rownames(T_subset)[grepl("^IG[HLKMVJ]", rownames(T_subset), ignore.case = TRUE)]


# Match all TCR genes with a regex pattern

# Usage example
# Assume the gene names of your single-cell data are in the gene_names vector
gene_names <- rownames(T_subset@assays$RNA)

# Identify all TCR genes
Tcr_genes <- identify_tcr_genes(gene_names)


all_genes_to_remove <- c(IG_genes,Tcr_genes,Gene_Delet)

print(paste("Total number of genes to exclude from the highly variable genes:", length(all_genes_to_remove)))


# Remove unwanted genes from the highly variable genes
current_var_genes <- VariableFeatures(T_subset)
clean_var_genes <- setdiff(current_var_genes, all_genes_to_remove)
print(paste("Number of highly variable genes after removing blacklisted genes:", length(clean_var_genes)))

# Set the cleaned highly variable genes back in the Seurat object
VariableFeatures(T_subset) <- clean_var_genes
print(paste("Number of highly variable genes used:", length(VariableFeatures(T_subset))))

### Equivalent to T_subset@assays$RNA@var.features
top10 <- head(VariableFeatures(T_subset))
### Plot with VariableFeaturePlot
plot1 <- VariableFeaturePlot(T_subset)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot2
# Step 3: scale the data
# Also regress out counts, mitochondrial content and cell cycle
T_subset <- ScaleData(T_subset, vars.to.regress = c("S.Score", "G2M.Score", "percent.mt", "nCount_RNA"))

print("Data scaling complete")

# Step 4: run PCA
T_subset <- RunPCA(T_subset, features = VariableFeatures(object = T_subset))
print("PCA complete")
DimPlot(T_subset, reduction = "pca")
### Choose a suitable number of PCA dimensions
##Inspect genes across different dimensions
VizDimLoadings(object = T_subset)

## Method 1
ElbowPlot(T_subset)
## Method 2
# Load the required packages
library(findPC)

# Assume scRNA is your Seurat object

# Extract PCA standard deviations (stdev) in descending order
stdev_sorted <- sort(T_subset@reductions$pca@stdev, decreasing = TRUE)

# Inspect the standard deviations after sorting
print(stdev_sorted)

# Use findPC to determine the optimal number of PCs
# Note: number should be a range or a vector of values, not a single value
# Below we inspect the first 50 PCs

result <- findPC(
  sdev = stdev_sorted, # standard deviations already sorted in descending order
  number = 50,       # examine the first 1 to 50 PCs
  method = "all",      # evaluate all available methods; default is "perpendicular line"
  figure = TRUE        # draw the result figure
)

# Print the findPC results
print(result)

## Method 3

library(PCAtools)
elbow <- findElbowPoint(stdev_sorted)

## Method 4
DimHeatmap(T_subset, dims = 1:12, cells = 500, balanced = TRUE)

unique(meta.data$orig.ident)
# Step 5: run Harmony for batch correction
dims_use <- 1:8
unique(T_subset$orig.ident)
group_by_vars <- "orig.ident"  # change this variable as needed
T_subset <- RunHarmony(T_subset, reduction = "pca",
                       group.by.vars = group_by_vars,
                       reduction.save = "harmony",
                       dims.use = dims_use)
print("Harmony batch correction complete")


# Step 6: build the neighbor graph
T_subset <- FindNeighbors(T_subset,reduction = "harmony", dims = dims_use)
print("Neighbor graph construction complete")

# Step 7: run clustering at different resolutions
resolution_seq <- seq(0,0.8, 0.1)
for (res in resolution_seq) {
  T_subset <- FindClusters(T_subset,resolution = res)
  print(paste("Clustering at resolution", res, "completed"))
}

# Step 8: run UMAP for dimensionality reduction
T_subset <- RunUMAP(T_subset, reduction = "harmony", dims = dims_use, reduction.name = "umap")
print("UMAP dimensionality reduction complete")
DimPlot(T_subset)

Idents(T_subset) <- "RNA_snn_res.0.2"
T_subset$RNA_snn_res.0.3

DotPlot(T_subset,features = "CLEC10A")
DimPlot(T_subset,label = T)

FeaturePlot(T_subset,features = "CD8A")

table(T_subset$RNA_snn_res.0.7)
library(clustree)



FindClusterMarkersParallel(
  T_subset,
  output_prefix = "T_subsets_",
  output_dir = "Findmarker",
  workers = 50,
  resolution_columns = paste0("RNA_snn_res.", seq(0.1, 0.8, by = 0.1))
)

metadata <- T_subset@meta.data
colnames(T_subset@meta.data)
saveRDS(T_subset, file = "T_subset.rds")

gen <- c("CD4","CD8A","FOXP3","CCR7","KLRK1","CD28","LEF1","IL7R","SELL","TCF7")
clustree(T_subset)
DotPlot(T_subset,features = efft)
DotPlot(T_subset,features = "GZMB")
DotPlot(T_subset,features = "")
DotPlot(T_subset,features = "LAIR2")
degs <- FindAllMarkers(T_subset, logfc.threshold = 0.15,
                       test.use = "roc", 
                       return.thresh = 0.25, 
                       min.pct = 0.1, only.pos = T) 
write.csv(degs,file = "T_subset.csv")
Idents(T_subset)
table(T_subset$RNA_snn_res.0.2)
clustree(T_subset)
nive <- c("TCF7", "CD27", "CD28","IL7R","CCR7","SELL")
efft <- c("GZMB",'NKG7',"GZMK")
# Subtype 0 IL7R naive T
# Subtype 1 GNLY cytotoxic T 
# Subtype 2 IFNG cytotoxic T 
# Subtype 3 CX3CR1 cytotoxic T 
# Subtype 4 THEMIS Tm
# Subtype 5 FOXP3 Treg
Idents(T_subset) <- "RNA_snn_res.0.2"
DimPlot(T_subset,label = T)
T_subset$RNA_snn_res.0.1

T_subset <- RenameIdents(T_subset,
                         "0"="IL7R Naive T",
                         "1"="GNLY Cytotoxic T",
                         "2"="IFNG Cytotoxic T",
                         "3"="CX3CR1 Cytotoxic T",
                         "4"="THEMIS Tm",
                         "5"="FOXP3 Treg")

DimPlot(T_subset)
T_subset$subtype <- Idents(T_subset)
saveRDS(T_subset,file = "T_subset_new.rds")

## Figure4A_Umap_T Cell#######

# Extract UMAP coordinates and merge in cluster information
df1 <- T_subset_new@reductions$umap@cell.embeddings %>%
  as.data.frame() %>%
  cbind(cluster = T_subset_new@meta.data$subtype)

unique(T_subset_new$subtype)

colnames(df1) <- c("UMAP_1","UMAP_2","cluster")

colnames(df1) 

# Define colors (assuming you have a color vector)
colors2 = c(
  "#223D6C",  # deep navy blue
  "#B53E2B",  # brick red
  "#E7BA52",  # muted gold
  "#408444",  # forest green
  "#431A3D",  # dark purple
  "#7A142C"  # burgundy
)


library(cowplot)
library(grid)

plot_umap <- ggplot(df1, 
                    aes(x = UMAP_1, 
                        y = UMAP_2, 
                        color = factor(T_subset_new@meta.data$subtype))) +
  geom_point(size = 1, alpha = 1) +
  theme_classic() +
  scale_color_manual(values = colors2) +
  guides(
    color = "none",
    x = ggh4x::guide_axis_truncated(
      trunc_lower = unit(0, "npc"),
      trunc_upper = unit(3, "cm")
    ),
    y = ggh4x::guide_axis_truncated(
      trunc_lower = unit(0, "npc"),
      trunc_upper = unit(3, "cm")
    )
  ) +
  theme(
    axis.line = element_line(
      arrow = arrow(type = "closed", length = unit(0.2, "cm"))
    ),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.title.x = element_text(hjust = 0, vjust = -0.5),
    axis.title.y = element_text(hjust = 0, vjust = 1.5),
    axis.title = element_text(size = 14)
  )



# Generate the legend separately
plot_legend <- ggplot(df1, 
                      aes(x = UMAP_1, 
                          y = UMAP_2, 
                          color = factor(T_subset_new@meta.data$subtype))) +
  geom_point(size = 0.5, alpha = 0.5) +
  scale_color_manual(values = colors2) +
  theme_classic() +
  guides(
    color = guide_legend(
      title = NULL,
      override.aes = list(
        size = 5,
        alpha = 1,
        shape = 16
      )
    )
  ) +
  theme(
    legend.key.size = unit(1, "cm"),
    legend.text = element_text(size = 10),
    legend.position = "right"
  )


# Extract legend
legend <- cowplot::get_legend(plot_legend)


# Save UMAP
ggsave(
  filename = "Figure4A_Umap_NECC_Tcell.tiff",
  plot = plot_umap,
  width = 6,
  height = 5,
  dpi = 500
)


# Save the legend
ggsave(
  filename = "Figure4A_Umap_NECC_Tcell_legend.pdf",
  plot = cowplot::ggdraw(legend),
  width = 2,
  height = 5,
  dpi = 500
)
##Figure4-CD8 T cell subtype analysis merged with SCC ######
CD8_NECC <- subset(
  T_subset_new,
  subset = RNA_snn_res.0.2 != 5
)

DimPlot(CD8_NECC)

CD8_NECC$subtype <- "NECC"

unique(CD8_NECC$sampleid)

metadata <- CD8_37985817@meta.data

table(CD8_37985817$subtype)

# Add a subtype column to the CD8_NECC data frame
# Assume sampleid already exists in CD8_NECC
# If CD8_NECC is a Seurat object, try this approach
# Extract metadata from the Seurat object
metadata <- CD8_NECC@meta.data

# Check the sampleid column
head(metadata$sampleid)
unique(metadata$sampleid)

# Create a new subtype column
metadata$subtype <- metadata$sampleid

# Add the updated metadata back to the Seurat object
CD8_NECC@meta.data <- metadata

# Verify
table(CD8_NECC$subtype, useNA = "always")

unique(CD8_37985817$subtype)

CD8_CC <- subset(
  CD8_37985817,
  subset = subtype %in% c(
    "CC01","CC02","CC03","CC04","CC05","CC06","CC07",
    "CC08","CC09","CC10","CC11","CC12","CC13","CC14"
  )
)
unique(CD8_CC$subtype)



CD8_combined <- merge(CD8_NECC, y = CD8_CC, 
                      add.cell.ids = c("NECC", "NG"), 
                      project = "CD8_Combined")

table(CD8_combined$subtype)

# Extract metadata
meta <- CD8_combined@meta.data

# Create a new group column based on subtype
meta$group <- ifelse(grepl("^CC", meta$subtype), "CSCC","NECC")

unique(meta$group)

# Write back to the Seurat object
CD8_combined@meta.data <- meta

# Check the results
table(CD8_combined$group)


CD8_combined <- JoinLayers(CD8_combined)


meta.data <- CD8_combined@meta.data

colnames(CD8_combined@meta.data)

# Drop all columns starting with RNA_snn_res
meta.data <- meta.data[, !grepl("^RNA_snn_res", colnames(meta.data))]

CD8_combined@meta.data <- meta.data

meta.data <- CD8_combined@meta.data

colnames(meta.data)

meta.data <- meta.data[, c(
  "orig.ident",
  "nCount_RNA",
  "nFeature_RNA",
  "group",
  "subtype"
)]

CD8_combined@meta.data <- meta.data


CD8_combined[["percent.mt"]] <- PercentageFeatureSet(CD8_combined, pattern = "^MT-")

colnames(CD8_combined@meta.data)

cc.genes
CaseMatch(c(cc.genes$s.genes,cc.genes$g2m.genes),VariableFeatures(CD8_combined))
### Cell cycle scoring
g2m_genes = cc.genes$g2m.genes
g2m_genes = CaseMatch(search = g2m_genes, match = rownames(CD8_combined))
s_genes = cc.genes$s.genes
s_genes = CaseMatch(search = s_genes, match = rownames(CD8_combined))

CD8_combined <- CellCycleScoring(object=CD8_combined,  g2m.features=g2m_genes,  s.features=s_genes)

VlnPlot(CD8_combined, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),pt.size = 0, ncol = 3)

naive <- c("TCF7", "CD27", "CD28","CCR7", "SELL", "IL7R")

exced <- c("ITGAE", "LAG3","PDCD1")

FeaturePlot(CD8_combined,features = naive)

DimPlot(CD8_combined)

# Check the results
table(CD8_combined$group)

DimPlot(CD8_combined,split.by = "group")

saveRDS(CD8_combined,file = "CD8_combined.rds")


unique(CD8_combined$subtype)


# Step 1: data normalization
CD8_combined <- NormalizeData(CD8_combined, normalization.method = "LogNormalize", scale.factor = 10000)
print("Data normalization complete")

# Step 2: select highly variable features, excluding the specified genes
# First find all highly variable genes
CD8_combined <- FindVariableFeatures(CD8_combined, selection.method = "vst", nfeatures = 2000)
print("Initial highly variable gene selection complete")

# Get the current highly variable genes
var_genes <- VariableFeatures(CD8_combined)
print(paste("Number of initially selected highly variable genes:", length(var_genes)))
print(var_genes)
# Prepare the list of genes to remove
Gene_Delet <- unlist(Gene_Delet)
Gene_Delet <- Gene_Delet[!is.na(Gene_Delet)]
Gene_Delet <- unique(Gene_Delet)


IG_genes <- rownames(CD8_combined)[grepl("^IG[HLKMVJ]", rownames(CD8_combined), ignore.case = TRUE)]


# Usage example
# Assume the gene names of your single-cell data are in the gene_names vector
gene_names <- rownames(CD8_combined@assays$RNA)

all_genes_to_remove <- c(IG_genes,Gene_Delet)

print(paste("Total number of genes to exclude from the highly variable genes:", length(all_genes_to_remove)))


# Remove unwanted genes from the highly variable genes
current_var_genes <- VariableFeatures(CD8_combined)
clean_var_genes <- setdiff(current_var_genes, all_genes_to_remove)
print(paste("Number of highly variable genes after removing blacklisted genes:", length(clean_var_genes)))

# Set the cleaned highly variable genes back in the Seurat object
VariableFeatures(CD8_combined) <- clean_var_genes
print(paste("Number of highly variable genes used:", length(VariableFeatures(CD8_combined))))

### Equivalent to CD8_combined@assays$RNA@var.features
top10 <- head(VariableFeatures(CD8_combined))
### Plot with VariableFeaturePlot
plot1 <- VariableFeaturePlot(CD8_combined)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot2
# Step 3: scale the data
# Also regress out counts, mitochondrial content and cell cycle

CD8_combined <- ScaleData(CD8_combined, 
                          vars.to.regress = c("S.Score", "G2M.Score", "percent.mt", "nCount_RNA"))

print("Data scaling complete")


# Step 4: run PCA
CD8_combined <- RunPCA(CD8_combined, features = VariableFeatures(object = CD8_combined))
print("PCA complete")
DimPlot(CD8_combined, reduction = "pca",split.by = "group")
### Choose a suitable number of PCA dimensions
##Inspect genes across different dimensions
VizDimLoadings(object = CD8_combined)

## Method 1
ElbowPlot(CD8_combined)
## Method 2
# Load the required packages
library(findPC)

# Assume scRNA is your Seurat object

# Extract PCA standard deviations (stdev) in descending order
stdev_sorted <- sort(CD8_combined@reductions$pca@stdev, decreasing = TRUE)

# Inspect the standard deviations after sorting
print(stdev_sorted)

# Use findPC to determine the optimal number of PCs
# Note: number should be a range or a vector of values, not a single value
# Below we inspect the first 50 PCs

result <- findPC(
  sdev = stdev_sorted, # standard deviations already sorted in descending order
  number = 50,       # examine the first 1 to 50 PCs
  method = "all",      # evaluate all available methods; default is "perpendicular line"
  figure = TRUE        # draw the result figure
)

# Print the findPC results
print(result)

## Method 3

library(PCAtools)
elbow <- findElbowPoint(stdev_sorted)

## Method 4
DimHeatmap(CD8_combined, dims = 1:15, cells = 500, balanced = TRUE)

unique(meta.data$orig.ident)
# Step 5: run Harmony for batch correction
dims_use <- 1:10
unique(CD8_combined$orig.ident)
CD8_combined$"orig.ident"
group_by_vars <- "orig.ident"  # change this variable as needed
CD8_combined <- RunHarmony(CD8_combined, reduction = "pca",
                           group.by.vars = group_by_vars,
                           reduction.save = "harmony",
                           dims.use = dims_use)

print("Harmony batch correction complete")


# Step 6: build the neighbor graph
CD8_combined <- FindNeighbors(CD8_combined,reduction = "harmony", dims = dims_use)
print("Neighbor graph construction complete")

# Step 7: run clustering at different resolutions
resolution_seq <- seq(0,0.8, 0.1)
for (res in resolution_seq) {
  CD8_combined <- FindClusters(CD8_combined,resolution = res)
  print(paste("Clustering at resolution", res, "completed"))
}

# Step 8: run UMAP for dimensionality reduction
CD8_combined <- RunUMAP(CD8_combined, reduction = "harmony", dims = dims_use, reduction.name = "umap")
print("UMAP dimensionality reduction complete")
DimPlot(CD8_combined,label = T,split.by = "group")

Idents(CD8_combined) <- "RNA_snn_res.0.2"

table(CD8_combined$RNA_snn_res.0.2)
CD8_combined$Naïve

FeaturePlot(CD8_combined,features = "Naive")
FeaturePlot(CD8_combined,features = "PDCD1")


Idents(CD8_combined) <- "RNA_snn_res.0.2"


DotPlot(CD8_combined,features = "CLEC10A")
DimPlot(CD8_combined,label = T)

FeaturePlot(CD8_combined,features = "CD8A")

table(CD8_combined$RNA_snn_res.0.7)
library(clustree)

degs <- FindAllMarkers(CD8_combined, logfc.threshold = 0.25,
                       test.use = "roc", 
                       return.thresh = 0.25, 
                       min.pct = 0.2, only.pos = T) 


CD8_combined <- JoinLayers(CD8_combined)

saveRDS(CD8_combined,file = "CD8_combined.rds")

FindClusterMarkersParallel(
  CD8_combined,
  output_prefix = "CD8_combined_",
  output_dir = "Findmarker",
  workers = 50,
  resolution_columns = paste0("RNA_snn_res.", seq(0.1, 0.8, by = 0.1)),logfc_threshold = 0.01
)

unique(CD8_combined$group)

DimPlot(CD8_combined,label = T)
clustree(CD8_combined)

CD8 <- c("CCR7", "SELL", "IL7R",#CD8_CM
         "GZMK", "CXCR4", "CXCR3",#CD8_EM
         "CD6", "XCL1", "XCL2",#CD8_RM
         "ITGAE", "LAG3","PDCD1",#CD8_EX
         "SLC4A10", "KLRB1", "CD161",#CD8_MAIT
         "GZMH","FCGR3A",
         "TCF7", "CD27", "CD28")#Naive

## Figure4_T Umap_Combined#############
color <- c( "#6E568C", "#5D90BA")

p2 <- DimPlot(CD8_combined_clean,split.by = "group",cols = color)

ggsave(
  filename = "Figure4B_Umap_merge_Tcell.tiff",
  plot = p2,
  width = 8,
  height = 5,
  dpi = 500
)

## Figure4_T cell subtype scoring_pseudotime ##################
# Assume your tibble is named T_score
# Convert all columns to a list
signature_list <- as.list(T_score)

# Ensure each element is a plain vector (remove NULL/NA)
signature_list <- lapply(signature_list, function(x) x[!is.na(x) & x != ""])

signature_list <- T_score

colnames(CD8_combined_clean@meta.data)
VlnPlot(CD8_combined_clean,features = "Exhaustion",pt.size = 0)

CD8_combined_clean <- AddModuleScore(
  CD8_combined_clean,
  features = signature_list,
  name = names(signature_list)
)

names(CD8_combined_clean@meta.data)[20:38] <- names(signature_list)

VlnPlot(CD8_combined_clean,features = "Exhaustion",pt.size = 0)

# 1️⃣ Extract the module score column names
score_cols <- names(CD8_combined_clean@meta.data)[20:38]
# Or use a safer approach: select by the name prefix of AddModuleScore
# For example:
# score_cols <- grep("^Naive|Activation|Exhaustion|TCR|Cytotoxicity|Cytokine", names(CD8_combined@meta.data), value = TRUE)

# 2️⃣ Extract the meta data
meta <- CD8_combined_clean@meta.data %>%
  select(all_of(c("RNA_snn_res.0.6", "group", score_cols))) %>%
  mutate(cluster = as.factor(RNA_snn_res.0.6))

# Compute the mean module score per cluster
avg_by_cluster <- meta %>%
  group_by(cluster) %>%
  summarise(across(all_of(score_cols), mean, na.rm = TRUE)) %>%
  column_to_rownames("cluster") %>%
  as.matrix()

library(pheatmap)
# Plot the heatmap
pheatmap(
  avg_by_cluster,
  scale = "row",   # row scaling makes comparison easier
  color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  main = "Average Module Scores by CD8 Cluster",
  border_color = NA
)

# Compute the mean module score per group
avg_by_group <- meta %>%
  group_by(group) %>%
  summarise(across(all_of(score_cols), mean, na.rm = TRUE)) %>%
  column_to_rownames("group") %>%
  as.matrix()

# Plot the heatmap
pheatmap(
  avg_by_group,
  scale = "row",
  color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  main = "Average Module Scores by Group",
  border_color = NA
)

library(ggpubr)
CD8_combined_clean$Naïve
VlnPlot(CD8_combined_clean,features = "Naïve",group.by = "group",pt.size = 0)+ 
  theme_bw()+stat_compare_means(method = 't.test')


DimPlot(CD8_combined_clean,split.by = 'group')
CD8_combined_clean$Naïve


saveRDS(CD8_combined_clean,file = "CD8_combined_clean.rds")



######### Pseudotime analysis
library(dplyr)
library(Seurat)
library(tidyverse)
library(patchwork)
library(SingleR)
library(CellChat)
library(monocle)
CD8_combined_clean
data <- as(as.matrix(CD8_combined_clean[["RNA"]]$counts), 'sparseMatrix')


pd <- new('AnnotatedDataFrame', data = CD8_combined_clean@meta.data)
fData <- data.frame(gene_short_name = row.names(data), row.names = row.names(data))
fd <- new('AnnotatedDataFrame', data = fData)

#Run integration using the constructed object
monocle_HSMM <- newCellDataSet(data,
                               phenoData = pd,
                               featureData = fd,
                               lowerDetectionLimit = 0.5,
                               expressionFamily = negbinomial.size())

# 5. Estimate size factors and dispersion
# size facotr helps normalize mRNA differences between cells.
# The dispersion values help with downstream differential analysis.

monocle_HSMM <- estimateSizeFactors(monocle_HSMM)
monocle_HSMM <- estimateDispersions(monocle_HSMM)



# 6. Filter low-quality cells
monocle_HSMM <- detectGenes(monocle_HSMM, min_expr = 0.1)
# 2. Define the core T cell gene set
tcell_ordering_genes <- c(
  "TCF7", "LEF1", "SELL", "CCR7", "IL7R", "CD27", "CD28", "S1PR1", "KLF2",
  "CD69", "IL2RA", "ICOS", "TNFRSF9", "TNFRSF4", "TNFRSF18", "CD38", "HLA-DRA",
  "GZMA", "GZMB", "GZMK", "GZMH", "PRF1", "IFNG", "NKG7", "GNLY", "CX3CR1", "KLRG1", "FGFBP2",
  "PDCD1", "CTLA4", "HAVCR2", "LAG3", "TIGIT", "ENTPD1", "LAYN", "CXCL13", "VSIR",
  "TBX21", "EOMES", "PRDM1", "IRF4", "BATF", "TOX", "RUNX3", "ID2", "ID3",
  "ITGAE", "CXCR6", "ZNF683", "HOBIT",
  "FOXP3", "IKZF2", "RTKN2", "IL2RB"
)

# 3. Make sure the genes exist in your dataset and are expressed in at least 10 cells (filter out very lowly expressed genes)
expressed_genes <- row.names(subset(fData(HSMM), num_cells_expressed >= 10))
valid_ordering_genes <- intersect(tcell_ordering_genes, expressed_genes)

# 4. Set ordering_genes directly (replaces the original disp.genes)
HSMM <- setOrderingFilter(HSMM, ordering_genes = valid_ordering_genes)

# 5. Continue with the dimensionality reduction and ordering
HSMM <- reduceDimension(HSMM, max_components = 2, method = 'DDRTree')
HSMM <- orderCells(HSMM)

saveRDS(HSMM,file = "HSMM.rds")

# Redefine the choice of developmental start point
HSMM <- orderCells(HSMM,root_state = 5)

saveRDS(HSMM,file = "HSMM.rds")

saveRDS(CD8_combined_clean,file = "CD8_combined_clean.rds")

plot_cell_trajectory(HSMM, color_by = "Senescence")

HSMM$Senescence


P1 <- plot_cell_trajectory(HSMM, color_by = "Pseudotime")+ scale_color_npg()


library(monocle)
library(ggplot2)



P1 <- plot_cell_trajectory(HSMM, color_by = "Pseudotime") +
  scale_color_gradientn(
    colors = c(
      "#223D6C",
      "#E7BA52",
      "#7A142C"
    )
  ) +
  theme_classic(base_size = 18) +
  theme(
    # remove the axes
    axis.line = element_blank(),
    axis.text = element_blank(),
    axis.title = element_blank(),
    axis.ticks = element_blank(),
    
    # add an outer border
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.8
    ),
    
    # legend
    legend.title = element_blank(),
    legend.text = element_text(size = 15)
  )


ggsave(
  filename = "Figure4C_trajectory_Tcell.tiff",
  plot = P1,
  width = 8,
  height = 5,
  dpi = 600
)



out_dir <- "trajectory_plots"
dir.create(out_dir, showWarnings = FALSE)

score_names <- c(
  "Naïve", "Activation:Effector function",
  "Exhaustion", "TCR Signaling",
  "Cytotoxicity", "Cytokine/Cytokine receptor",
  "Chemokine/Chemokine receptor", "Senescence",
  "Anergy", "NFKB Signaling",
  "Stress response", "MAPK Signaling",
  "Adhesion", "IFN Response",
  "Oxidative phosphorylation", "Glycolysis",
  "Fatty acid metabolism", "Pro-apoptosis",
  "Anti-apoptosis"
)
Naive

for (score in score_names) {
  
  if (!score %in% colnames(pData(HSMM))) {
    message("Skipping (column not found): ", score)
    next
  }
  
  safe_colname <- "tmp_score_col"
  pData(HSMM)[[safe_colname]] <- pData(HSMM)[[score]]
  
  p <- plot_cell_trajectory(
    HSMM,
    color_by = safe_colname
  ) +
    scale_color_gradientn(
      colors = c(
        "#223D6C",
        "#E7BA52",
        "#7A142C"
      ),
      name = NULL
    ) +
    theme_classic(base_size = 18) +
    theme(
      # remove the axes
      axis.line = element_blank(),
      axis.text = element_blank(),
      axis.title = element_blank(),
      axis.ticks = element_blank(),
      
      # add an outer border
      panel.border = element_rect(
        colour = "black",
        fill = NA,
        linewidth = 0.8
      ),
      # legend
      legend.title = element_text(
        size = 18,
        face = "bold"
      )
    )
  
  # remove temporary columns to avoid interfering with the next iteration
  pData(HSMM)[[safe_colname]] <- NULL
  
  # File name handling
  safe_name <- gsub("[:/\\s]+", "_", score)
  safe_name <- gsub(
    "[^A-Za-z0-9_\\-]",
    "",
    safe_name
  )
  
  file_path <- file.path(
    out_dir,
    paste0(safe_name, ".tiff")
  )
  
  ggsave(
    file_path,
    plot = p,
    width = 8,
    height = 5
  )
  
  message("Saved: ", file_path)
}
message("All done → folder: ", out_dir)


library(ggpubr)
df <- pData(HSMM) 
## pData(HSMM) returns the HSMM@phenoData@data content of the HSMM object
View(df)
ggplot(df, aes(Pseudotime, colour = group, fill=group)) +
  geom_density(bw=0.5,size=1,alpha = 0.5)+theme_classic2()

df$group
library(ggplot2)
library(ggpubr)  # theme_classic2()

color <- c( "#6E568C", "#5D90BA")


p2 <- ggplot(df, aes(Pseudotime, colour = group, fill = group)) +
  geom_density(bw = 0.5, size = 1, alpha = 0.5) +
  scale_color_manual(values = c("NECC" ="#6E568C", "CSCC" ="#5D90BA")) +
  scale_fill_manual(values = c("NECC" ="#6E568C", "CSCC" ="#5D90BA")) +
  theme_classic2()

pdf("Figure4_differentiation_group_curves.pdf", width = 7, height =4)
print(p2)
dev.off()

## Figure4- NSH subtype MHC scoring ##########
DimPlot(NSH_NMF)

DotPlot(NSH_NMF,features = "HLA-B")

NSH_NMF$new_celltype

library(Seurat)
library(clusterProfiler)
library(ggplot2)

# 1. Read the gene set
hallmarks <- read.gmt("BIOCARTA_MHC_PATHWAY.v2026.1.Hs.gmt")
hallmarks <- split(hallmarks$gene, hallmarks$term)
pathway_name <- "Antigen Processing and Presentation"  # only one pathway

# 2. Add module scores
score_prefix <- "MHC_Score_"
NSH_NMF <- AddModuleScore(NSH_NMF,
                          features = hallmarks,
                          name     = score_prefix)


# 3. Rename the score columns precisely
auto_col <- paste0(score_prefix, "1")
NSH_NMF@meta.data[[pathway_name]] <- NSH_NMF@meta.data[[auto_col]]
NSH_NMF@meta.data[[auto_col]]     <- NULL   # drop the auto-generated column to keep meta.data tidy
NSH_NMF$Antigen_Processing_and_Presentation <- 
  NSH_NMF$`Antigen Processing and Presentation`

colnames(NSH_NMF@meta.data)


pathway_name <- "Antigen_Processing_and_Presentation"


# Define colors (assuming you have a color vector)
colors2 <- c(  "#91612D",
               "#6E568C",
               "#5D90BA",
               "#355070",
               "#588157")  # define your own color here

library(ggplot2)

plot_data <- FetchData(
  NSH_NMF,
  vars = c(
    "Antigen Processing and Presentation",
    "subtype_name"
  )
)

p3 <- ggplot(
  plot_data,
  aes(
    x = subtype_name,
    y = `Antigen Processing and Presentation`,
    fill = subtype_name
  )
) +
  geom_violin(
    width = 0.9,
    alpha = 0.9,
    color = "black",
    linewidth = 0.3
  ) +
  geom_boxplot(
    width = 0.15,
    fill = "white",
    outlier.shape = NA,
    linewidth = 0.5
  ) +
  scale_fill_manual(
    values = colors2
  ) +
  theme_classic(base_size = 18) +
  theme(
    axis.text.x = element_text(
      size = 14,
      angle = 45,
      hjust = 1
    ),
    axis.text.y = element_text(
      size = 14
    ),
    axis.title.x = element_blank(),
    axis.title.y = element_text(
      size = 16,
      face = "bold"
    ),
    legend.position = "none"
  ) +
  labs(
    y = "Module Score"
  )

ggsave(p3,filename = "Figure4_T_MHC_Score_subset.pdf", width = 6, height = 4)




# Compare only against the first group (e.g. NSH_1 as reference)
p1 <- ggplot(plot_df, aes(x = celltype, y = score, fill = celltype)) +
  geom_violin(trim = TRUE, alpha = 0.7) +
  geom_boxplot(width = 0.15, fill = "white",
               outlier.shape = NA, linewidth = 0.5) +
  stat_compare_means(
    ref.group = group_levels[2],   # use the first group as reference
    method    = "wilcox.test",
    label     = "p.signif"
  ) +
  scale_fill_manual(
    values = c(
      "NSH_1" = "#4575B4",
      "NSH_2" = "#91BFDB",
      "NSH_3" = "#FC8D59",
      "NSH_4" = "#D73027",
      "NSH_5"="#8D75AF"
    )
  ) +
  theme_classic() +
  theme(
    axis.text.x     = element_text(angle = 45, hjust = 1, size = 11),
    legend.position = "none",
    plot.title      = element_text(hjust = 0.5, face = "bold")
  ) +
  labs(title = pathway_name, x = NULL, y = "Module Score")


ggsave(p1,filename = "Figure4_T_MHC.pdf", width = 8, height = 5)


subtype_pal <- c(
  "MC1" = "#B53E2B",  # brick red
  "MC2" = "#355070",  # slate blue
  "MC3" = "#408444",  # forest green
  "MC4" = "#6E568C",   # muted violet
  
)



mhc1_presentation_genes <- c(
  # 1. MHC-I structural molecules (final presenters)
  "HLA-A", "HLA-B", "HLA-C", "B2M","HLA-DRA","HLA-DRB1",
  
  "HLA-DRB3","HLA-DRB4","HLA-DRB5",
  # 2. Antigen peptide transport and assembly complex (PLC, imports peptides into the ER and loads them)
  "TAP1", "TAP2", "TAPBP", "CALR", "CANX", "PDIA3",
  
  # 3. Immunoproteasome (cleaves intracellular proteins into short peptides suitable for presentation)
  "PSMB5", "PSMB9", "PSMB10","PSMB6","PSMB8",
  
  # 4. Core transcriptional regulators ("master switch" controlling expression of all the genes above)
  "NLRC5", "IRF1", "STAT1"
)

subtype_map <- c(
  "NSH_1" = "SMAD9 subtype",
  "NSH_2" = "NEUROD1 subtype",
  "NSH_3" = "HOXC10 subtype",
  "NSH_4" = "ASCL2 subtype",
  "NSH_5" = "Squamous cell"
)

unique(NSH_NMF$new_celltype)
subtype_map <- c(
  "NSH_1" = "NECC-S",
  "NSH_2" = "NECC-N",
  "NSH_3" = "NECC-H",
  "NSH_4" = "NECC-A",
  "NSH_5" = "CSCC"
)

NSH_NMF@meta.data$subtype_name <- subtype_map[
  as.character(NSH_NMF@meta.data$new_celltype)
]

unique(NSH_NMF$subtype_name)

library(Seurat)
library(ggplot2)

# Drop genes with no expression in your dataset (to avoid errors)
valid_genes <- mhc1_presentation_genes[mhc1_presentation_genes %in% rownames(NSH_NMF)]

p2 <- DotPlot(NSH_NMF, features = valid_genes, group.by = "subtype_name") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_color_gradientn(colors = c(
    "#223D6C",
    "#E7BA52",
    "#7A142C"
  )) +
  labs(title = "Antigen Presentation Machinery")

ggsave(p2,filename = "Figure4_T_MHC_feature.pdf", width = 8, height = 5)

## Figure4- Comparison of NSH CSCC and CD8 communication signals#################
library(CellChat)
library(tidyverse)
library(ggalluvial)
library(Seurat)
library(data.table)
library(ggsci)
unique(T_subset_new$sampleid_xj)

NSHT <- merge(NSH_NMF, y = T_subset_new, 
                      add.cell.ids = c("NSH", "T cell"), 
                      project = "Merge")

unique(NSHT$new_celltype)
unique(NSHT$subtype)
table(NSHT$subtype)
table(NSHT$new_celltype)

NSHT$new_celltype_refined <- as.character(NSHT$new_celltype)

idx <- NSHT$new_celltype == "T_cell"

NSHT$new_celltype_refined[idx] <- as.character(
  NSHT$subtype[idx]
)

NSHT$new_celltype_refined <- factor(
  NSHT$new_celltype_refined
)

unique(NSHT$new_celltype_refined)

saveRDS(NSHT,file = "NSHT.rds")

## Extract the expression matrix and cell classification info
data.input <- GetAssayData(NSHT, assay = "RNA", slot = "data")
identity <- subset(NSHT@meta.data, select = "new_celltype_refined")

## group.by determines the interacting groups
cellchat <- createCellChat(object = data.input, meta = identity,  group.by = "new_celltype_refined")

cellchat@meta$cluster <- as.character(cellchat@meta$new_celltype_refined)

cellchat <- setIdent(cellchat, ident.use='cluster')

CellChatDB <- CellChatDB.human

showDatabaseCategory(CellChatDB)

## In CellChat we can also select specific aspects to describe cell-cell interactions,
## This can be seen as characterizing cell-cell interactions from a specific aspect, far more refined than using one large ligand library.
## Check the selectable aspects
unique(CellChatDB$interaction$annotation)
## use Secreted Signaling for cell-cell communication analysis; choose as you go, or do all three
CellChatDB.use <- subsetDB(CellChatDB)
cellchat@DB <- CellChatDB # set the used database in the object

# Subset the signalling gene expression data to save computation
cellchat <- subsetData(cellchat)

# Identify overexpressed genes
cellchat <- identifyOverExpressedGenes(cellchat)

# Identify ligand-receptor pairs
cellchat <- identifyOverExpressedInteractions(cellchat)

# Project ligands and receptors onto the PPI network
cellchat <- projectData(cellchat, PPI.human)
# Infer the cell-cell communication network from communication probabilities
cellchat <- computeCommunProb(cellchat, raw.use = FALSE)

# If a cell group has only a few cells, filter out its cell-cell communication
cellchat <- filterCommunication(cellchat, min.cells = 3)

# subsetCommunication gives easy access to the inferred cell-cell communication of interest.

# Returns a data frame with all inferred ligand/receptor-level cell-cell communication. Set slot.name = "netP" to access signaling pathway-level inferred communication
df.net <- subsetCommunication(cellchat)

levels(cellchat@idents) 

df.net <- subsetCommunication(cellchat, sources.use = c(1,2), targets.use = c(4,5)) 
df.net <- subsetCommunication(cellchat, signaling = c("WNT", "TGFb"))

# Infer cell-cell communication at the signalling pathway level
cellchat <- computeCommunProbPathway(cellchat)
# Aggregate communication probabilities to compute the aggregated cell-cell communication network.
cellchat <- aggregateNet(cellchat)

df.net <- subsetCommunication(cellchat)

write.csv(df.net,file = "cellchat_NSH_T.csv")

df.net <- subsetCommunication(cellchat)

saveRDS(cellchat,file = "cellchat_NSHT.rds")

netVisual_heatmap(cellchat_NSHT, signaling = "MHC-I", color.heatmap = "Reds")

cellchat_NSHT <- netAnalysis_computeCentrality(cellchat_NSHT, slot.name = "netP")
## 2. Heatmap  use a heatmap to visualize the computed centrality scores, making it easy to identify the dominant signaling role of each cell group.
netAnalysis_signalingRole_network(cellchat_NSHT, signaling = "MHC-I", width = 8, height = 2.5, font.size = 10)
netAnalysis_signalingRole_heatmap(cellchat_NSHT, signaling = "MHC-I",pattern = "outgoing")

P2 <- netVisual_bubble(
  cellchat_NSHT, 
  sources.use = c(6:10), 
  targets.use = c(1:5,11), 
  signaling = "MHC-I",
  remove.isolate = FALSE
) +
  scale_color_gradientn(
    colors =     c("#223D6C",
                   "#E7BA52",
                   "#7A142C")
  ) +
  theme(
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 10),
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 10)
  )


pdf("Figure4_cellchart_heatmap.pdf", width = 8, height =5)
print(P2)
dev.off()
## Figure4-T cell functional states##################
library(RColorBrewer)
library(viridis)
# Tissue-resident core gene set
trm_sig <- c(
  "ITGAE",   # CD103, core residency marker
  "CXCR6",   # tissue localization
  "CD69",    # early activation and residency
  "ZNF683",  # Hobit, key transcription factor driving residency
  "PRDM1",   # Blimp-1
  "RGS1",    # modulates chemokine receptor signaling, prevents cells from leaving the tissue
  "DUSP6",
  "CRTAM"
)

CD8_combined_clean <- AddModuleScore(
  object = CD8_combined_clean,
  features = list(Trm = trm_sig),
  name = "Trm_Score")


colnames(CD8_combined_clean@meta.data)[39] <- "Trm Score"

# Example Nature-style colours
nature_colors <- c("#1f77b4",  "#d62728")  # blue, orange, green, red

library(ggpubr)
library(ggplot2) 

# Unify colours
group_colors <- colors2[1:length(unique(CD8_combined_clean$group))]


plot_violin_score <- function(object, score_name, group_col, ylabel){
  
  plot_data <- FetchData(
    object,
    vars = c(score_name, group_col)
  )
  
  colnames(plot_data) <- c(
    "Score",
    "Group"
  )
  
  
  p <- ggplot(
    plot_data,
    aes(
      x = Group,
      y = Score,
      fill = Group
    )
  ) +
    geom_violin(
      width = 0.9,
      alpha = 0.9,
      color = "black",
      linewidth = 0.3
    ) +
    geom_boxplot(
      width = 0.15,
      fill = "white",
      outlier.shape = NA,
      linewidth = 0.5
    ) +
    scale_fill_manual(
      values = group_colors
    ) +
    
    # add the statistical test
    stat_compare_means(
      method = "wilcox.test",
      label = "p.signif",
      size = 5
    ) +
    
    theme_classic(
      base_size = 18
    ) +
    theme(
      axis.text.x = element_text(
        size = 14,
        angle = 45,
        hjust = 1
      ),
      axis.text.y = element_text(
        size = 14
      ),
      axis.title.x = element_blank(),
      axis.title.y = element_text(
        size = 16,
        face = "bold"
      ),
      legend.position = "none"
    ) +
    labs(
      y = ylabel
    )
  
  return(p)
}


TCR <- plot_violin_score(
  CD8_combined_clean,
  score_name = "TCR Signaling",
  group_col = "group",
  ylabel = "Module Score"
)

ggsave(
  "Figure4_TCR_Score.pdf",
  TCR,
  width = 4,
  height = 6
)

Trm <- plot_violin_score(
  CD8_combined_clean,
  score_name = "Trm Score",
  group_col = "group",
  ylabel = "Module Score"
)

ggsave(
  "Figure4_Trm_Score.pdf",
  Trm,
  width = 4,
  height = 6
)

colnames(CD8_combined_clean@meta.data)


Activation <- plot_violin_score(
  CD8_combined_clean,
  score_name = "Activation:Effector function",
  group_col = "group",
  ylabel = "Module Score"
)

ggsave(
  "Figure4_Activation_Score.pdf",
  Activation,
  width = 4,
  height = 6
)





# Figure5 #######
library(tidyverse)
library(combinat)
library(clusterProfiler)
library(ggplot2)
library(Seurat)
library(dplyr)
library(patchwork)
library(reshape2)
library(RColorBrewer)
library(ggrepel) # for annotating text
library(magrittr)
library(harmony)
library(cowplot)
source("~/SH/Function/ProcessSingleCellData.R")
source("~/SH/Function/FindClusterMarkersParallel.R")
source("~/SH/Function/plot_umap_axis.R")
source("~/SH/Function/plot_combined_features.R")
Mye <- subset(all_celltype,subset = main_type=="Myeloid cells")

VlnPlot(Mye,
        features = c("nFeature_RNA", "nCount_RNA", "percent.mt","percent.HB","percent.rp"), 
        pt.size = 0, # no points needed, so set pt.size = 0
        ncol = 4)

meta.data <- Mye@meta.data

# Drop all columns starting with RNA_snn_res
meta.data <- meta.data[, !grepl("^RNA_snn_res", colnames(meta.data))]

Mye@meta.data <- meta.data

meta.data <- Mye@meta.data

VlnPlot(Mye, features = c("nFeature_RNA", "nCount_RNA", "percent.mt","percent.HB"),pt.size = 0, ncol = 3)

# Step 1: data normalization
Mye <- NormalizeData(Mye, normalization.method = "LogNormalize", scale.factor = 10000)
print("Data normalization complete")

# Step 2: select highly variable features, excluding the specified genes
# First find all highly variable genes
Mye <- FindVariableFeatures(Mye, selection.method = "vst", nfeatures = 2000)
print("Initial highly variable gene selection complete")

# Get the current highly variable genes
var_genes <- VariableFeatures(Mye)
print(paste("Number of initially selected highly variable genes:", length(var_genes)))
print(var_genes)
# Prepare the list of genes to remove
Gene_Delet <- unlist(Gene_Delet)
Gene_Delet <- Gene_Delet[!is.na(Gene_Delet)]
Gene_Delet <- unique(Gene_Delet)


IG_genes <- rownames(Mye)[grepl("^IG[HLKMVJ]", rownames(Mye), ignore.case = TRUE)]


# Match all TCR genes with a regex pattern

# Usage example
# Assume the gene names of your single-cell data are in the gene_names vector
gene_names <- rownames(Mye@assays$RNA)

# Identify all TCR genes
Tcr_genes <- identify_tcr_genes(gene_names)


all_genes_to_remove <- c(IG_genes,Tcr_genes,Gene_Delet)

print(paste("Total number of genes to exclude from the highly variable genes:", length(all_genes_to_remove)))


# Remove unwanted genes from the highly variable genes
current_var_genes <- VariableFeatures(Mye)
clean_var_genes <- setdiff(current_var_genes, all_genes_to_remove)
print(paste("Number of highly variable genes after removing blacklisted genes:", length(clean_var_genes)))

# Set the cleaned highly variable genes back in the Seurat object
VariableFeatures(Mye) <- clean_var_genes
print(paste("Number of highly variable genes used:", length(VariableFeatures(Mye))))

### Equivalent to Mye@assays$RNA@var.features
top10 <- head(VariableFeatures(Mye))
### Plot with VariableFeaturePlot
plot1 <- VariableFeaturePlot(Mye)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot2
# Step 3: scale the data
# Also regress out counts, mitochondrial content and cell cycle
Mye <- ScaleData(Mye, vars.to.regress = c("S.Score", "G2M.Score", "percent.mt", "nCount_RNA"))

print("Data scaling complete")

# Step 4: run PCA
Mye <- RunPCA(Mye, features = VariableFeatures(object = Mye))
print("PCA complete")
DimPlot(Mye, reduction = "pca")
### Choose a suitable number of PCA dimensions
##Inspect genes across different dimensions
VizDimLoadings(object = Mye)

## Method 1
ElbowPlot(Mye)
## Method 2
# Load the required packages
library(findPC)

# Assume scRNA is your Seurat object

# Extract PCA standard deviations (stdev) in descending order
stdev_sorted <- sort(Mye@reductions$pca@stdev, decreasing = TRUE)

# Inspect the standard deviations after sorting
print(stdev_sorted)

# Use findPC to determine the optimal number of PCs
# Note: number should be a range or a vector of values, not a single value
# Below we inspect the first 50 PCs

result <- findPC(
  sdev = stdev_sorted, # standard deviations already sorted in descending order
  number = 50,       # examine the first 1 to 50 PCs
  method = "all",      # evaluate all available methods; default is "perpendicular line"
  figure = TRUE        # draw the result figure
)

# Print the findPC results
print(result)

## Method 3

library(PCAtools)
elbow <- findElbowPoint(stdev_sorted)

## Method 4
DimHeatmap(Mye, dims = 1:12, cells = 500, balanced = TRUE)

unique(meta.data$orig.ident)
# Step 5: run Harmony for batch correction
dims_use <- 1:15
unique(Mye$orig.ident)
group_by_vars <- "orig.ident"  # change this variable as needed
Mye <- RunHarmony(Mye, reduction = "pca",
                  group.by.vars = group_by_vars,
                  reduction.save = "harmony",
                  dims.use = dims_use)
print("Harmony batch correction complete")


# Step 6: build the neighbor graph
Mye <- FindNeighbors(Mye,reduction = "harmony", dims = dims_use)
print("Neighbor graph construction complete")

# Step 7: run clustering at different resolutions
resolution_seq <- seq(0,0.8, 0.1)
for (res in resolution_seq) {
  Mye <- FindClusters(Mye,resolution = res)
  print(paste("Clustering at resolution", res, "completed"))
}

# Step 8: run UMAP for dimensionality reduction
Mye <- RunUMAP(Mye, reduction = "harmony", dims = dims_use, reduction.name = "umap")
print("UMAP dimensionality reduction complete")
DimPlot(Mye)

Idents(Mye) <- "RNA_snn_res.0.1"
Mye$RNA_snn_res.0.3

DotPlot(Mye,features = "CLEC10A")
DimPlot(Mye)

FeaturePlot(Mye,features = "CD1C")

table(Mye$RNA_snn_res.0.7)
library(clustree)



FindClusterMarkersParallel(
  Mye,
  output_prefix = "Myes_",
  output_dir = "Findmarker",
  workers = 50,
  resolution_columns = paste0("RNA_snn_res.", seq(0.1, 0.8, by = 0.1))
)

metadata <- Mye@meta.data
colnames(Mye@meta.data)
saveRDS(Mye, file = "Mye.rds")
# > table(Mye@meta.data$RNA_snn_res.0.1)
# 
# 0   1   2   3   4   5   6   7   8 
# 430 335 215 139 137 126  33  18  18 
## Subtypes 1, 3, 7

####Myeloid second-round annotation########

Mye_subset <- subset(Mye, subset = !RNA_snn_res.0.1 %in% c("1", "3", "7","4"))
DimPlot(Mye_subset,label = T)


VlnPlot(Mye_subset,
        features = c("nFeature_RNA", "nCount_RNA", "percent.mt","percent.HB","percent.rp"), 
        pt.size = 0, # no points needed, so set pt.size = 0
        ncol = 4)

meta.data <- Mye_subset@meta.data

# Drop all columns starting with RNA_snn_res
meta.data <- meta.data[, !grepl("^RNA_snn_res", colnames(meta.data))]

Mye_subset@meta.data <- meta.data

meta.data <- Mye_subset@meta.data

VlnPlot(Mye_subset, features = c("nFeature_RNA", "nCount_RNA", "percent.mt","percent.HB"),pt.size = 0, ncol = 3)

# Step 1: data normalization
Mye_subset <- NormalizeData(Mye_subset, normalization.method = "LogNormalize")
print("Data normalization complete")

# Step 2: select highly variable features, excluding the specified genes
# First find all highly variable genes
Mye_subset <- FindVariableFeatures(Mye_subset, selection.method = "vst", nfeatures = 2000)
print("Initial highly variable gene selection complete")

# Get the current highly variable genes
var_genes <- VariableFeatures(Mye_subset)
print(paste("Number of initially selected highly variable genes:", length(var_genes)))
print(var_genes)
# Prepare the list of genes to remove
Gene_Delet <- unlist(Gene_Delet)
Gene_Delet <- Gene_Delet[!is.na(Gene_Delet)]
Gene_Delet <- unique(Gene_Delet)


IG_genes <- rownames(Mye_subset)[grepl("^IG[HLKMVJ]", rownames(Mye_subset), ignore.case = TRUE)]


# Match all TCR genes with a regex pattern

# Usage example
# Assume the gene names of your single-cell data are in the gene_names vector
gene_names <- rownames(Mye_subset@assays$RNA)

# Identify all TCR genes
Tcr_genes <- identify_tcr_genes(gene_names)


all_genes_to_remove <- c(IG_genes,Tcr_genes,Gene_Delet)

print(paste("Total number of genes to exclude from the highly variable genes:", length(all_genes_to_remove)))


# Remove unwanted genes from the highly variable genes
current_var_genes <- VariableFeatures(Mye_subset)
clean_var_genes <- setdiff(current_var_genes, all_genes_to_remove)
print(paste("Number of highly variable genes after removing blacklisted genes:", length(clean_var_genes)))

# Set the cleaned highly variable genes back in the Seurat object
VariableFeatures(Mye_subset) <- clean_var_genes
print(paste("Number of highly variable genes used:", length(VariableFeatures(Mye_subset))))

### Equivalent to Mye_subset@assays$RNA@var.features
top10 <- head(VariableFeatures(Mye_subset))
### Plot with VariableFeaturePlot
plot1 <- VariableFeaturePlot(Mye_subset)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot2
# Step 3: scale the data
# Also regress out counts, mitochondrial content and cell cycle
Mye_subset <- ScaleData(Mye_subset, vars.to.regress = c("S.Score", "G2M.Score", "percent.mt", "nCount_RNA"))

print("Data scaling complete")

# Step 4: run PCA
Mye_subset <- RunPCA(Mye_subset, features = VariableFeatures(object = Mye_subset))
print("PCA complete")
DimPlot(Mye_subset, reduction = "pca")
### Choose a suitable number of PCA dimensions
##Inspect genes across different dimensions
VizDimLoadings(object = Mye_subset)

## Method 1
ElbowPlot(Mye_subset)
## Method 2
# Load the required packages
library(findPC)

# Assume scRNA is your Seurat object

# Extract PCA standard deviations (stdev) in descending order
stdev_sorted <- sort(Mye_subset@reductions$pca@stdev, decreasing = TRUE)

# Inspect the standard deviations after sorting
print(stdev_sorted)

# Use findPC to determine the optimal number of PCs
# Note: number should be a range or a vector of values, not a single value
# Below we inspect the first 50 PCs

result <- findPC(
  sdev = stdev_sorted, # standard deviations already sorted in descending order
  number = 50,       # examine the first 1 to 50 PCs
  method = "all",      # evaluate all available methods; default is "perpendicular line"
  figure = TRUE        # draw the result figure
)

# Print the findPC results
print(result)

## Method 3

library(PCAtools)
elbow <- findElbowPoint(stdev_sorted)

## Method 4
DimHeatmap(Mye_subset, dims = 1:12, cells = 500, balanced = TRUE)

unique(meta.data$orig.ident)
# Step 5: run Harmony for batch correction
dims_use <- 1:12
unique(Mye_subset$orig.ident)
group_by_vars <- "orig.ident"  # change this variable as needed
Mye_subset <- RunHarmony(Mye_subset, reduction = "pca",
                         group.by.vars = group_by_vars,
                         reduction.save = "harmony",
                         dims.use = dims_use)
print("Harmony batch correction complete")


# Step 6: build the neighbor graph
Mye_subset <- FindNeighbors(Mye_subset,reduction = "harmony", dims = dims_use)
print("Neighbor graph construction complete")

# Step 7: run clustering at different resolutions
resolution_seq <- seq(0,0.8, 0.1)
for (res in resolution_seq) {
  Mye_subset <- FindClusters(Mye_subset,resolution = res)
  print(paste("Clustering at resolution", res, "completed"))
}

# Step 8: run UMAP for dimensionality reduction
Mye_subset <- RunUMAP(Mye_subset, reduction = "harmony", dims = dims_use, reduction.name = "umap")
print("UMAP dimensionality reduction complete")
DimPlot(Mye_subset)

Idents(Mye_subset) <- "RNA_snn_res.0.1"
Mye_subset$RNA_snn_res.0.3

DotPlot(Mye_subset,features = "CLEC10A")
DimPlot(Mye_subset)

FeaturePlot(Mye_subset,features = "CD1C")

table(Mye_subset$RNA_snn_res.0.7)
library(clustree)



FindClusterMarkersParallel(
  Mye_subset,
  output_prefix = "Mye_subsets_",
  output_dir = "Findmarker",
  workers = 50,
  resolution_columns = paste0("RNA_snn_res.", seq(0.1, 0.8, by = 0.1))
)

metadata <- Mye_subset@meta.data
colnames(Mye_subset@meta.data)
saveRDS(Mye_subset, file = "Mye_subset.rds")

Idents(Mye_subset) <- "RNA_snn_res.0.8"
DimPlot(Mye_subset,label = T)
clustree(Mye_subset)

DotPlot(Mye_subset,features = c("FCER1A","CD1C","CD68","S100A9","CD163","CCL19"))
DotPlot(Mye_subset,features = c("FCN1","CTSS"))
table(Mye_subset$RNA_snn_res.0.4)
# > table(Mye_subset$RNA_snn_res.0.4)
# 
# 0   1   2   3   4   5   6   7   8   9 
# 194 182 159 103  79  71  71  48  33  19 
## Subtype 0 FCN1 Mac
## Subtype 1 
DotPlot(Mye,features = "KRT18")

DotPlot(Mye_subset,features = "KRT18")

table(Mye_subset$RNA_snn_res.0.1)

####Myeloid third-round annotation######### 
Idents(Mye_subset2) <- "RNA_snn_res.0.1"
Mye_subset2 <- subset(Mye_subset, subset = !RNA_snn_res.0.1 %in% c("3"))


VlnPlot(Mye_subset2,
        features = c("nFeature_RNA", "nCount_RNA", "percent.mt","percent.HB","percent.rp"), 
        pt.size = 0, # no points needed, so set pt.size = 0
        ncol = 4)

meta.data <- Mye_subset2@meta.data

# Drop all columns starting with RNA_snn_res
meta.data <- meta.data[, !grepl("^RNA_snn_res", colnames(meta.data))]

Mye_subset2@meta.data <- meta.data

meta.data <- Mye_subset2@meta.data

VlnPlot(Mye_subset2, features = c("nFeature_RNA", "nCount_RNA", "percent.mt","percent.HB"),pt.size = 0, ncol = 3)

# Step 1: data normalization
Mye_subset2 <- NormalizeData(Mye_subset2, normalization.method = "LogNormalize")
print("Data normalization complete")

# Step 2: select highly variable features, excluding the specified genes
# First find all highly variable genes
Mye_subset2 <- FindVariableFeatures(Mye_subset2, selection.method = "vst", nfeatures = 2000)
print("Initial highly variable gene selection complete")

# Get the current highly variable genes
var_genes <- VariableFeatures(Mye_subset2)
print(paste("Number of initially selected highly variable genes:", length(var_genes)))
print(var_genes)
# Prepare the list of genes to remove
Gene_Delet <- unlist(Gene_Delet)
Gene_Delet <- Gene_Delet[!is.na(Gene_Delet)]
Gene_Delet <- unique(Gene_Delet)


IG_genes <- rownames(Mye_subset2)[grepl("^IG[HLKMVJ]", rownames(Mye_subset2), ignore.case = TRUE)]


# Match all TCR genes with a regex pattern

# Usage example
# Assume the gene names of your single-cell data are in the gene_names vector
gene_names <- rownames(Mye_subset2@assays$RNA)

# Identify all TCR genes
Tcr_genes <- identify_tcr_genes(gene_names)


all_genes_to_remove <- c(IG_genes,Tcr_genes,Gene_Delet)

print(paste("Total number of genes to exclude from the highly variable genes:", length(all_genes_to_remove)))


# Remove unwanted genes from the highly variable genes
current_var_genes <- VariableFeatures(Mye_subset2)
clean_var_genes <- setdiff(current_var_genes, all_genes_to_remove)
print(paste("Number of highly variable genes after removing blacklisted genes:", length(clean_var_genes)))

# Set the cleaned highly variable genes back in the Seurat object
VariableFeatures(Mye_subset2) <- clean_var_genes
print(paste("Number of highly variable genes used:", length(VariableFeatures(Mye_subset2))))

### Equivalent to Mye_subset2@assays$RNA@var.features
top10 <- head(VariableFeatures(Mye_subset2))
### Plot with VariableFeaturePlot
plot1 <- VariableFeaturePlot(Mye_subset2)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot2
# Step 3: scale the data
# Also regress out counts, mitochondrial content and cell cycle
Mye_subset2 <- ScaleData(Mye_subset2, vars.to.regress = c("S.Score", "G2M.Score", "percent.mt", "nCount_RNA"))

print("Data scaling complete")

# Step 4: run PCA
Mye_subset2 <- RunPCA(Mye_subset2, features = VariableFeatures(object = Mye_subset2))
print("PCA complete")
DimPlot(Mye_subset2, reduction = "pca")
### Choose a suitable number of PCA dimensions
##Inspect genes across different dimensions
VizDimLoadings(object = Mye_subset2)

## Method 1
ElbowPlot(Mye_subset2)
## Method 2
# Load the required packages
library(findPC)

# Assume scRNA is your Seurat object

# Extract PCA standard deviations (stdev) in descending order
stdev_sorted <- sort(Mye_subset2@reductions$pca@stdev, decreasing = TRUE)

# Inspect the standard deviations after sorting
print(stdev_sorted)

# Use findPC to determine the optimal number of PCs
# Note: number should be a range or a vector of values, not a single value
# Below we inspect the first 50 PCs

result <- findPC(
  sdev = stdev_sorted, # standard deviations already sorted in descending order
  number = 50,       # examine the first 1 to 50 PCs
  method = "all",      # evaluate all available methods; default is "perpendicular line"
  figure = TRUE        # draw the result figure
)

# Print the findPC results
print(result)

## Method 3

library(PCAtools)
elbow <- findElbowPoint(stdev_sorted)

## Method 4
DimHeatmap(Mye_subset2, dims = 1:12, cells = 500, balanced = TRUE)

unique(meta.data$orig.ident)
# Step 5: run Harmony for batch correction
dims_use <- 1:12
unique(Mye_subset2$orig.ident)
group_by_vars <- "orig.ident"  # change this variable as needed
Mye_subset2 <- RunHarmony(Mye_subset2, reduction = "pca",
                          group.by.vars = group_by_vars,
                          reduction.save = "harmony",
                          dims.use = dims_use)
print("Harmony batch correction complete")


# Step 6: build the neighbor graph
Mye_subset2 <- FindNeighbors(Mye_subset2,reduction = "harmony", dims = dims_use)
print("Neighbor graph construction complete")

# Step 7: run clustering at different resolutions
resolution_seq <- seq(0,0.8, 0.1)
for (res in resolution_seq) {
  Mye_subset2 <- FindClusters(Mye_subset2,resolution = res)
  print(paste("Clustering at resolution", res, "completed"))
}

# Step 8: run UMAP for dimensionality reduction
Mye_subset2 <- RunUMAP(Mye_subset2, reduction = "harmony", dims = dims_use, reduction.name = "umap")
print("UMAP dimensionality reduction complete")
DimPlot(Mye_subset2)

Idents(Mye_subset2) <- "RNA_snn_res.0.1"
Mye_subset2$RNA_snn_res.0.3

DotPlot(Mye_subset2,features = "CLEC10A")
DimPlot(Mye_subset2)

FeaturePlot(Mye_subset2,features = "CD1C")

table(Mye_subset2$RNA_snn_res.0.7)
library(clustree)



FindClusterMarkersParallel(
  Mye_subset2,
  output_prefix = "Mye_subset2s_",
  output_dir = "Findmarker",
  workers = 50,
  resolution_columns = paste0("RNA_snn_res.", seq(0.1, 0.8, by = 0.1))
)

metadata <- Mye_subset2@meta.data
colnames(Mye_subset2@meta.data)
saveRDS(Mye_subset2, file = "Mye_subset2.rds")

Idents(Mye_subset2) <- "RNA_snn_res.0.4"
DimPlot(Mye_subset2,label = T)
clustree(Mye_subset2)

DotPlot(Mye_subset2,features = c("FCER1A","CD1C","CD68","S100A9","CD163","CCL19"))
DotPlot(Mye_subset2,features = c("FCN1","CTSS"))
table(Mye_subset2$RNA_snn_res.0.4)
# > table(Mye_subset2$RNA_snn_res.0.6)
# 
# 0   1   2   3   4   5   6   7   8 
# 200 125 123  96  66  46  37  33  18 
## Subtype 0 FCN1 Mac
## Subtype 1 INHBA Mac
## Subtype 2 CEBPB Mono
## Subtype 3 FCER1A DC
## Subtype 4 C1QC Mac
## Subtype 5 MMP12 Mac
## Subtype 6 LCN2 Neutrophils
## Subtype 7 BATF3 DC
DotPlot(Mye,features = "FCER1A")
DotPlot(Mye_subset_new,features = "FCER1A")
c("CD68","CD163","CD14","FCGR3A","LCN2","S100P","CLEC10A","BATF3","CCR7","CCL19","LAMP3")

DotPlot(Mye_subset_new,features = "CD36")


DotPlot(Mye_subset2,features = "MMP19")
DotPlot(Mye_subset2,features = "MMP12")
table(Mye_subset2$RNA_snn_res.0.1)
FeaturePlot(Mye_subset2,features = "S100A8")

Mye_subset2 <- RenameIdents(Mye_subset2,
                             "0"="FCN1_Mac",
                             "1"="INHBA_Mac", 
                             "2"="CEBPB_Mono", 
                             "3"= "FCER1A_DC", 
                             "4"= "C1QC_Mac", 
                             "5"= "MMP12_Mac",
                            "6"="Neutrophils",
                            "7"="BATF3_DC")
DimPlot(Mye_subset2,label = T)

saveRDS(Mye_subset2,file = "Mye_subset_new.rds")
Mye_subset2$subtype <- Idents(Mye_subset2)
DimPlot(Mye_subset_new)

DotPlot(Mye_subset_new,features = "FCN1")

unique(Mye_subset_new$subtype)

# Convert factor to character for replacement
Mye_subset_new$subtype <- as.character(Mye_subset_new$subtype)

# Perform the renaming
Mye_subset_new$subtype[Mye_subset_new$subtype == "MMP12_Mac"] <- "SPP1_Mac"

# Convert back to factor
Mye_subset_new$subtype <- as.factor(Mye_subset_new$subtype)

# Check whether the edit took effect
unique(Mye_subset_new$subtype)


## Figure5_Mac UMAP scoring#############
# 1. Create new subtype labels
Mye_subset_new$subtype_renamed <- as.character(Mye_subset_new$subtype)

# 2. Rename and merge
Mye_subset_new$subtype_renamed[Mye_subset_new$subtype_renamed == "C1QC_Mac"] <- "FOLR2_Mac"
Mye_subset_new$subtype_renamed[Mye_subset_new$subtype_renamed == "FCN1_Mac"] <- "FCN1_Mac"  # unchanged
Mye_subset_new$subtype_renamed[Mye_subset_new$subtype_renamed %in% c("INHBA_Mac", "SPP1_Mac")] <- "PLIN2_Mac"

# 3. Convert to factor
Mye_subset_new$subtype_renamed <- factor(Mye_subset_new$subtype_renamed)

# 4. Check the result after renaming
table(Mye_subset_new$subtype_renamed)

Mye_subset_new$subtype <- Mye_subset_new$subtype_renamed


colors2 <- c(
  "#223D6C",
  "#B53E2B",
  "#E7BA52",
  "#408444",
  "#431A3D",
  "#7A142C",
  "#5D90BA",
  "#91612D",
  "#6E568C",
  "#355070"
)
unique(Mye_subset_new$subtype)

df1 <- Mye_subset_new@reductions$umap@cell.embeddings %>%
  as.data.frame() %>%
  cbind(cluster = Mye_subset_new@meta.data$subtype)

unique(Mye_subset_new$subtype)

colnames(df1) <- c("UMAP_1","UMAP_2","cluster")

colnames(df1) 


library(cowplot)
library(grid)

plot_umap <- ggplot(df1, 
                    aes(x = UMAP_1, 
                        y = UMAP_2, 
                        color = factor(Mye_subset_new@meta.data$subtype))) +
  geom_point(size = 1, alpha = 1) +
  theme_classic() +
  scale_color_manual(values = colors2) +
  guides(
    color = "none",
    x = ggh4x::guide_axis_truncated(
      trunc_lower = unit(0, "npc"),
      trunc_upper = unit(3, "cm")
    ),
    y = ggh4x::guide_axis_truncated(
      trunc_lower = unit(0, "npc"),
      trunc_upper = unit(3, "cm")
    )
  ) +
  theme(
    axis.line = element_line(
      arrow = arrow(type = "closed", length = unit(0.2, "cm"))
    ),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.title.x = element_text(hjust = 0, vjust = -0.5),
    axis.title.y = element_text(hjust = 0, vjust = 1.5),
    axis.title = element_text(size = 14)
  )



# Generate the legend separately
plot_legend <- ggplot(df1, 
                      aes(x = UMAP_1, 
                          y = UMAP_2, 
                          color = factor(Mye_subset_new@meta.data$subtype))) +
  geom_point(size = 0.5, alpha = 0.5) +
  scale_color_manual(values = colors2) +
  theme_classic() +
  guides(
    color = guide_legend(
      title = NULL,
      override.aes = list(
        size = 5,
        alpha = 1,
        shape = 16
      )
    )
  ) +
  theme(
    legend.key.size = unit(1, "cm"),
    legend.text = element_text(size = 10),
    legend.position = "right"
  )


# Extract legend
legend <- cowplot::get_legend(plot_legend)


# Save UMAP
ggsave(
  filename = "Figure5A_Umap_Mac.tiff",
  plot = plot_umap,
  width = 2.5,
  height = 3,
  dpi = 600
)


# Save the legend
ggsave(
  filename = "Figure5A_Umap_Umap_Mac_legend.pdf",
  plot = cowplot::ggdraw(legend),
  width = 2,
  height = 4,
  dpi = 500
)

saveRDS(Mye_subset_new,file = "Mye_subset_new.rds")

colnames(Mye_subset_new@meta.data)
unique(Mye_subset_new$sampleid)

unique(Mye_subset_new$subtype_renamed)

Mye_subset_new@meta.data <- Mye_subset_new@meta.data[, c(
  "orig.ident",
  "nCount_RNA",
  "nFeature_RNA",
  "sampleid",
  "main_type",
  "subtype"
)]

Mye_subset_new <- AddModuleScore(
  Mye_subset_new,
  features = Mac1_score,
  name = names(Mac1_score)
)

colnames(Mye_subset_new@meta.data)[149:150] <- names(Mac1_score)

unique(Mye_subset_new$subtype)
table(Mye_subset_new$subtype)
Mye_subset_new$subtype_renamed

Mac_cells <- subset(
  Mye_subset_new,
  subset = subtype_renamed %in% c(
    "FCN1_Mac",
    "PLIN2_Mac",
    "FOLR2_Mac"
  )
)

DotPlot(Mac_cells,features = c("M1","M2"))

df <- FetchData(
  Mac_cells,
  vars = c("subtype_renamed", "M1", "M2")
)

library(reshape2)
library(ggplot2)
colnames(df)

df_long <- reshape2::melt(
  df,
  id.vars = "subtype_renamed",
  measure.vars = c("M1", "M2"),
  variable.name = "score_type",
  value.name = "score"
)


my_colors <- c(
  "#223D6C",
  "#B53E2B",
  "#E7BA52",
  "#408444",
  "#431A3D",
  "#7A142C",
  "#5D90BA",
  "#91612D",
  "#6E568C",
  "#355070"
)
p1 <- ggplot(df, aes(x = subtype_renamed, y = M1, fill = subtype_renamed)) +
  geom_violin(trim = FALSE, width = 0.9, linewidth = 0.4) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white") +
  geom_jitter(
    size = 0.6,
    alpha = 0.5,
    width = 0.15
  ) +
  scale_fill_manual(values = my_colors) +
  labs(
    title = "M1-like Score across Macrophage Subtypes",
    x = NULL,
    y = "M1 Score"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none"
  )


p2 <- ggplot(df, aes(x = subtype_renamed, y = M2, fill = subtype_renamed)) +
  geom_violin(trim = FALSE, width = 0.9, linewidth = 0.4) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white") +
  geom_jitter(
    size = 0.6,
    alpha = 0.5,
    width = 0.15
  ) +
  scale_fill_manual(values = my_colors) +
  labs(
    title = "M2-like Score across Macrophage Subtypes",
    x = NULL,
    y = "M2 Score"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none"
  )
ggsave(p1,filename = "Figure5_MAC_M1.pdf", width = 5, height = 4, dpi = 500)

ggsave(p2,filename = "Figure5_MAC_M2.pdf", width = 5, height = 4, dpi = 500)

## Figure5_Mac gene expression dot plot#############
# 1. Create new subtype labels
Mac_subset$subtype_renamed <- as.character(Mac_subset$subtype)

# 2. Rename and merge
Mac_subset$subtype_renamed[Mac_subset$subtype_renamed == "C1QC_Mac"] <- "FOLR2_Mac"
Mac_subset$subtype_renamed[Mac_subset$subtype_renamed == "FCN1_Mac"] <- "FCN1_Mac"  # unchanged
Mac_subset$subtype_renamed[Mac_subset$subtype_renamed %in% c("INHBA_Mac", "SPP1_Mac")] <- "PLIN2_Mac"

# 3. Convert to factor
Mac_subset$subtype_renamed <- factor(Mac_subset$subtype_renamed)

# 4. Check the result after renaming
table(Mac_subset$subtype_renamed)

# 5. Set as the default grouping
Idents(Mac_subset) <- "subtype_renamed"

# Define signature genes
features <- c("FOLR2", "SELENOP", "STAB1",
              "FCN1", "S100A8", "S100A9",
              "PLIN2", "ABCA1", "PPARG")

# Set the subtype order
Mac_subset$subtype_renamed <- factor(Mac_subset$subtype_renamed, 
                                     levels = c("FOLR2_Mac", "FCN1_Mac", "PLIN2_Mac"))

# Set Idents
Idents(Mac_subset) <- "subtype_renamed"

# Draw an optimized DotPlot
p <- DotPlot(Mac_subset, 
             features = features,
             group.by = "subtype_renamed",
             cols = c("grey95", "#2166ac"),
             dot.scale = 10) +
  coord_flip() +
  theme_classic(base_size = 12) +
  theme(
    # axis text
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, 
                               size = 11, face = "italic", color = "black"),
    axis.text.y = element_text(size = 12, face = "bold", color = "black"),
    axis.title = element_blank(),
    
    # legend settings
    legend.position = "right",
    legend.title = element_text(size = 11, face = "bold"),
    legend.text = element_text(size = 10),
    legend.key = element_rect(fill = "white", color = NA),
    
    # axis line settings
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black", linewidth = 0.5),
    
    # grid and background
    panel.grid.major = element_line(color = "grey95", linewidth = 0.3),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    
    # margins
    plot.margin = margin(10, 15, 10, 10)
  ) +
  labs(size = "Percent\nExpressed", color = "Average\nExpression") +
  scale_color_gradient(low = "grey95", high = "#2166ac") +
  # remove the white stroke around points
  guides(
    size = guide_legend(override.aes = list(stroke = 0, shape = 16)),
    color = guide_colorbar(order = 1)
  ) +
  # Add separator lines between gene groups
  geom_vline(xintercept = c(3.5, 6.5), 
             linetype = "dashed", 
             color = "grey60", 
             linewidth = 0.3)

# Show the figure
print(p)


# Save high-quality images
ggsave("Mac_DotPlot_final.pdf", p, width = 4, height = 5, dpi = 300)
ggsave("Mac_DotPlot_final.png", p, width = 4, height = 5, dpi = 600)

## Figure5 Integrated SCC macrophage comparison################
table(Mye_37985817$group)
table(Mye_37985817$sub_cluster)
table(Mye_subset_new$subtype)

Mac_SCC <- subset(
  Mye_37985817,
  subset = sub_cluster %in% c(
    "Mac_C0_SLC40A1",
    "Mac_C4_APOC1",
    "Mac_C5_MMP9",
    "Mac_C8_CXCL11",
    'Mac_C12_LPL'
  )
)
colnames(Mac_SCC@meta.data)

Mac_combined <- merge(Mac_cells, y = Mac_SCC, 
                      add.cell.ids = c("NECC", "NG"), 
                      project = "Mac_combined")

Mac_combined <- JoinLayers(Mac_combined)


Mac_combined <- AddModuleScore(
  Mac_combined,
  features = Mac1_score,
  name = names(Mac1_score)
)

colnames(Mac_combined@meta.data)[42:43] <- c("M1 score","M2 score")

Mac_combined$group_source <- ifelse(
  grepl("^NECC_", colnames(Mac_combined)),
  "NECC",
  "NG"
)

Idents(Mac_combined) <- "group_source"

VlnPlot(Mac_combined,features = "M1 score")
VlnPlot(Mac_combined,features = "M2 score")
## M1 and M2 scores did not match expectations; SCC macrophages lean more towards M2

## Figure5- Communication between the major NSH class and other subtypes#################
library(CellChat)
library(tidyverse)  
library(ggalluvial)
library(Seurat)
library(data.table)
library(ggsci)
# Inspect the current cell subtypes
unique(all_celltype_new$subtype)


# 1. Create a new renamed column
all_celltype_new$subtype_renamed <- as.character(all_celltype_new$subtype)

# 2. Merge all subtypes starting with NECC- into "NECC"
all_celltype_new$subtype_renamed[grep("^NSH_", all_celltype_new$subtype_renamed)] <- "NECC"

# 3. Rename and merge macrophage subtypes
# C1QC_Mac -> FOLR2_Mac
all_celltype_new$subtype_renamed[all_celltype_new$subtype_renamed == "C1QC_Mac"] <- "FOLR2_Mac"

# FCN1_Mac stays unchanged
all_celltype_new$subtype_renamed[all_celltype_new$subtype_renamed == "FCN1_Mac"] <- "FCN1_Mac"

# INHBA_Mac and MMP12_Mac -> PLIN2_Mac
all_celltype_new$subtype_renamed[all_celltype_new$subtype_renamed %in% c("INHBA_Mac", "MMP12_Mac")] <- "PLIN2_Mac"

# 4. Convert to factor
all_celltype_new$subtype_renamed <- factor(all_celltype_new$subtype_renamed)

# 5. Check the distribution after renaming
cat("=== Distribution of all subtypes after renaming ===\n")
print(table(all_celltype_new$subtype_renamed))

# 6. Validate the macrophage subtypes
mac_subtypes <- sort(unique(all_celltype_new$subtype_renamed[grep("Mac", all_celltype_new$subtype_renamed)]))
cat("\n=== Macrophage subtypes ===\n")
print(mac_subtypes)

print(sort(unique(all_celltype_new$subtype_renamed)))

# Make a copy of the original cell labels
all_celltype_new$subtype_New_mac_merged <- as.character(all_celltype_new$subtype_renamed)

## Extract the expression matrix and cell classification info
data.input <- GetAssayData(all_celltype_new, assay = "RNA", slot = "data")
identity <- subset(all_celltype_new@meta.data, select = "subtype_New_mac_merged")


unique(identity$subtype_New_mac_merged)


## group.by determines the interacting groups
cellchat <- createCellChat(object = data.input, meta = identity,  group.by = "subtype_New_mac_merged")

## Available options: CellChatDB.human, CellChatDB.mouse
CellChatDB <- CellChatDB.human
##Run dev.new() when the next plot does not show up
showDatabaseCategory(CellChatDB)


unique(CellChatDB$interaction$annotation)
## use Secreted Signaling for cell-cell communication analysis; choose as you go, or do all three
CellChatDB.use <- subsetDB(CellChatDB, search = c("ECM-Receptor","Secreted Signaling","Cell-Cell Contact"))
cellchat@DB <- CellChatDB.use # set the used database in the object
c("ECM-Receptor","Secreted Signaling","Cell-Cell Contact")
## 1. Preprocessing pipeline for the constructed object#####

# Subset the signalling gene expression data to save computation
cellchat <- subsetData(cellchat)

# Identify overexpressed genes
cellchat <- identifyOverExpressedGenes(cellchat)

# Identify ligand-receptor pairs
cellchat <- identifyOverExpressedInteractions(cellchat)

# Project ligands and receptors onto the PPI network
cellchat <- projectData(cellchat, PPI.human)


# Infer the cell-cell communication network from communication probabilities
cellchat <- computeCommunProb(cellchat, raw.use = FALSE)

# If a cell group has only a few cells, filter out its cell-cell communication
cellchat <- filterCommunication(cellchat, min.cells = 10)

# subsetCommunication gives easy access to the inferred cell-cell communication of interest.

# Returns a data frame with all inferred ligand/receptor-level cell-cell communication. Set slot.name = "netP" to access signaling pathway-level inferred communication
df.net <- subsetCommunication(cellchat)

write.csv(df.net,file = "cellchart4.csv")
saveRDS(cellchat,file = "cellchart_NSHall_Macsubset.rds")

cellchat <- cellchart_NSHall_Macsubset

levels(cellchat@idents) 

# Infer cell-cell communication at the signalling pathway level
cellchat <- computeCommunProbPathway(cellchat)
# Aggregate communication probabilities to compute the aggregated cell-cell communication network.
cellchat <- aggregateNet(cellchat)
# Compute the aggregated cell-cell communication network
groupSize <- as.numeric(table(cellchat@idents))
par(mfrow = c(1,2), xpd=TRUE)
## Plot major NSH class communication with other subtypes #######
## Figure5-Communication heatmap of all subtypes - strength and count ############
# 1. First check which cell types are present
cell_types <- levels(cellchat@idents)
print(cell_types)
print(paste("Number of cell types:", length(cell_types)))

# 2. Define enough colors
colors_palette <- c(
  "#223D6C", "#B53E2B", "#E7BA52", "#408444", "#431A3D",
  "#7A142C", "#5D90BA", "#91612D", "#6E568C", "#355070",
  "#588157", "#C06C84", "#8D6E63", "#4F6D7A", "#6B705C",
  "#9B4F4F", "#3A5A40", "#7B6E8D", "#8B6F47", "#4A5D6B",
  "#7D5A50", "#4E6151", "#8C5A6F", "#5B7E8A", "#6D5D4B"
)

# 3. Assign a color to each cell type (key step)
colors_dark <- setNames(colors_palette[1:length(cell_types)], cell_types)

# 4. Verify the naming
print(colors_dark)

# 5. Draw the heatmap
P1 <- netVisual_heatmap(
  cellchat, 
  color.heatmap = "YlGnBu",
  color.use = colors_dark,
  font.size = 12
)

pdf(
  "Figure5_CellChat_heatmap_num.pdf",
  width = 8,
  height = 7,
  useDingbats = FALSE
)

print(P1)

dev.off()

P2 <- netVisual_heatmap(cellchat,
                  measure = "weight",
                  color.heatmap = "YlGnBu" ,
                  color.use = colors_dark,
                  font.size = 12, 
                  font.size.title = 10)

pdf(
  "Figure5_CellChat_heatmap_wet.pdf",
  width = 8,
  height = 7,
  useDingbats = FALSE
)

print(P2)

dev.off()
## Figure5-CAF communication with other subtypes, bubble plot ############
mac_sources <- c(
  "SPP1_Mac",
  "INHBA_Mac",
  "FCN1_Mac",
  "C1QC_Mac"
)
caf_source <- c("CAF")

all_cells <- unique(cellchat@idents)

targets <- setdiff(all_cells, caf_source)

levels(cellchat@idents)

df <- subsetCommunication(cellchat)

str(df)

df.sub <- df[
  df$source %in% caf_source &
    df$target %in% targets,
]

unique(df.sub$source)
unique(df.sub$target)

df.filt <- df.sub[
  df.sub$prob > 0.09 &
    df.sub$pval < 0.01,
]
top.pathways <- names(sort(table(df.filt$pathway_name), decreasing = TRUE))[1:2]

P3 <- netVisual_bubble(
  cellchat,
  sources.use = caf_source,
  targets.use = targets,
  signaling = top.pathways
)

pdf(
  "Figure5_CellChat_CAF_other.pdf",
  width = 5,
  height = 10,
  useDingbats = FALSE
)

print(P3)

dev.off()


## Figure5_NSCC, NSCC-to-macrophage communication signals ########

NSH_sources <- c("NECC")



targets <- c("FCN1_Mac","FOLR2_Mac","PLIN2_Mac")

levels(cellchat@idents)

df <- subsetCommunication(cellchat)

str(df)

df.sub <- df[
  df$source %in% NSH_sources &
    df$target %in% targets,
]

unique(df.sub$source)
unique(df.sub$target)

df.filt <- df.sub[
  df.sub$prob > 0.007 &
    df.sub$pval < 0.05,
]

top.pathways <- names(sort(table(df.filt$pathway_name), decreasing = TRUE))[1:3]

P4 <- netVisual_bubble(
  cellchat,
  sources.use = NSH_sources,
  targets.use = targets,
  signaling = top.pathways,
  font.size = 15
)

?netVisual_bubble


pdf(
  "Figure5_CellChat_NSH_other.pdf",
  width = 5,
  height = 5,
  useDingbats = FALSE
)

print(P4)

dev.off()

## Figure5_NSCC2, macrophage-to-NSCC communication signals ########

unique(cellchat@idents)

NSH_sources <- c("FCN1_Mac","FOLR2_Mac","PLIN2_Mac")

targets <- c("NECC")

levels(cellchat@idents)

df <- subsetCommunication(cellchat)

str(df)

df.sub <- df[
  df$source %in% NSH_sources &
    df$target %in% targets,
]

unique(df.sub$source)
unique(df.sub$target)

df.filt <- df.sub[
  df.sub$prob > 0.001 &
    df.sub$pval < 0.05,
]

top.pathways <- names(sort(table(df.filt$pathway_name), decreasing = TRUE))[1:11]

top.pathways <- setdiff(top.pathways, "MHC-I")


P4 <- netVisual_bubble(
  cellchat,
  sources.use = NSH_sources,
  targets.use = targets,
  signaling = top.pathways,
  font.size = 15
)
args(netVisual_bubble)
?netVisual_bubble


pdf(
  "Figure5_CellChat_NSH_Mac.pdf",
  width = 5,
  height = 10,
  useDingbats = FALSE
)

print(P4)

dev.off()

## FigureS_Macrophage and T cell communication###########
Mac_sources <- c("INHBA_Mac","FCN1_Mac","SPP1_Mac","C1QC_Mac")

all_cells <- unique(cellchat@idents)

targets <- setdiff(all_cells, Mac_sources)

levels(cellchat@idents)

df <- subsetCommunication(cellchat)

str(df)

df.sub <- df[
  df$source %in% Mac_sources &
    df$target %in% targets,
]

unique(df.sub$source)
unique(df.sub$target)

df.filt <- df.sub[
  df.sub$prob > 0.05 &
    df.sub$pval < 0.01,
]

top.pathways <- names(sort(table(df.filt$pathway_name), decreasing = TRUE))[1:5]

P5 <- netVisual_bubble(
  cellchat,
  sources.use = Mac_sources,
  targets.use = targets,
  signaling = top.pathways,
  font.size = 15
)


pdf(
  "Figure5S_CellChat_Mac_Other.pdf",
  width = 15,
  height = 10,
  useDingbats = FALSE
)

print(P5)

dev.off()


pathways.show <- "SPP1"

P6 <- netAnalysis_contribution(cellchat, 
                         signaling = pathways.show,
                         sources.use = Mac_sources,
                         targets.use = targets
                         )

pdf("Figure5S_cellchart_SPP1_ligand_receptor_pair_sources.pdf", width = 8, height = 8)
print(P6)
dev.off()


P7 <- netVisual_aggregate(cellchat, signaling ="SPP1", layout = "chord", vertex.size = groupSize)

pdf("Figure5S_cellchart_SPP1_circle_plot.pdf", width = 8, height = 8)
print(P7)
dev.off()


##  Visualize sender and receiver subtype scores for the specified pathway 
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")

P9 <- netAnalysis_signalingRole_network(cellchat, signaling = "SPP1", width = 8, height = 2.5, font.size = 10)
pdf("Figure5S_SPP1_send_recv1.pdf", width = 4, height = 8)
print(P9)
dev.off()


P10 <- netAnalysis_signalingRole_scatter(cellchat, 
                                         signaling = c("SPP1"),
                                         font.size = 10,
                                         label.size = 4)

pdf("Figure5S_SPP1_send_recv2.pdf", width = 4, height = 8)
print(P10)
dev.off()

P11 <- netAnalysis_signalingRole_scatter(cellchat, 
                                         signaling = c("MIF"),
                                         font.size = 10,
                                         label.size = 4)

pdf("Figure5S_MIF_send_recv2.pdf", width = 4, height = 8)
print(P11)
dev.off()


## Figure5_Fluorescence spatial distance analysis #########
str(CD68_Syn_distance)
library(dplyr)
library(ggplot2)

cell_distance <- CD68_Syn_distance %>%
  group_by(`Cell ID CD68`, in_L4) %>%
  summarise(distance_um = min(`Distance (μm)`, na.rm = TRUE), .groups = "drop") %>%
  mutate(in_L4 = factor(in_L4, levels = c("TRUE", "FALSE"),
                        labels = c("L4 inner", "L4 outer")))

ggplot(cell_distance, aes(x = distance_um, colour = in_L4)) +
  stat_ecdf(linewidth = 1) +
  labs(
    x = "Distance to nearest tumor cell (μm)",
    y = "Cumulative cell fraction",
    colour = NULL
  ) +
  theme_classic()





library(dplyr)
library(ggplot2)
library(scales)

# Define distance-group labels
distance_labels <- c(
  paste0(
    seq(0, 90, by = 10),
    "–",
    seq(10, 100, by = 10)
  ),
  ">100"
)

# Assign cells to distance groups
cell_distance <- CD68_Syn_distance %>%
  filter(!is.na(`Distance (μm)`)) %>%
  mutate(
    distance_group = cut(
      `Distance (μm)`,
      breaks = c(seq(0, 100, by = 10), Inf),
      labels = distance_labels,
      include.lowest = TRUE,
      right = TRUE
    )
  )

# Calculate cell counts and percentages
distance_summary <- cell_distance %>%
  count(
    distance_group,
    name = "cell_number",
    .drop = FALSE
  ) %>%
  mutate(
    percentage = cell_number / sum(cell_number),
    label = if_else(
      cell_number > 0,
      paste0(
        "n = ", cell_number,
        "\n",
        percent(percentage, accuracy = 0.1)
      ),
      ""
    )
  )

distance_summary

# Define colors from short to long distances
distance_colors <- colorRampPalette(
  c(
    "#B2182B",
    "#EF8A62",
    "#FDDBC7",
    "#D1E5F0",
    "#67A9CF",
    "#2166AC"
  )
)(length(distance_labels))

names(distance_colors) <- distance_labels

# Plot
ggplot(
  distance_summary,
  aes(
    x = distance_group,
    y = percentage,
    fill = distance_group
  )
) +
  geom_col(
    width = 0.72,
    colour = "black",
    linewidth = 0.4
  ) +
  geom_text(
    aes(label = label),
    vjust = -0.35,
    size = 3.2,
    lineheight = 0.9
  ) +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0.18))
  ) +
  scale_fill_manual(
    values = distance_colors,
    drop = FALSE
  ) +
  labs(
    x = "Distance to Tumor Cells (μm)",
    y = "Proportion of Macrophages",
    title = "Distribution of Macrophages by Distance to Tumor Cells"
  ) +
  coord_cartesian(clip = "off") +
  theme_classic(base_size = 13) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(
      size = 10,
      angle = 45,
      hjust = 1,
      colour = "black"
    ),
    axis.text.y = element_text(
      size = 11,
      colour = "black"
    ),
    axis.title = element_text(
      size = 13,
      face = "bold"
    ),
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 14
    ),
    plot.margin = margin(
      t = 15,
      r = 10,
      b = 10,
      l = 10
    )
  )


## Figure5_Subtype functional difference analysis GSEA#############
# ============================================================
# PLIN2_Mac vs Others - GSEA Analysis
# ============================================================

library(clusterProfiler)
library(ggplot2)
library(ggrepel)
library(dplyr)
library(patchwork)

# ============================================================
# 1. Read the GMT file
# ============================================================

gmt_path <- "F:/Station1/Project7_TRPV1_finished/OA_Bulk/Sing1"

# Get all GMT files
gmt_files <- list.files(
  path = gmt_path,
  pattern = "\\.gmt$",
  full.names = TRUE
)

print(paste("Found", length(gmt_files), "GMT files"))

# Read all GMT files
gmt_list <- lapply(gmt_files, function(gmt_file) {
  
  # read GMT file
  lines <- readLines(gmt_file)
  
  # parse each line
  term2gene <- do.call(rbind, lapply(lines, function(line) {
    fields <- strsplit(line, "\t")[[1]]
    term_name <- fields[1]
    genes <- fields[-(1:2)]  # skip the term name and description
    
    data.frame(
      term = term_name,
      gene = genes,
      stringsAsFactors = FALSE
    )
  }))
  
  return(term2gene)
})

# Use the file names as list names
names(gmt_list) <- basename(gmt_files)

print("GMT files read")
print(names(gmt_list))


# ============================================================
# 2. Extract the differential expression data
# ============================================================

# Extract differential expression results from the pancreas_sub object
deg_data <- pancreas_sub@tools$DEtest_custom$AllMarkers_wilcox

# Inspect the data structure
head(deg_data)

# If there are too few data, you may need to lower the threshold and rerun the differential analysis
print(paste("Number of differentially expressed genes:", nrow(deg_data)))


# ============================================================
# 3. Build the GSEA ranked list
# Use avg_log2FC as the ranking metric (like DESeq2's stat)
# ============================================================

# Method 1: use log2FC
geneList <- deg_data$avg_log2FC
names(geneList) <- deg_data$gene

# Method 2: if p-values are available, build a more complex ranking metric
# DESeq2-like stat = log2FC / lfcSE
# Or use -log10(p_val) * sign(log2FC)
if ("p_val" %in% colnames(deg_data)) {
  # build stat-like metrics
  stat_metric <- -log10(deg_data$p_val + 1e-300) * sign(deg_data$avg_log2FC)
  geneList_stat <- stat_metric
  names(geneList_stat) <- deg_data$gene
  
  # remove NA and duplicates
  geneList_stat <- geneList_stat[!is.na(geneList_stat)]
  geneList_stat <- geneList_stat[!duplicated(names(geneList_stat))]
  geneList_stat <- sort(geneList_stat, decreasing = TRUE)
  
  print("Ranking by the enhanced stat metric")
  geneList <- geneList_stat
} else {
  # remove NA and duplicates
  geneList <- geneList[!is.na(geneList)]
  geneList <- geneList[!duplicated(names(geneList))]
  geneList <- sort(geneList, decreasing = TRUE)
  
  print("Ranking by log2FC")
}

# Inspect the ranked list
print("Top 10 upregulated genes:")
head(geneList, 10)

print("Top 10 downregulated genes:")
tail(geneList, 10)


# ============================================================
# 4. Run GSEA
# ============================================================

set.seed(123)

gsea_all <- lapply(
  names(gmt_list),
  function(gmt_name) {
    
    cat("Analyzing:", gmt_name, "\n")
    
    gene_set <- gmt_list[[gmt_name]]
    
    result <- tryCatch({
      GSEA(
        geneList = geneList,
        TERM2GENE = gene_set[, c("term", "gene")],
        minGSSize = 5,
        maxGSSize = 500,
        pvalueCutoff = 1,
        verbose = FALSE
      )
    }, error = function(e) {
      cat("  Error:", conditionMessage(e), "\n")
      return(NULL)
    })
    
    return(result)
  }
)

names(gsea_all) <- names(gmt_list)

# Remove empty results
gsea_all <- gsea_all[!sapply(gsea_all, is.null)]

print(paste("Successfully analyzed", length(gsea_all), "GMT files"))


# ============================================================
# 5. Summarize the GSEA results
# ============================================================

gsea_result_all <- do.call(
  rbind,
  lapply(
    names(gsea_all),
    function(x) {
      
      tmp <- as.data.frame(gsea_all[[x]])
      
      if (nrow(tmp) > 0) {
        tmp$GMT <- x
      }
      
      return(tmp)
    }
  )
)

rownames(gsea_result_all) <- NULL


# ============================================================
# 6. Tidy up and save the results
# ============================================================

gsea_summary <- gsea_result_all[
  ,
  c(
    "GMT",
    "ID",
    "Description",
    "setSize",
    "enrichmentScore",
    "NES",
    "pvalue",
    "p.adjust",
    "qvalue"
  )
]

# Sort by p.adjust
gsea_summary <- gsea_summary %>%
  arrange(p.adjust)

# Save results
write.csv(gsea_summary, file = "PLIN2_Mac_gsea_summary.csv", row.names = FALSE)

print("GSEA analysis complete; results saved to PLIN2_Mac_gsea_summary.csv")

# Inspect significantly enriched pathways
sig_pathways <- gsea_summary[gsea_summary$p.adjust < 0.05, ]
print(paste("Number of significantly enriched pathways:", nrow(sig_pathways)))
head(sig_pathways, 20)


# ============================================================
# 7. Custom GSEA plotting function - SCP style
# ============================================================

# Helper: extract GSEA plotting data
gsInfo_custom <- function(gsea_obj, gene_set_id) {
  # get gene set info
  gene_set_data <- gsea_obj@result[gsea_obj@result$ID == gene_set_id, ]
  
  # get the ranked gene list
  gene_list <- gsea_obj@geneList
  
  # core enriched genes
  core_genes <- unlist(strsplit(gene_set_data$core_enrichment, "/"))
  
  # compute running score
  rank_metric <- gene_list
  hits <- names(rank_metric) %in% core_genes
  
  # compute cumulative ES
  es_score <- numeric(length(rank_metric))
  N <- length(rank_metric)
  Nh <- sum(hits)
  
  hit_indicator <- as.numeric(hits)
  no_hit_indicator <- 1 - hit_indicator
  
  sum_hit_scores <- sum(abs(rank_metric[hits]))
  
  for (i in seq_along(rank_metric)) {
    if (hits[i]) {
      es_score[i] <- abs(rank_metric[i]) / sum_hit_scores
    } else {
      es_score[i] <- -1 / (N - Nh)
    }
  }
  
  running_score <- cumsum(es_score)
  
  # build data frame
  df <- data.frame(
    x = seq_along(rank_metric),
    geneList = rank_metric,
    runningScore = running_score,
    position = as.numeric(hits),
    GeneName = names(rank_metric),
    Description = gene_set_data$Description,
    NES = gene_set_data$NES,
    pvalue = gene_set_data$pvalue,
    p.adjust = gene_set_data$p.adjust,
    CoreGene = gene_set_data$core_enrichment
  )
  
  return(df)
}


# Main plotting function
plot_GSEA_custom <- function(
    gsea_result,
    gene_set_id,
    line_color = "#6BB82D",
    line_width = 1.5,
    line_alpha = 1,
    n_coregene = 10,
    sample_coregene = FALSE,
    features_label = NULL,
    label.size = 4,
    label.fg = "black",
    label.bg = "white",
    label.bg.r = 0.1,
    character_width = 50
) {
  
  # Extract data
  gsdata <- gsInfo_custom(gsea_result, gene_set_id)
  
  # get summary statistics
  stat <- gsea_result@result[gsea_result@result$ID == gene_set_id, ]
  
  # Significance markers
  p.sig <- case_when(
    stat$p.adjust > 0.05 ~ "ns  ",
    stat$p.adjust <= 0.05 & stat$p.adjust > 0.01 ~ "*   ",
    stat$p.adjust <= 0.01 & stat$p.adjust > 0.001 ~ "**  ",
    stat$p.adjust <= 0.001 & stat$p.adjust > 1e-04 ~ "*** ",
    stat$p.adjust <= 1e-04 ~ "****"
  )
  
  # format description
  description_wrapped <- strwrap(stat$Description, width = character_width)
  description_wrapped <- paste(description_wrapped, collapse = "\n")
  
  subtitle_text <- paste0(
    "(NES=", round(stat$NES, 3),
    ", p.adjust=", format(stat$p.adjust, digits = 3, scientific = TRUE),
    ", ", p.sig, ")"
  )
  
  # ============================================================
  # Figure 1: Enrichment Score curve
  # ============================================================
  
  # background shading
  bg_dat <- data.frame(
    xmin = -Inf, xmax = Inf,
    ymin = c(0, -Inf),
    ymax = c(Inf, 0),
    fill = c(alpha("#C40003", 0.2), alpha("#1D008F", 0.2))
  )
  
  p1 <- ggplot(gsdata, aes(x = x)) +
    geom_rect(
      data = bg_dat,
      aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = I(fill)),
      inherit.aes = FALSE
    ) +
    geom_hline(yintercept = 0, linetype = 1, color = "grey40") +
    geom_line(aes(y = runningScore),
              color = line_color,
              linewidth = line_width,
              alpha = line_alpha) +
    annotate(
      geom = "segment",
      x = 0,
      xend = gsdata$x[which.max(abs(gsdata$runningScore))],
      y = gsdata$runningScore[which.max(abs(gsdata$runningScore))],
      yend = gsdata$runningScore[which.max(abs(gsdata$runningScore))],
      linetype = 2
    ) +
    annotate(
      geom = "segment",
      x = gsdata$x[which.max(abs(gsdata$runningScore))],
      xend = gsdata$x[which.max(abs(gsdata$runningScore))],
      y = 0,
      yend = gsdata$runningScore[which.max(abs(gsdata$runningScore))],
      linetype = 2
    ) +
    annotate(
      geom = "point",
      x = gsdata$x[which.max(abs(gsdata$runningScore))],
      y = gsdata$runningScore[which.max(abs(gsdata$runningScore))],
      fill = ifelse(stat$NES < 0, "#5E34F5", "#F52323"),
      color = "black",
      size = 2.5,
      shape = ifelse(stat$NES < 0, 25, 24)
    ) +
    ylab("Enrichment Score") +
    ggtitle(description_wrapped, subtitle = subtitle_text) +
    theme_classic(base_size = 12) +
    theme(
      panel.grid.major = element_line(colour = "grey90", linetype = 2),
      panel.grid.minor = element_line(colour = "grey90", linetype = 2),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.line = element_blank(),
      axis.title.x = element_blank(),
      panel.border = element_rect(color = "black", fill = "transparent", linewidth = 1),
      plot.margin = margin(t = 0.2, r = 0.2, b = 0, l = 0.2, unit = "cm"),
      plot.subtitle = element_text(face = "italic")
    ) +
    scale_x_continuous(expand = c(0.01, 0))
  
  # Add core gene labels
  if ((is.numeric(n_coregene) && n_coregene > 1) || length(features_label) > 0) {
    if (length(features_label) == 0) {
      features_label_tmp <- unlist(strsplit(gsdata$CoreGene[1], "/"))
      n_coregene <- min(n_coregene, length(features_label_tmp))
      
      if (isTRUE(sample_coregene)) {
        features_label_tmp <- sample(features_label_tmp, n_coregene, replace = FALSE)
      } else {
        features_label_tmp <- gsdata$GeneName[gsdata$GeneName %in% features_label_tmp][1:n_coregene]
      }
    } else {
      features_label_tmp <- features_label
    }
    
    df_gene <- gsdata[gsdata$position == 1 & gsdata$GeneName %in% features_label_tmp, , drop = FALSE]
    
    if (nrow(df_gene) > 0) {
      x_nudge <- diff(range(gsdata$x)) * 0.05
      y_nudge <- diff(range(gsdata$runningScore)) * 0.05
      
      p1 <- p1 +
        geom_point(data = df_gene, aes(y = runningScore), color = "black") +
        geom_text_repel(
          data = df_gene,
          aes(y = runningScore, label = GeneName),
          min.segment.length = 0,
          max.overlaps = 100,
          segment.colour = "grey40",
          color = label.fg,
          bg.color = label.bg,
          bg.r = label.bg.r,
          size = label.size,
          nudge_x = ifelse(df_gene$runningScore >= 0, x_nudge, -x_nudge),
          nudge_y = ifelse(df_gene$runningScore > 0, -y_nudge, y_nudge)
        )
    }
  }
  
  # ============================================================
  # Figure 2: gene position markers
  # ============================================================
  
  p2 <- ggplot(gsdata, aes(x = x)) +
    geom_linerange(
      aes(ymin = 0, ymax = position),
      color = line_color,
      alpha = line_alpha
    ) +
    xlab(NULL) +
    ylab(NULL) +
    theme_classic(base_size = 12) +
    theme(
      legend.position = "none",
      plot.margin = margin(t = -0.1, b = 0, r = 0.2, l = 0.2, unit = "cm"),
      panel.border = element_rect(color = "black", fill = "transparent", linewidth = 1),
      axis.line.y = element_blank(),
      axis.line.x = element_blank(),
      axis.ticks = element_blank(),
      axis.text = element_blank()
    ) +
    scale_x_continuous(expand = c(0.01, 0)) +
    scale_y_continuous(expand = c(0, 0))
  
  # ============================================================
  # Figure 3: Ranked List Metric
  # ============================================================
  
  df2 <- gsdata
  df2$y <- gsdata$geneList
  min_y <- df2$y[which.min(abs(df2$y))]
  corss_x <- median(df2$x[df2$y == min_y])
  
  p3 <- ggplot(df2, aes(x = x)) +
    geom_segment(aes(x = x, xend = x, y = y, yend = 0), color = "grey30")
  
  if (max(df2$y) > 0) {
    p3 <- p3 + annotate(
      geom = "text",
      x = 0, y = Inf,
      vjust = 1.3, hjust = 0,
      color = "#C81A1F",
      size = 4,
      label = " Positively correlated"
    )
  }
  
  if (min(df2$y) < 0) {
    p3 <- p3 + annotate(
      geom = "text",
      x = Inf, y = -Inf,
      vjust = -0.3, hjust = 1,
      color = "#3C298C",
      size = 4,
      label = "Negtively correlated "
    )
  }
  
  if (max(df2$y) > 0 && min(df2$y) < 0) {
    p3 <- p3 +
      geom_vline(xintercept = corss_x, linetype = 2, color = "black") +
      annotate(
        geom = "text",
        y = 0, x = corss_x,
        vjust = -0.3,
        size = 4,
        label = paste0("Zero cross at ", corss_x)
      )
  }
  
  p3 <- p3 +
    ylab("Ranked List Metric") +
    xlab("Rank in Ordered Dataset") +
    theme_classic(base_size = 12) +
    theme(
      plot.margin = margin(t = -0.1, r = 0.2, b = 0.2, l = 0.2, unit = "cm"),
      axis.line = element_blank(),
      panel.border = element_rect(color = "black", fill = "transparent", linewidth = 1),
      panel.grid.major = element_line(colour = "grey90", linetype = 2)
    ) +
    scale_x_continuous(expand = c(0.01, 0))
  
  # ============================================================
  # Combine figures
  # ============================================================
  
  combined_plot <- p1 / p2 / p3 + plot_layout(heights = c(1.5, 0.5, 1))
  
  return(combined_plot)
}


# ============================================================
# 9. Batch-plot the Top N significant pathways
# ============================================================

# Plot the top 5 significant pathways
n_plots <- min(6, nrow(sig_pathways))

if (n_plots > 0) {
  
  for (i in 1:n_plots) {
    
    pathway_info <- sig_pathways[i, ]
    gmt_name <- pathway_info$GMT
    pathway_id <- pathway_info$ID
    
    cat("\nPlotting pathway", i, ":", pathway_id, "\n")
    
    gsea_obj <- gsea_all[[gmt_name]]
    
    GSEAPlot <- plot_GSEA_custom(
      gsea_result = gsea_obj,
      gene_set_id = pathway_id,
      line_color = "#6BB82D",
      line_width = 1.5,
      n_coregene = 10
    )
    
    output_filename <- paste0("GSEA_Top", i, "_", gsub("[^A-Za-z0-9_]", "_", pathway_id), ".pdf")
    ggsave(
      output_filename,
      plot = GSEAPlot,
      width = 4,
      height = 6,
      dpi = 300
    )
    
    cat("Figure saved\n")
  }
}

print("\nAll analyses complete!")
# Figure6 #########
##  Figure6B Umap#########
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

Idents(subtype_new_combined) <- "subtype_merged"


plot1 <- DimPlot(
  subtype_new_combined,
  reduction = "umap",
  label = F,cols =colors_dark 
)

# Save the UMAP without legend as TIFF
plot1_no_legend <- plot1 + NoLegend()
ggsave(plot1_no_legend, filename = "Figure6B_UMAP.tiff", 
       width = 6, height = 5, dpi = 800, compression = "lzw")

library(cowplot)  # needed to extract the legend

# Extract the legend and save it as PDF
legend <- get_legend(plot1)
ggsave(legend, filename = "Figure6B_legend.pdf", 
       width = 2, height = 2.5)

#T cell annotation##########
all_celltype$new_celltype
T_cell <- subset(all_celltype, subset = new_celltype == "T_cell")


meta.data <- T_cell@meta.data

# Drop all columns starting with RNA_snn_res
meta.data <- meta.data[, !grepl("^RNA_snn_res", colnames(meta.data))]

T_cell@meta.data <- meta.data

meta.data <- T_cell@meta.data

VlnPlot(T_cell, features = c("nFeature_RNA", "nCount_RNA", "percent.mt","percent.HB"),pt.size = 0, ncol = 3)

# Step 1: data normalization
T_cell <- NormalizeData(T_cell, normalization.method = "LogNormalize", scale.factor = 10000)
print("Data normalization complete")

# Step 2: select highly variable features, excluding the specified genes
# First find all highly variable genes
T_cell <- FindVariableFeatures(T_cell, selection.method = "vst", nfeatures = 2000)
print("Initial highly variable gene selection complete")

# Get the current highly variable genes
var_genes <- VariableFeatures(T_cell)
print(paste("Number of initially selected highly variable genes:", length(var_genes)))
print(var_genes)
# Prepare the list of genes to remove
Gene_Delet <- unlist(Gene_Delet)
Gene_Delet <- Gene_Delet[!is.na(Gene_Delet)]
Gene_Delet <- unique(Gene_Delet)


IG_genes <- rownames(T_cell)[grepl("^IG[HLKMVJ]", rownames(T_cell), ignore.case = TRUE)]


# Match all TCR genes with a regex pattern

# Usage example
# Assume the gene names of your single-cell data are in the gene_names vector
gene_names <- rownames(T_cell@assays$RNA)

# Identify all TCR genes
Tcr_genes <- identify_tcr_genes(gene_names)


all_genes_to_remove <- c(IG_genes,Tcr_genes,Gene_Delet)

print(paste("Total number of genes to exclude from the highly variable genes:", length(all_genes_to_remove)))


# Remove unwanted genes from the highly variable genes
current_var_genes <- VariableFeatures(T_cell)
clean_var_genes <- setdiff(current_var_genes, all_genes_to_remove)
print(paste("Number of highly variable genes after removing blacklisted genes:", length(clean_var_genes)))

# Set the cleaned highly variable genes back in the Seurat object
VariableFeatures(T_cell) <- clean_var_genes
print(paste("Number of highly variable genes used:", length(VariableFeatures(T_cell))))

### Equivalent to T_cell@assays$RNA@var.features
top10 <- head(VariableFeatures(T_cell))
### Plot with VariableFeaturePlot
plot1 <- VariableFeaturePlot(T_cell)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot2
# Step 3: scale the data
# Also regress out counts, mitochondrial content and cell cycle
T_cell <- ScaleData(T_cell, vars.to.regress = c("S.Score", "G2M.Score", "percent.mt", "nCount_RNA"))

print("Data scaling complete")

# Step 4: run PCA
T_cell <- RunPCA(T_cell, features = VariableFeatures(object = T_cell))
print("PCA complete")
DimPlot(T_cell, reduction = "pca")
### Choose a suitable number of PCA dimensions
##Inspect genes across different dimensions
VizDimLoadings(object = T_cell)

## Method 1
ElbowPlot(T_cell)
## Method 2
# Load the required packages
library(findPC)

# Assume scRNA is your Seurat object

# Extract PCA standard deviations (stdev) in descending order
stdev_sorted <- sort(T_cell@reductions$pca@stdev, decreasing = TRUE)

# Inspect the standard deviations after sorting
print(stdev_sorted)

# Use findPC to determine the optimal number of PCs
# Note: number should be a range or a vector of values, not a single value
# Below we inspect the first 50 PCs

result <- findPC(
  sdev = stdev_sorted, # standard deviations already sorted in descending order
  number = 50,       # examine the first 1 to 50 PCs
  method = "all",      # evaluate all available methods; default is "perpendicular line"
  figure = TRUE        # draw the result figure
)

# Print the findPC results
print(result)

## Method 3

library(PCAtools)
elbow <- findElbowPoint(stdev_sorted)

## Method 4
DimHeatmap(T_cell, dims = 1:12, cells = 500, balanced = TRUE)

unique(meta.data$orig.ident)
# Step 5: run Harmony for batch correction
dims_use <- 1:16
unique(T_cell$orig.ident)
group_by_vars <- "orig.ident"  # change this variable as needed
T_cell <- RunHarmony(T_cell, reduction = "pca",
                     group.by.vars = group_by_vars,
                     reduction.save = "harmony",
                     dims.use = dims_use)
print("Harmony batch correction complete")


# Step 6: build the neighbor graph
T_cell <- FindNeighbors(T_cell,reduction = "harmony", dims = dims_use)
print("Neighbor graph construction complete")

# Step 7: run clustering at different resolutions
resolution_seq <- seq(0,0.8, 0.1)
for (res in resolution_seq) {
  T_cell <- FindClusters(T_cell,resolution = res)
  print(paste("Clustering at resolution", res, "completed"))
}

# Step 8: run UMAP for dimensionality reduction
T_cell <- RunUMAP(T_cell, reduction = "harmony", dims = dims_use, reduction.name = "umap")
print("UMAP dimensionality reduction complete")
DimPlot(T_cell)

Idents(T_cell) <- "RNA_snn_res.0.2"
T_cell$RNA_snn_res.0.3

DotPlot(T_cell,features = "CLEC10A")
DimPlot(T_cell,label = T)

FeaturePlot(T_cell,features = "CD8A")

table(T_cell$RNA_snn_res.0.7)
library(clustree)



FindClusterMarkersParallel(
  T_cell,
  output_prefix = "T_cells_",
  output_dir = "Findmarker",
  workers = 50,
  resolution_columns = paste0("RNA_snn_res.", seq(0.1, 0.8, by = 0.1))
)

metadata <- T_cell@meta.data
colnames(T_cell@meta.data)
saveRDS(T_cell, file = "T_cell.rds")

gen <- c("CD4","CD8A","FOXP3","CCR8","KLRK1","CD27","IKZF3")

DotPlot(T_cell,features = nive)
DotPlot(T_cell,features = "FCGR3A")
DotPlot(T_cell,features = "KLRC1")
DotPlot(T_cell,features = "STMN1")


Idents(T_cell)
table(T_cell$RNA_snn_res.0.2)
clustree(T_cell)
nive <- c("TCF7", "CD27", "CD28","IL7R")

## Subtype 0 CD8
## Subtype 1 Treg CD4
## Subtype 6 NK/T
## Subtype 2 Naive CD4
## Subtype 3 Naive CD4

table(T_cell$orig.ident)

T_subset <- subset(T_cell,subset = !orig.ident=="xumeijin")

DimPlot(T_subset,label = T)
DotPlot(T_subset,features = nive)

# > table(T_cell$orig.ident)
# 
# lichunsheng  linjiufeng    linzhili    xumeijin   yanchazhi     zhangyu 
# 1374         285          78        2280         133          82 
### Remove lymph node metastases before T cell analysis ######

table(T_subset$orig.ident)

# > table(T_subset$orig.ident)
# 
# lichunsheng  linjiufeng    linzhili    xumeijin   yanchazhi     zhangyu 
# 1374         285          78        2280         133          82 

T_subset <- subset(T_subset,subset = !orig.ident=="xumeijin")

unique(T_subset$orig.ident)

DimPlot(T_subset,label = T)

meta.data <- T_subset@meta.data

# Drop all columns starting with RNA_snn_res
meta.data <- meta.data[, !grepl("^RNA_snn_res", colnames(meta.data))]

T_subset@meta.data <- meta.data

meta.data <- T_subset@meta.data

DimPlot(T_subset)

VlnPlot(T_subset, features = c("nFeature_RNA", "nCount_RNA", "percent.mt","percent.HB"),pt.size = 0, ncol = 3)

# Step 1: data normalization
T_subset <- NormalizeData(T_subset, normalization.method = "LogNormalize", scale.factor = 10000)
print("Data normalization complete")

# Step 2: select highly variable features, excluding the specified genes
# First find all highly variable genes
T_subset <- FindVariableFeatures(T_subset, selection.method = "vst", nfeatures = 2000)
print("Initial highly variable gene selection complete")

# Get the current highly variable genes
var_genes <- VariableFeatures(T_subset)
print(paste("Number of initially selected highly variable genes:", length(var_genes)))
print(var_genes)
# Prepare the list of genes to remove
Gene_Delet <- unlist(Gene_Delet)
Gene_Delet <- Gene_Delet[!is.na(Gene_Delet)]
Gene_Delet <- unique(Gene_Delet)


IG_genes <- rownames(T_subset)[grepl("^IG[HLKMVJ]", rownames(T_subset), ignore.case = TRUE)]


# Match all TCR genes with a regex pattern

# Usage example
# Assume the gene names of your single-cell data are in the gene_names vector
gene_names <- rownames(T_subset@assays$RNA)

# Identify all TCR genes
Tcr_genes <- identify_tcr_genes(gene_names)


all_genes_to_remove <- c(IG_genes,Tcr_genes,Gene_Delet)

print(paste("Total number of genes to exclude from the highly variable genes:", length(all_genes_to_remove)))


# Remove unwanted genes from the highly variable genes
current_var_genes <- VariableFeatures(T_subset)
clean_var_genes <- setdiff(current_var_genes, all_genes_to_remove)
print(paste("Number of highly variable genes after removing blacklisted genes:", length(clean_var_genes)))

# Set the cleaned highly variable genes back in the Seurat object
VariableFeatures(T_subset) <- clean_var_genes
print(paste("Number of highly variable genes used:", length(VariableFeatures(T_subset))))

### Equivalent to T_subset@assays$RNA@var.features
top10 <- head(VariableFeatures(T_subset))
### Plot with VariableFeaturePlot
plot1 <- VariableFeaturePlot(T_subset)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot2
# Step 3: scale the data
# Also regress out counts, mitochondrial content and cell cycle
T_subset <- ScaleData(T_subset, vars.to.regress = c("S.Score", "G2M.Score", "percent.mt", "nCount_RNA"))

print("Data scaling complete")

# Step 4: run PCA
T_subset <- RunPCA(T_subset, features = VariableFeatures(object = T_subset))
print("PCA complete")
DimPlot(T_subset, reduction = "pca")
### Choose a suitable number of PCA dimensions
##Inspect genes across different dimensions
VizDimLoadings(object = T_subset)

## Method 1
ElbowPlot(T_subset)
## Method 2
# Load the required packages
library(findPC)

# Assume scRNA is your Seurat object

# Extract PCA standard deviations (stdev) in descending order
stdev_sorted <- sort(T_subset@reductions$pca@stdev, decreasing = TRUE)

# Inspect the standard deviations after sorting
print(stdev_sorted)

# Use findPC to determine the optimal number of PCs
# Note: number should be a range or a vector of values, not a single value
# Below we inspect the first 50 PCs

result <- findPC(
  sdev = stdev_sorted, # standard deviations already sorted in descending order
  number = 50,       # examine the first 1 to 50 PCs
  method = "all",      # evaluate all available methods; default is "perpendicular line"
  figure = TRUE        # draw the result figure
)

# Print the findPC results
print(result)

## Method 3

library(PCAtools)
elbow <- findElbowPoint(stdev_sorted)

## Method 4
DimHeatmap(T_subset, dims = 1:12, cells = 500, balanced = TRUE)

unique(meta.data$orig.ident)
# Step 5: run Harmony for batch correction
dims_use <- 1:8
unique(T_subset$orig.ident)
group_by_vars <- "orig.ident"  # change this variable as needed
T_subset <- RunHarmony(T_subset, reduction = "pca",
                       group.by.vars = group_by_vars,
                       reduction.save = "harmony",
                       dims.use = dims_use)
print("Harmony batch correction complete")


# Step 6: build the neighbor graph
T_subset <- FindNeighbors(T_subset,reduction = "harmony", dims = dims_use)
print("Neighbor graph construction complete")

# Step 7: run clustering at different resolutions
resolution_seq <- seq(0,0.8, 0.1)
for (res in resolution_seq) {
  T_subset <- FindClusters(T_subset,resolution = res)
  print(paste("Clustering at resolution", res, "completed"))
}

# Step 8: run UMAP for dimensionality reduction
T_subset <- RunUMAP(T_subset, reduction = "harmony", dims = dims_use, reduction.name = "umap")
print("UMAP dimensionality reduction complete")
DimPlot(T_subset)

Idents(T_subset) <- "RNA_snn_res.0.2"
T_subset$RNA_snn_res.0.3

DotPlot(T_subset,features = "CLEC10A")
DimPlot(T_subset,label = T)

FeaturePlot(T_subset,features = "CD8A")

table(T_subset$RNA_snn_res.0.7)
library(clustree)



FindClusterMarkersParallel(
  T_subset,
  output_prefix = "T_subsets_",
  output_dir = "Findmarker",
  workers = 50,
  resolution_columns = paste0("RNA_snn_res.", seq(0.1, 0.8, by = 0.1))
)

metadata <- T_subset@meta.data
colnames(T_subset@meta.data)
saveRDS(T_subset, file = "T_subset.rds")

gen <- c("CD4","CD8A","FOXP3","CCR7","KLRK1","CD28","LEF1","IL7R","SELL","TCF7")
clustree(T_subset)
DotPlot(T_subset,features = efft)
DotPlot(T_subset,features = "GZMB")
DotPlot(T_subset,features = "")
DotPlot(T_subset,features = "LAIR2")
degs <- FindAllMarkers(T_subset, logfc.threshold = 0.15,
                       test.use = "roc", 
                       return.thresh = 0.25, 
                       min.pct = 0.1, only.pos = T) 
write.csv(degs,file = "T_subset.csv")
Idents(T_subset)
table(T_subset$RNA_snn_res.0.2)
clustree(T_subset)
nive <- c("TCF7", "CD27", "CD28","IL7R","CCR7","SELL")
efft <- c("GZMB",'NKG7',"GZMK")
# Subtype 0 IL7R naive T
# Subtype 1 GNLY cytotoxic T 
# Subtype 2 IFNG cytotoxic T 
# Subtype 3 CX3CR1 cytotoxic T 
# Subtype 4 THEMIS Tm
# Subtype 5 FOXP3 Treg
Idents(T_subset) <- "RNA_snn_res.0.2"
DimPlot(T_subset,label = T)
T_subset$RNA_snn_res.0.1

T_subset <- RenameIdents(T_subset,
                        "0"="IL7R Naive T",
                        "1"="GNLY Cytotoxic T",
                        "2"="IFNG Cytotoxic T",
                        "3"="CX3CR1 Cytotoxic T",
                        "4"="THEMIS Tm",
                        "5"="FOXP3 Treg")

DimPlot(T_subset)
T_subset$subtype <- Idents(T_subset)
saveRDS(T_subset,file = "T_subset_new.rds")

unique(T_subset_new$RNA_snn_res.0.2)

### Merged CD8 T cell subtype analysis ######
CD8_NECC <- subset(
  T_subset_new,
  subset = RNA_snn_res.0.2 != 5
)

DimPlot(CD8_NECC)

CD8_NECC$subtype <- "NECC"

unique(CD8_NECC$sampleid)

metadata <- CD8_37985817@meta.data

table(CD8_37985817$subtype)

# Add a subtype column to the CD8_NECC data frame
# Assume sampleid already exists in CD8_NECC
# If CD8_NECC is a Seurat object, try this approach
# Extract metadata from the Seurat object
metadata <- CD8_NECC@meta.data

# Check the sampleid column
head(metadata$sampleid)
unique(metadata$sampleid)

# Create a new subtype column
metadata$subtype <- metadata$sampleid

# Add the updated metadata back to the Seurat object
CD8_NECC@meta.data <- metadata

# Verify
table(CD8_NECC$subtype, useNA = "always")

unique(CD8_37985817$subtype)

CD8_CC <- subset(
  CD8_37985817,
  subset = subtype %in% c(
    "CC01","CC02","CC03","CC04","CC05","CC06","CC07",
    "CC08","CC09","CC10","CC11","CC12","CC13","CC14"
  )
)
unique(CD8_CC$subtype)



CD8_combined <- merge(CD8_NECC, y = CD8_CC, 
                      add.cell.ids = c("NECC", "NG"), 
                      project = "CD8_Combined")

table(CD8_combined$subtype)

# Extract metadata
meta <- CD8_combined@meta.data

# Create a new group column based on subtype
meta$group <- ifelse(grepl("^CC", meta$subtype), "CSCC","NECC")

unique(meta$group)

# Write back to the Seurat object
CD8_combined@meta.data <- meta

# Check the results
table(CD8_combined$group)


CD8_combined <- JoinLayers(CD8_combined)


meta.data <- CD8_combined@meta.data

colnames(CD8_combined@meta.data)

# Drop all columns starting with RNA_snn_res
meta.data <- meta.data[, !grepl("^RNA_snn_res", colnames(meta.data))]

CD8_combined@meta.data <- meta.data

meta.data <- CD8_combined@meta.data

colnames(meta.data)

meta.data <- meta.data[, c(
  "orig.ident",
  "nCount_RNA",
  "nFeature_RNA",
  "group",
  "subtype"
)]

CD8_combined@meta.data <- meta.data


CD8_combined[["percent.mt"]] <- PercentageFeatureSet(CD8_combined, pattern = "^MT-")

colnames(CD8_combined@meta.data)

cc.genes
CaseMatch(c(cc.genes$s.genes,cc.genes$g2m.genes),VariableFeatures(CD8_combined))
### Cell cycle scoring
g2m_genes = cc.genes$g2m.genes
g2m_genes = CaseMatch(search = g2m_genes, match = rownames(CD8_combined))
s_genes = cc.genes$s.genes
s_genes = CaseMatch(search = s_genes, match = rownames(CD8_combined))

CD8_combined <- CellCycleScoring(object=CD8_combined,  g2m.features=g2m_genes,  s.features=s_genes)

VlnPlot(CD8_combined, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),pt.size = 0, ncol = 3)










naive <- c("TCF7", "CD27", "CD28","CCR7", "SELL", "IL7R")

exced <- c("ITGAE", "LAG3","PDCD1")

FeaturePlot(CD8_combined,features = naive)

DimPlot(CD8_combined)

# Check the results
table(CD8_combined$group)

DimPlot(CD8_combined,split.by = "group")

saveRDS(CD8_combined,file = "CD8_combined.rds")


unique(CD8_combined$subtype)


# Step 1: data normalization
CD8_combined <- NormalizeData(CD8_combined, normalization.method = "LogNormalize", scale.factor = 10000)
print("Data normalization complete")

# Step 2: select highly variable features, excluding the specified genes
# First find all highly variable genes
CD8_combined <- FindVariableFeatures(CD8_combined, selection.method = "vst", nfeatures = 2000)
print("Initial highly variable gene selection complete")

# Get the current highly variable genes
var_genes <- VariableFeatures(CD8_combined)
print(paste("Number of initially selected highly variable genes:", length(var_genes)))
print(var_genes)
# Prepare the list of genes to remove
Gene_Delet <- unlist(Gene_Delet)
Gene_Delet <- Gene_Delet[!is.na(Gene_Delet)]
Gene_Delet <- unique(Gene_Delet)


IG_genes <- rownames(CD8_combined)[grepl("^IG[HLKMVJ]", rownames(CD8_combined), ignore.case = TRUE)]


# Usage example
# Assume the gene names of your single-cell data are in the gene_names vector
gene_names <- rownames(CD8_combined@assays$RNA)

all_genes_to_remove <- c(IG_genes,Gene_Delet)

print(paste("Total number of genes to exclude from the highly variable genes:", length(all_genes_to_remove)))


# Remove unwanted genes from the highly variable genes
current_var_genes <- VariableFeatures(CD8_combined)
clean_var_genes <- setdiff(current_var_genes, all_genes_to_remove)
print(paste("Number of highly variable genes after removing blacklisted genes:", length(clean_var_genes)))

# Set the cleaned highly variable genes back in the Seurat object
VariableFeatures(CD8_combined) <- clean_var_genes
print(paste("Number of highly variable genes used:", length(VariableFeatures(CD8_combined))))

### Equivalent to CD8_combined@assays$RNA@var.features
top10 <- head(VariableFeatures(CD8_combined))
### Plot with VariableFeaturePlot
plot1 <- VariableFeaturePlot(CD8_combined)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot2
# Step 3: scale the data
# Also regress out counts, mitochondrial content and cell cycle

CD8_combined <- ScaleData(CD8_combined, 
                          vars.to.regress = c("S.Score", "G2M.Score", "percent.mt", "nCount_RNA"))

print("Data scaling complete")


# Step 4: run PCA
CD8_combined <- RunPCA(CD8_combined, features = VariableFeatures(object = CD8_combined))
print("PCA complete")
DimPlot(CD8_combined, reduction = "pca",split.by = "group")
### Choose a suitable number of PCA dimensions
##Inspect genes across different dimensions
VizDimLoadings(object = CD8_combined)

## Method 1
ElbowPlot(CD8_combined)
## Method 2
# Load the required packages
library(findPC)

# Assume scRNA is your Seurat object

# Extract PCA standard deviations (stdev) in descending order
stdev_sorted <- sort(CD8_combined@reductions$pca@stdev, decreasing = TRUE)

# Inspect the standard deviations after sorting
print(stdev_sorted)

# Use findPC to determine the optimal number of PCs
# Note: number should be a range or a vector of values, not a single value
# Below we inspect the first 50 PCs

result <- findPC(
  sdev = stdev_sorted, # standard deviations already sorted in descending order
  number = 50,       # examine the first 1 to 50 PCs
  method = "all",      # evaluate all available methods; default is "perpendicular line"
  figure = TRUE        # draw the result figure
)

# Print the findPC results
print(result)

## Method 3

library(PCAtools)
elbow <- findElbowPoint(stdev_sorted)

## Method 4
DimHeatmap(CD8_combined, dims = 1:15, cells = 500, balanced = TRUE)

unique(meta.data$orig.ident)
# Step 5: run Harmony for batch correction
dims_use <- 1:10
unique(CD8_combined$orig.ident)
CD8_combined$"orig.ident"
group_by_vars <- "orig.ident"  # change this variable as needed
CD8_combined <- RunHarmony(CD8_combined, reduction = "pca",
                           group.by.vars = group_by_vars,
                           reduction.save = "harmony",
                           dims.use = dims_use)

print("Harmony batch correction complete")


# Step 6: build the neighbor graph
CD8_combined <- FindNeighbors(CD8_combined,reduction = "harmony", dims = dims_use)
print("Neighbor graph construction complete")

# Step 7: run clustering at different resolutions
resolution_seq <- seq(0,0.8, 0.1)
for (res in resolution_seq) {
  CD8_combined <- FindClusters(CD8_combined,resolution = res)
  print(paste("Clustering at resolution", res, "completed"))
}

# Step 8: run UMAP for dimensionality reduction
CD8_combined <- RunUMAP(CD8_combined, reduction = "harmony", dims = dims_use, reduction.name = "umap")
print("UMAP dimensionality reduction complete")
DimPlot(CD8_combined,label = T,split.by = "group")

Idents(CD8_combined) <- "RNA_snn_res.0.2"

table(CD8_combined$RNA_snn_res.0.2)
CD8_combined$Naïve

FeaturePlot(CD8_combined,features = "Naive")
FeaturePlot(CD8_combined,features = "PDCD1")


Idents(CD8_combined) <- "RNA_snn_res.0.2"


DotPlot(CD8_combined,features = "CLEC10A")
DimPlot(CD8_combined,label = T)

FeaturePlot(CD8_combined,features = "CD8A")

table(CD8_combined$RNA_snn_res.0.7)
library(clustree)

degs <- FindAllMarkers(CD8_combined, logfc.threshold = 0.25,
                       test.use = "roc", 
                       return.thresh = 0.25, 
                       min.pct = 0.2, only.pos = T) 

CD8_combined <- JoinLayers(CD8_combined)

saveRDS(CD8_combined,file = "CD8_combined.rds")

FindClusterMarkersParallel(
  CD8_combined,
  output_prefix = "CD8_combined_",
  output_dir = "Findmarker",
  workers = 50,
  resolution_columns = paste0("RNA_snn_res.", seq(0.1, 0.8, by = 0.1)),logfc_threshold = 0.01
)

unique(CD8_combined$group)

# CD8 differentiation barrier ############
DimPlot(CD8_combined,label = T)
clustree(CD8_combined)

CD8 <- c("CCR7", "SELL", "IL7R",#CD8_CM
         "GZMK", "CXCR4", "CXCR3",#CD8_EM
         "CD6", "XCL1", "XCL2",#CD8_RM
         "ITGAE", "LAG3","PDCD1",#CD8_EX
         "SLC4A10", "KLRB1", "CD161",#CD8_MAIT
         "GZMH","FCGR3A",
         "TCF7", "CD27", "CD28")#Naive

## Subtype 13 epithelial 

marker_list <- list(
  # Lymphoid cells (Lymphoid)
  T_Cells = c("CD3D", "CD3E", "CD2", "CD4", "CD8A","CD8B", "PTPRC"),
  B_Cells = c("CD19", "CD79A", "MS4A1"), # MS4A1 is CD20
  Plasma_Cells = c("IGHG1", "MZB1", "SDC1", "CD79A"),
  NK_Cells = c("FGFBP2", "FCGR3A", "CX3CR1", "NCAM1"), # FCGR3A is CD16, NCAM1 is CD56
  
  # ===== Myeloid cells (Myeloid)
  Monocytes = c("CD14", "LYZ", "VCAN", "SPN", "LY6E", "CD300E"),
  Macrophages = c("CD68", "CD163", "ADGRE1", "CD14", "FCGR3"), # ADGRE1 is F4/80
  cDCs = c("XCR1", "FLT3", "CCR7", "CD1E"),
  pDCs = c("SIGLECH", "CLEC4C", "LILRA4"), # LILRA4 is also a good pDC marker
  Neutrophils = c("CSF3R", "S100A8", "CXCL13", "FCGR3B"), # FCGR3B is CD16b
  Mast_Cells = c("CPA3", "KIT", "TPSAB1", "TPSB2", "MS4A2"),
  
  # ===== Stromal and other cells (Stromal & Others)
  Fibroblasts = c("FGF7", "MME", "GSN", "LUM", "DCN", "COL1A1"),
  Endothelial_Cells = c("PECAM1", "VWF", "CDH5"), # PECAM1 is CD31
  Epithelial_Cancer_Cells = c("EPCAM", "KRT19", "PROM1", "ALDH1A1", "CD24"),
  
  # ===== Broad markers (Broad Markers)
  Immune_Cells = c("PTPRC"), # PTPRC is CD45
  Stromal_Cells = c("MME", "PECAM1") # MME is CD10
)
Idents(CD8_combined) <- "RNA_snn_res.0.6"


DotPlot(CD8_combined,features = marker_list$Immune_Cells)

table(CD8_combined$RNA_snn_res.0.2)

CD8_EX <- c( "PDCD1", "LAYN", "TOX", "IFNG", "GZMB", "MIR155HG", "TNFRSF9", "ITGAE", "LAG3")

DotPlot(CD8_combined,features = CD8_EX)
# Subtypes 1 4 5 6 11 are exhausted T 

native <- c("CCR7", "IL7R","LEF1", "SELL", "TCF7", "CD27", "CD28", "S1PR1")

DotPlot(CD8_combined,features = native)
# Subtypes 2 3 naive memory
# Remove subtype 13, then score
table(CD8_combined$RNA_snn_res.0.6)

CD8_combined_clean <- subset(CD8_combined,subset =RNA_snn_res.0.2!=6 )

DimPlot(CD8_combined_clean,label = T)



### A rough annotation is enough; naive and exhaustion states will be shown later by scoring ####
# Assume your tibble is named T_score
# Convert all columns to a list
signature_list <- as.list(T_score)

# Ensure each element is a plain vector (remove NULL/NA)
signature_list <- lapply(signature_list, function(x) x[!is.na(x) & x != ""])

signature_list <- T_score

colnames(CD8_combined_clean@meta.data)
VlnPlot(CD8_combined_clean,features = "Exhaustion",pt.size = 0)

CD8_combined_clean <- AddModuleScore(
  CD8_combined_clean,
  features = signature_list,
  name = names(signature_list)
)

names(CD8_combined_clean@meta.data)[20:38] <- names(signature_list)

VlnPlot(CD8_combined_clean,features = "Exhaustion",pt.size = 0)


library(Nebulosa)
plot_density(CD8_combined_clean,features = "Naïve")

plot_density(CD8_combined_clean,features = "Cytotoxicity")

DimPlot(CD8_combined_clean,label = T)

DotPlot(CD8_combined_clean,features = "Exhaustion")

FeaturePlot(CD8_combined_clean,features = "Exhaustion",cols = 0)

DotPlot(CD8_combined_clean,features = "Naïve")

Idents(CD8_combined_clean) <- "group"

unique(CD8_combined_clean$group)

unique(CD8_combined_clean$RNA_snn_res.0.6)

# 1️⃣ Extract the module score column names
score_cols <- names(CD8_combined_clean@meta.data)[20:38]
# Or use a safer approach: select by the name prefix of AddModuleScore
# For example:
# score_cols <- grep("^Naive|Activation|Exhaustion|TCR|Cytotoxicity|Cytokine", names(CD8_combined@meta.data), value = TRUE)

# 2️⃣ Extract the meta data
meta <- CD8_combined_clean@meta.data %>%
  select(all_of(c("RNA_snn_res.0.6", "group", score_cols))) %>%
  mutate(cluster = as.factor(RNA_snn_res.0.6))

# Compute the mean module score per cluster
avg_by_cluster <- meta %>%
  group_by(cluster) %>%
  summarise(across(all_of(score_cols), mean, na.rm = TRUE)) %>%
  column_to_rownames("cluster") %>%
  as.matrix()

# Plot the heatmap
pheatmap(
  avg_by_cluster,
  scale = "row",   # row scaling makes comparison easier
  color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  main = "Average Module Scores by CD8 Cluster",
  border_color = NA
)

# Compute the mean module score per group
avg_by_group <- meta %>%
  group_by(group) %>%
  summarise(across(all_of(score_cols), mean, na.rm = TRUE)) %>%
  column_to_rownames("group") %>%
  as.matrix()

# Plot the heatmap
pheatmap(
  avg_by_group,
  scale = "row",
  color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  main = "Average Module Scores by Group",
  border_color = NA
)

library(ggpubr)

VlnPlot(CD8_combined_clean,features = "Exhaustion",group.by = "group",pt.size = 0)+ 
  theme_bw()+stat_compare_means(method = 't.test')


DimPlot(CD8_combined_clean,split.by = 'group')
CD8_combined_clean$Naïve


saveRDS(CD8_combined_clean,file = "CD8_combined_clean.rds")



######### Pseudotime
library(dplyr)
library(Seurat)
library(tidyverse)
library(patchwork)
library(SingleR)
library(CellChat)
library(monocle)
CD8_combined_clean
data <- as(as.matrix(CD8_combined_clean[["RNA"]]$counts), 'sparseMatrix')


pd <- new('AnnotatedDataFrame', data = CD8_combined_clean@meta.data)
fData <- data.frame(gene_short_name = row.names(data), row.names = row.names(data))
fd <- new('AnnotatedDataFrame', data = fData)

#Run integration using the constructed object
monocle_HSMM <- newCellDataSet(data,
                               phenoData = pd,
                               featureData = fd,
                               lowerDetectionLimit = 0.5,
                               expressionFamily = negbinomial.size())

# 5. Estimate size factors and dispersion
# size facotr helps normalize mRNA differences between cells.
# The dispersion values help with downstream differential analysis.

monocle_HSMM <- estimateSizeFactors(monocle_HSMM)
monocle_HSMM <- estimateDispersions(monocle_HSMM)



# 6. Filter low-quality cells
monocle_HSMM <- detectGenes(monocle_HSMM, min_expr = 0.1)
# 2. Define the core T cell gene set
tcell_ordering_genes <- c(
  "TCF7", "LEF1", "SELL", "CCR7", "IL7R", "CD27", "CD28", "S1PR1", "KLF2",
  "CD69", "IL2RA", "ICOS", "TNFRSF9", "TNFRSF4", "TNFRSF18", "CD38", "HLA-DRA",
  "GZMA", "GZMB", "GZMK", "GZMH", "PRF1", "IFNG", "NKG7", "GNLY", "CX3CR1", "KLRG1", "FGFBP2",
  "PDCD1", "CTLA4", "HAVCR2", "LAG3", "TIGIT", "ENTPD1", "LAYN", "CXCL13", "VSIR",
  "TBX21", "EOMES", "PRDM1", "IRF4", "BATF", "TOX", "RUNX3", "ID2", "ID3",
  "ITGAE", "CXCR6", "ZNF683", "HOBIT",
  "FOXP3", "IKZF2", "RTKN2", "IL2RB"
)

# 3. Make sure the genes exist in your dataset and are expressed in at least 10 cells (filter out very lowly expressed genes)
expressed_genes <- row.names(subset(fData(HSMM), num_cells_expressed >= 10))
valid_ordering_genes <- intersect(tcell_ordering_genes, expressed_genes)

# 4. Set ordering_genes directly (replaces the original disp.genes)
HSMM <- setOrderingFilter(HSMM, ordering_genes = valid_ordering_genes)

# 5. Continue with the dimensionality reduction and ordering
HSMM <- reduceDimension(HSMM, max_components = 2, method = 'DDRTree')
HSMM <- orderCells(HSMM)

saveRDS(HSMM,file = "HSMM.rds")
saveRDS(CD8_combined_clean,file = "CD8_combined_clean.rds")

#The developmental start point can be customized with root_state = 3
HSMM <- orderCells(HSMM,root_state = 5)

saveRDS(HSMM,file = "HSMM.rds")
saveRDS(CD8_combined_clean,file = "CD8_combined_clean.rds")

HSMM$RNA_snn_res.0.6
plot_cell_trajectory(HSMM, color_by = "RNA_snn_res.0.1")

HSMM$Exhaustion

plot_cell_trajectory(HSMM, color_by = "Naïve")

HSMM$

plot_cell_trajectory(HSMM, color_by = "Pseudotime")
library(ggsci)
plot_cell_trajectory(HSMM, color_by = "celltype") + scale_color_npg()

plot_cell_trajectory(HSMM, color_by = "group") +
  facet_wrap(~group, nrow = 3)


plot_cell_trajectory(HSMM, color_by = "group") 

plot_complex_cell_trajectory(HSMM, x = 1, y = 2,
                             color_by = "State")+
  scale_color_manual(values = colour) +
  theme(legend.title = element_blank()) 

colour=c("#DC143C","#0000FF","#20B2AA","#FFA500","#9370DB","#98FB98","#F08080")

library(ggpubr)
df <- pData(HSMM) 
## pData(HSMM) returns the HSMM@phenoData@data content of the HSMM object
View(df)
ggplot(df, aes(Pseudotime, colour = group, fill=group)) +
  geom_density(bw=0.5,size=1,alpha = 0.5)+theme_classic2()

## Show expression change of a single gene
colnames(pData(HSMM))
pData(HSMM)$GZMK = log2( exprs(HSMM)['GZMK',]+1)
p1=plot_cell_trajectory(HSMM, color_by = "GZMK") 
pData(HSMM)$S100A4 = log2(exprs(HSMM)['S100A4',]+1)
p2=plot_cell_trajectory(HSMM, color_by = "S100A4")    + scale_color_viridis_c(option = "A")
library(patchwork)
p1+p2

blast_genes <- row.names(subset(fData(HSMM),
                                gene_short_name %in% c("GZMK")))
plot_genes_jitter(HSMM[blast_genes,],
                  grouping = "group",
                  min_expr = 0.1)

HSMM_expressed_genes <-  row.names(subset(fData(HSMM),
                                          num_cells_expressed >= 10))
HSMM_filtered <- HSMM[HSMM_expressed_genes,]
my_genes <- row.names(subset(fData(HSMM_filtered),
                             gene_short_name %in% c("GZMK", "LAG3")))
HSMM_subset <- HSMM_filtered[my_genes,]
plot_genes_in_pseudotime(HSMM_subset, color_by = "GZMK")

dev.off()

plot_genes_in_pseudotime(HSMM_subset, color_by =  "PDCD1")
plot_genes_in_pseudotime(HSMM_subset, color_by =  "group")

genes <- c("TNNT2", "TNNC1", "CDK1")
p1 <- plot_genes_jitter(HSMM[genes,], grouping = "State", color_by = "State")
p2 <- plot_genes_violin(HSMM[genes,], grouping = "State", color_by = "State")
p3 <- plot_genes_in_pseudotime(HSMM[genes,], color_by = "State")
plotc <- p1|p2|p3









# CAF annotation ##########

CAF <- subset(all_celltype,subset = new_celltype ="Fibroblast")

Idents(all_celltype) <- "new_celltype"

DimPlot(all_celltype,label = T)

DimPlot(CAF,label = T)




VlnPlot(CAF,
        features = c("nFeature_RNA", "nCount_RNA", "percent.mt","percent.HB","percent.rp"), 
        pt.size = 0, # no points needed, so set pt.size = 0
        ncol = 4)

meta.data <- CAF@meta.data

# Drop all columns starting with RNA_snn_res
meta.data <- meta.data[, !grepl("^RNA_snn_res", colnames(meta.data))]

CAF@meta.data <- meta.data

meta.data <- CAF@meta.data

VlnPlot(CAF, features = c("nFeature_RNA", "nCount_RNA", "percent.mt","percent.HB"),pt.size = 0, ncol = 3)

# Step 1: data normalization
CAF <- NormalizeData(CAF, normalization.method = "LogNormalize", scale.factor = 10000)
print("Data normalization complete")

# Step 2: select highly variable features, excluding the specified genes
# First find all highly variable genes
CAF <- FindVariableFeatures(CAF, selection.method = "vst", nfeatures = 2000)
print("Initial highly variable gene selection complete")

# Get the current highly variable genes
var_genes <- VariableFeatures(CAF)
print(paste("Number of initially selected highly variable genes:", length(var_genes)))
print(var_genes)
# Prepare the list of genes to remove
Gene_Delet <- unlist(Gene_Delet)
Gene_Delet <- Gene_Delet[!is.na(Gene_Delet)]
Gene_Delet <- unique(Gene_Delet)


IG_genes <- rownames(CAF)[grepl("^IG[HLKMVJ]", rownames(CAF), ignore.case = TRUE)]


# Match all TCR genes with a regex pattern

# Usage example
# Assume the gene names of your single-cell data are in the gene_names vector
gene_names <- rownames(CAF@assays$RNA)

# Identify all TCR genes
Tcr_genes <- identify_tcr_genes(gene_names)


all_genes_to_remove <- c(IG_genes,Tcr_genes,Gene_Delet)

print(paste("Total number of genes to exclude from the highly variable genes:", length(all_genes_to_remove)))


# Remove unwanted genes from the highly variable genes
current_var_genes <- VariableFeatures(CAF)
clean_var_genes <- setdiff(current_var_genes, all_genes_to_remove)
print(paste("Number of highly variable genes after removing blacklisted genes:", length(clean_var_genes)))

# Set the cleaned highly variable genes back in the Seurat object
VariableFeatures(CAF) <- clean_var_genes
print(paste("Number of highly variable genes used:", length(VariableFeatures(CAF))))

### Equivalent to CAF@assays$RNA@var.features
top10 <- head(VariableFeatures(CAF))
### Plot with VariableFeaturePlot
plot1 <- VariableFeaturePlot(CAF)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot2
# Step 3: scale the data
# Also regress out counts, mitochondrial content and cell cycle
CAF <- ScaleData(CAF, vars.to.regress = c("S.Score", "G2M.Score", "percent.mt", "nCount_RNA"))

print("Data scaling complete")

# Step 4: run PCA
CAF <- RunPCA(CAF, features = VariableFeatures(object = CAF))
print("PCA complete")
DimPlot(CAF, reduction = "pca")
### Choose a suitable number of PCA dimensions
##Inspect genes across different dimensions
VizDimLoadings(object = CAF)

## Method 1
ElbowPlot(CAF)
## Method 2
# Load the required packages
library(findPC)

# Assume scRNA is your Seurat object

# Extract PCA standard deviations (stdev) in descending order
stdev_sorted <- sort(CAF@reductions$pca@stdev, decreasing = TRUE)

# Inspect the standard deviations after sorting
print(stdev_sorted)

# Use findPC to determine the optimal number of PCs
# Note: number should be a range or a vector of values, not a single value
# Below we inspect the first 50 PCs

result <- findPC(
  sdev = stdev_sorted, # standard deviations already sorted in descending order
  number = 50,       # examine the first 1 to 50 PCs
  method = "all",      # evaluate all available methods; default is "perpendicular line"
  figure = TRUE        # draw the result figure
)

# Print the findPC results
print(result)

## Method 3

library(PCAtools)
elbow <- findElbowPoint(stdev_sorted)

## Method 4
DimHeatmap(CAF, dims = 1:12, cells = 500, balanced = TRUE)

unique(meta.data$orig.ident)
# Step 5: run Harmony for batch correction
dims_use <- 1:9
unique(CAF$orig.ident)
group_by_vars <- "orig.ident"  # change this variable as needed
CAF <- RunHarmony(CAF, reduction = "pca",
                  group.by.vars = group_by_vars,
                  reduction.save = "harmony",
                  dims.use = dims_use)
print("Harmony batch correction complete")


# Step 6: build the neighbor graph
CAF <- FindNeighbors(CAF,reduction = "harmony", dims = dims_use)
print("Neighbor graph construction complete")

# Step 7: run clustering at different resolutions
resolution_seq <- seq(0,0.8, 0.1)
for (res in resolution_seq) {
  CAF <- FindClusters(CAF,resolution = res)
  print(paste("Clustering at resolution", res, "completed"))
}

# Step 8: run UMAP for dimensionality reduction
CAF <- RunUMAP(CAF, reduction = "harmony", dims = dims_use, reduction.name = "umap")
print("UMAP dimensionality reduction complete")
DimPlot(CAF)

Idents(CAF) <- "RNA_snn_res.0.1"
CAF$RNA_snn_res.0.3

library(clustree)

FindClusterMarkersParallel(
  CAF,
  output_prefix = "CAFs_",
  output_dir = "Findmarker",
  workers = 50,
  resolution_columns = paste0("RNA_snn_res.", seq(0.1, 0.8, by = 0.1))
)

metadata <- CAF@meta.data

colnames(CAF@meta.data)

saveRDS(CAF, file = "CAF.rds")

clustree(CAF)

marker_list <- list(
  # Lymphoid cells (Lymphoid)
  T_Cells = c("CD3D", "CD3E", "CD2", "CD4", "CD8A","CD8B", "PTPRC"),
  B_Cells = c("CD19", "CD79A", "MS4A1"), # MS4A1 is CD20
  Plasma_Cells = c("IGHG1", "MZB1", "SDC1", "CD79A"),
  NK_Cells = c("FGFBP2", "FCGR3A", "CX3CR1", "NCAM1"), # FCGR3A is CD16, NCAM1 is CD56
  
  # ===== Myeloid cells (Myeloid)
  Monocytes = c("CD14", "LYZ", "VCAN", "SPN", "LY6E", "CD300E"),
  Macrophages = c("CD68", "CD163", "ADGRE1", "CD14", "FCGR3"), # ADGRE1 is F4/80
  cDCs = c("XCR1", "FLT3", "CCR7", "CD1E"),
  pDCs = c("SIGLECH", "CLEC4C", "LILRA4"), # LILRA4 is also a good pDC marker
  Neutrophils = c("CSF3R", "S100A8", "CXCL13", "FCGR3B"), # FCGR3B is CD16b
  Mast_Cells = c("CPA3", "KIT", "TPSAB1", "TPSB2", "MS4A2"),
  
  # ===== Stromal and other cells (Stromal & Others)
  Fibroblasts = c("FGF7", "MME", "GSN", "LUM", "DCN", "COL1A1"),
  Endothelial_Cells = c("PECAM1", "VWF", "CDH5"), # PECAM1 is CD31
  Epithelial_Cancer_Cells = c("EPCAM", "KRT19", "PROM1", "ALDH1A1", "CD24"),
  
  # ===== Broad markers (Broad Markers)
  Immune_Cells = c("PTPRC"), # PTPRC is CD45
  Stromal_Cells = c("MME", "PECAM1") # MME is CD10
)


Fibroblasts <- c("FGF7", "MME", "GSN", "LUM", "DCN")

DotPlot(CAF,features =Fibroblasts)

gene <- c("NUSAP1", "TOP2A", "CENPF", "PTTG1", "STMN1")

DotPlot(CAF,features ="COL4A2")

Idents(CAF) <- "RNA_snn_res.0.1"

DimPlot(CAF,label = T)
table(CAF$RNA_snn_res.0.2)

## Subtype 0 is tumor, remove
## Subtype 1 is mCAF
## Subtype 2 is tumor, remove
## Subtype 3 is CAF
## Subtype 4 is tumor, remove
# CAF annotation, version 2###########
CAF_clean <- subset(CAF, subset = RNA_snn_res.0.1 %in% c("1", "3"))

table(CAF_clean$RNA_snn_res.0.1)
DimPlot(CAF_clean)

DotPlot(CAF_clean,features ="COL6A3")

saveRDS(CAF_clean,file = "CAF_clean.rds")
CAF_clean$subtype <- "CAF"
saveRDS(CAF_clean,file = "CAF_subset_new.rds")


# Endothelial cell cleaning########
End <- subset(all_celltype,subset = new_celltype=="Endothelial")
table(all_celltype$new_celltype)
meta.data <- End@meta.data

# Summary after annotation########

nive <- c("TCF7", "CD27", "CD28","IL7R")
Idents(T_cell) <- "RNA_snn_res.0.2"

DimPlot(T_cell,label = T)

DimPlot(all_celltype)

all_celltype <- RenameIdents(all_celltype,
                             "T/NK cells"="T cells")
unique(all_celltype$main_type)
# > unique(all_celltype$main_type)
# [1] NSH               T/NK cells        Myeloid cells     Fibroblasts      
# [5] B/Plasma cells    Endothelial cells Mast cells  

NSH <- UpdateSeuratObject(NSH)

table(NSH$orig.ident)

table(NSH$new_celltype)

NSH$subtype <- NSH$new_celltype
DimPlot()

table(NSH$subtype)
table(T_subset_new$subtype)
table(Mye_subset_new$subtype)
table(CAF_subset_new$subtype)
table(all_celltype$main_type)

all_celltype$Type <- Idents(all_celltype)

table(all_celltype_new$Type)
table(NSH$subtype)
table(T_subset_new$subtype)
table(Mye_subset_new$subtype)
table(CAF_subset_new$subtype)

all_celltype_new <- all_celltype_new[, !(all_celltype_new$Type == "Fibroblasts" & !colnames(all_celltype_new) %in% colnames(CAF_subset_new))]

all_celltype_new <- all_celltype_new[, !(all_celltype_new$Type == "Myeloid cells" & !colnames(all_celltype_new) %in% colnames(Mye_subset_new))]

all_celltype_new <- all_celltype_new[, !(all_celltype_new$Type == "NSH" & !colnames(all_celltype_new) %in% colnames(NSH))]

all_celltype_new <- all_celltype_new[, !(all_celltype_new$Type == "T cells" & !colnames(all_celltype_new) %in% colnames(T_subset_new))]

all_celltype_new$subtype[colnames(all_celltype_new) %in% colnames(CAF_subset_new)] <- 
  as.character(na.omit(CAF_subset_new$subtype[match(colnames(all_celltype_new), colnames(CAF_subset_new))]))


all_celltype_new$subtype[colnames(all_celltype_new) %in% colnames(Mye_subset_new)] <- 
  as.character(na.omit(Mye_subset_new$subtype[match(colnames(all_celltype_new), colnames(Mye_subset_new))]))

all_celltype_new$subtype[colnames(all_celltype_new) %in% colnames(NSH)] <- 
  as.character(na.omit(NSH$subtype[match(colnames(all_celltype_new), colnames(NSH))]))

all_celltype_new$subtype[colnames(all_celltype_new) %in% colnames(T_subset_new)] <- 
  as.character(na.omit(T_subset_new$subtype[match(colnames(all_celltype_new), colnames(T_subset_new))]))

table(all_celltype_new$subtype)
unique(all_celltype_new$subtype)

saveRDS(all_celltype_new,file = "all_celltype_new.rds")

# Overall major-subtype cell-cell communication############## 
library(CellChat)
library(tidyverse)
library(ggalluvial)
library(Seurat)
library(data.table)
library(ggsci)

unique(all_celltype_new$subtype)

subtype_map <- c(
  "NSH_1" = "NECC-S",
  "NSH_2" = "NECC-N",
  "NSH_3" = "NECC-H",
  "NSH_4" = "NECC-A",
  "NSH_5" = "CSCC",
  "MMP12_Mac"="SPP1_Mac"
)

library(dplyr)

all_celltype_new@meta.data$subtype_New <- recode(
  as.character(all_celltype_new@meta.data$subtype),
  !!!subtype_map,
  .default = as.character(all_celltype_new@meta.data$subtype)
)

unique(all_celltype_new$subtype_New)
# Inspect the current cell subtypes
print(table(all_celltype_new$subtype_New))

# Create a new cell subtype variable
all_celltype_new$subtype_merged <- all_celltype_new$subtype

# Merge all subtypes starting with NSH_ into "NSH"
all_celltype_new$subtype_merged <- as.character(all_celltype_new$subtype_merged)
all_celltype_new$subtype_merged[grep("^NSH_", all_celltype_new$subtype_merged)] <- "NSH"

# Convert back to factor
all_celltype_new$subtype_merged <- factor(all_celltype_new$subtype_merged)

# Inspect the distribution after merging
print(table(all_celltype_new$subtype_merged))

# Confirm the merge worked
print(unique(all_celltype_new$subtype_merged))

# Make a copy of the original cell labels
all_celltype_new$subtype_mac_merged <- as.character(all_celltype_new$subtype_merged)

# Define all macrophage subtypes
mac_subtypes <- c("C1QC_Mac", "FCN1_Mac", "INHBA_Mac", "MMP12_Mac")

# Merge all macrophage subtypes into "Macrophages"
all_celltype_new$subtype_mac_merged[all_celltype_new$subtype_mac_merged %in% mac_subtypes] <- "Macrophages"

# Convert to factor and keep the order of the other levels
all_celltype_new$subtype_mac_merged <- factor(all_celltype_new$subtype_mac_merged)

# Inspect the distribution after merging
print(table(all_celltype_new$subtype_mac_merged))

## Extract the expression matrix and cell classification info
data.input <- GetAssayData(all_celltype_new, assay = "RNA", slot = "data")
identity <- subset(all_celltype_new@meta.data, select = "subtype_mac_merged")

## group.by determines the interacting groups
cellchat <- createCellChat(object = data.input, meta = identity,  group.by = "subtype_mac_merged")

## Available options: CellChatDB.human, CellChatDB.mouse
CellChatDB <- CellChatDB.human
##Run dev.new() when the next plot does not show up
showDatabaseCategory(CellChatDB)


unique(CellChatDB$interaction$annotation)
## use Secreted Signaling for cell-cell communication analysis; choose as you go, or do all three
CellChatDB.use <- subsetDB(CellChatDB, search = c("ECM-Receptor","Secreted Signaling","Cell-Cell Contact"))
cellchat@DB <- CellChatDB.use # set the used database in the object
c("ECM-Receptor","Secreted Signaling","Cell-Cell Contact")
## 1. Preprocessing pipeline for the constructed object#####

# Subset the signalling gene expression data to save computation
cellchat <- subsetData(cellchat)

# Identify overexpressed genes
cellchat <- identifyOverExpressedGenes(cellchat)

# Identify ligand-receptor pairs
cellchat <- identifyOverExpressedInteractions(cellchat)

# Project ligands and receptors onto the PPI network
cellchat <- projectData(cellchat, PPI.human)


# Infer the cell-cell communication network from communication probabilities
cellchat <- computeCommunProb(cellchat, raw.use = FALSE)

# If a cell group has only a few cells, filter out its cell-cell communication
cellchat <- filterCommunication(cellchat, min.cells = 10)

# subsetCommunication gives easy access to the inferred cell-cell communication of interest.

# Returns a data frame with all inferred ligand/receptor-level cell-cell communication. Set slot.name = "netP" to access signaling pathway-level inferred communication
df.net <- subsetCommunication(cellchat)
   
write.csv(df.net,file = "cellchart4.csv")
saveRDS(cellchat,file = "cellchart_NSH_Mac.rds")

cellchat <- cellchart_NSH_Mac

levels(cellchat@idents) 

df.net <- subsetCommunication(cellchat, sources.use = c(1,2), targets.use = c(4,5)) 
df.net <- subsetCommunication(cellchat, signaling = c("WNT", "TGFb"))

# Infer cell-cell communication at the signalling pathway level
cellchat <- computeCommunProbPathway(cellchat)
# Aggregate communication probabilities to compute the aggregated cell-cell communication network.
cellchat <- aggregateNet(cellchat)
# Compute the aggregated cell-cell communication network
groupSize <- as.numeric(table(cellchart_NSH_Mac@idents))
par(mfrow = c(1,2), xpd=TRUE)
## 1.1 Visualize communication strength and count -- circle plot #######
netVisual_circle(cellchart_NSH_Mac@net$count, vertex.weight = groupSize, 
                 weight.scale = T, label.edge= F, 
                 title.name = "Number of interactions")

netVisual_circle(cellchart_NSH_Mac@net$weight, vertex.weight = groupSize,
                 weight.scale = T, label.edge= F, 
                 title.name = "Interaction weights/strength")
#Left panel: the size of the colored circles around the periphery denotes cell number; the larger the circle, the more cells. The cell the arrow leaves expresses the ligand,
#The cell the arrow points to expresses the receptor. The more ligand-receptor pairs, the thicker the line.
#Right panel: interaction probability or strength (strength is the sum of the probabilities)
## 1.2 Visualize communication strength and count of one subtype with the others -- circle plot #######
mat <- cellchat@net$weight
par(mfrow = c(3,3), xpd=TRUE)
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i])
}
##How each cell interacts with the others (number of interactions plot)
mat <- cellchat@net$count
par(mfrow = c(3,3), xpd=TRUE)
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i])
}

## 1.3 Visualize subtype interactions for a single pathway -- hierarchy plot #######
## Visualize each signaling pathway
## Check pathways

levels(cellchat@idents)            # view cell order
vertex.receiver = c(4)          # index of the target cell
cellchat@netP$pathways             # view enriched signaling pathways
pathways.show <- "MIF"            # specify the pathway to display


##Hierarchy plot
vertex.receiver = seq(1,2) # a numeric vector. 
netVisual_aggregate(cellchat, signaling = "MIF",  vertex.receiver = c(1,2),layout="hierarchy")
#In the hierarchy plot, filled and open circles denote source and target respectively. Circle size is proportional to the cell number of each cell group. The thicker the line, the stronger the interaction signal.
#The target in the middle of the left panel is the target cell we selected. The right panel puts another group besides the selected target cell in the middle to view interactions.
?netVisual_aggregate

## 1.4 Visualize subtype interactions for a single pathway -- circle plot #######
par(mfrow=c(1,1))
netVisual_aggregate(cellchat, signaling ="MIF", layout = "circle")

## 1.5 Visualize subtype interactions for a single pathway -- chord diagram #######
par(mfrow=c(1,1))
netVisual_aggregate(cellchat, signaling ="MIF", layout = "chord", vertex.size = groupSize)

## 1.6 Visualize subtype interactions for a single pathway -- heatmap #######
par(mfrow=c(1,1))
netVisual_heatmap(cellchat, signaling = "MIF", color.heatmap = "Reds")
netVisual_heatmap(cellchat, color.heatmap = "Reds")
netVisual_heatmap(cellchat,measure = "weight", color.heatmap = "Reds")


?netVisual_heatmap

##The y axis is the signaling cell and the x axis the receiving cell; the heatmap color depth represents signal strength.
##The bars at the top and on the right are the cumulative strengths of the y and x axes

saveRDS(cellchat,file = "cellchart.rds")
## 1.7 Visualize the share of different ligand-receptor pairs within a pathway -- bar chart #######
netAnalysis_contribution(cellchat, signaling = "MIF")


## 1.8 Visualize communication of a single ligand-receptor pair -- hierarchy plot #######

#We provide an extractEnrichedLR function to extract all significant interactions (L-R pairs) and related signaling genes for a given signaling pathway.
pairLR.MK <- extractEnrichedLR(cellchat, signaling = "MIF", geneLR.return = FALSE)

#Extract the ligand-receptor pairs contributing most to this pathway for display (other pairs can be chosen as well)
LR.show <- pairLR.MK[1,] # show one ligand-receptor pair

# Hierarchy plot, which can show a single ligand-receptor pair
vertex.receiver = seq(1,2) # a numeric vector
##Hierarchy plot
netVisual_individual(cellchat, signaling = "MK",  pairLR.use = LR.show, vertex.receiver = vertex.receiver,layout="hierarchy")
##Circle plot
netVisual_individual(cellchat, signaling = "MIF", pairLR.use = LR.show, layout = "circle")
##Chord diagram
netVisual_individual(cellchat, signaling ="MIF", pairLR.use = LR.show, layout = "chord")


##  Batch save figures
pathway.show.all=cellchat@netP$pathways
levels(cellchat@idents)
vertex.receiver=c(1,2,3,4)
dir.create("F:/shangke/lession18/cellchat.res")
setwd("F:/shangke/lession18/cellchat.res/")
for (i in 1:length(pathway.show.all)) {
  
  netVisual(cellchat,signaling = pathway.show.all[i],out.format = c("pdf"),
            vertex.receiver=vertex.receiver,layout="circle")
  plot=netAnalysis_contribution(cellchat,signaling = pathway.show.all[i])
  ggsave(filename = paste0(pathway.show.all[i],".contribution.pdf"),
         plot=plot,width=6,height=4,dpi=300,units="in")
  
}


## 1.9 Visualize differential ligand-receptor pairs in the specified subtype -- bubble plot #######
levels(cellchat@idents)
netVisual_bubble(cellchat, sources.use = 2, targets.use = c(1:5), remove.isolate = FALSE)

##sources.use = 2 means the second cell subtype
netVisual_bubble(cellchat, sources.use =c(1,3), targets.use = c(1:5), remove.isolate = FALSE)

##Specify the signaling pathway
cellchat@netP$pathways 
netVisual_bubble(cellchat, sources.use =c(1,3), targets.use =c(1:5),signaling =  c("MK","CCL"), remove.isolate = FALSE)


pairLR  <- extractEnrichedLR(cellchat, signaling =c("MK","CCL"), geneLR.return = FALSE)
netVisual_bubble(cellchat, sources.use =c(1,3), targets.use =c(1:5),pairLR.use =pairLR , remove.isolate = FALSE)

##Chord diagram               
netVisual_chord_gene(cellchat, sources.use = 2, targets.use = c(1:5), lab.cex = 0.5,legend.pos.y = 30)

## 1.10 Visualize expression of the specified pathway genes across subtypes -- violin plot #######
plotGeneExpression(cellchat, signaling = "MK")

# By default plotGeneExpression only shows signalling genes linked to inferred significant communication.
# Users can display the expression of all signalling genes in a pathway.
plotGeneExpression(cellchat, signaling = "MK", enriched.only = FALSE)
?plotGeneExpression

# Can also be shown as a bubble plot
plotGeneExpression(cellchat, signaling = "MK",type = "dot",color.use=mycolors1	)

## 1.11 Visualize sender and receiver subtype scores for the specified pathway #######
## 1. Compute network centrality scores
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
## 2. Heatmap  use a heatmap to visualize the computed centrality scores, making it easy to identify the dominant signaling role of each cell group.
netAnalysis_signalingRole_network(cellchat, signaling = "MIF", width = 8, height = 2.5, font.size = 10)
?netAnalysis_signalingRole_network

##Visualize the main senders (sources) and receivers (targets) in 2D space.

## Scatter plot
##Signaling role analysis of the cell-cell communication network aggregated over all signaling pathways
gg1 <- netAnalysis_signalingRole_scatter(cellchat)
###Signaling role analysis of the cell-cell communication network aggregated over all signaling pathways
gg2 <- netAnalysis_signalingRole_scatter(cellchat, signaling = "")
gg1 + gg2



## 1.12 Visualize pathway share of communication strength -- heatmap #######
ht1 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing")
ht2 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming")
ht1 + ht2
saveRDS(cellchat,file = "cellchart.rds")  

library(NMF)
library(ggalluvial)
#Non-negative matrix factorization (NMF) to identify cell communication patterns
##Pattern recognition of signal-outgoing cells
##Work out how many factors (patterns) to decompose into (this step runs slowly. When using NMF to subdivide cells into subtypes, if you do not test first it is best to pick a value a little larger than the number of cell types)
selectK(cellchat, pattern = "outgoing")


#Pick the first point where the curve declines (it already declines from 3)
nPatterns = 5
cellchat <- identifyCommunicationPatterns(cellchat, pattern = "outgoing", k = nPatterns)
##river plot
netAnalysis_river(cellchat, pattern = "outgoing")
#Bubble plot
netAnalysis_dot(cellchat, pattern = "outgoing")
#Pattern recognition of signal-receiving cells
selectK(cellchat, pattern = "incoming")
nPatterns = 5
cellchat <- identifyCommunicationPatterns(cellchat, pattern = "incoming", k = nPatterns, 
                                          width = 5, height = 9, font.size = 6)

netAnalysis_river(cellchat, pattern = "incoming")


netAnalysis_dot(cellchat, pattern = "incoming")


# Inspect the NSH subtype data###################

NSH2 <- readRDS("NSH.rds")

NSH1 <- readRDS("NSH.rds")

NSH2 <- UpdateSeuratObject(NSH2)
NSH1 <- UpdateSeuratObject(NSH1)

table(NSH1$NSH)

table(NSH2$orig.ident)
Idents(NSH2) <- "new_celltype"
Idents(NSH2) <- "orig.ident"


DimPlot(NSH2)


DotPlot(NSH, features = c('SMAD9', 'HOXC10', 'ASCL2','NEUROD1'))

Idents(NSH) <- "NSH"

DotPlot(NSH,features ="SM")

DimPlot(all_celltype)






## Bacterial group data processing##############

# Clean the following column names
unique(all_celltype_new@meta.data)

unique(all_celltype_new$rawbc)
# > colnames(all_celltype_new@meta.data)
# [1] "orig.ident"         "nCount_RNA"         "nFeature_RNA"       "rawbc"             
# [5] "sampleid_xj"        "sampleid"           "species"            "group"             
# [9] "batchid"            "percent.mito"       "percent.HB"         "sampleid_col"      
# [13] "group_col"          "log10GenesPerUMI"   "is_metric_outlier"  "is_valid"          
# [17] "is_doublets"        "clusters"           "RNA_snn_res.0.4"    "seurat_clusters"   
# [21] "RNA.umap.res.0.4"   "raw_main_celltype"  "hpca.main.celltype" "celltype"          
# [25] "RNA_snn_res.0.15"   "RNA.umap.res.0.15"  "new_celltype"       "main_type"         
# [29] "Type"               "cell"               "subtype"

all_celltype_new$Tissue <- ifelse(all_celltype_new$sampleid_xj == "xumeijin", 
                                  "Lymph node metastasis", 
                                  "Primary cervical lesion")

Idents(all_celltype_new) <- "batchid"

all_celltype_new <- RenameIdents(all_celltype_new,
                                 "1"="Sample 1",
                                 "2"="Sample 2", 
                                 "3"="Sample 3", 
                                 "4"="Sample 4", 
                                 "5"="Sample 5", 
                                 "6"="Sample 6")

all_celltype_new$batchid <-Idents(all_celltype_new)

colnames(all_celltype_new@meta.data)
# Keep the specified columns
columns_to_keep <- c("orig.ident", "nCount_RNA", "nFeature_RNA", 
                     "rawbc", "sampleid_xj", "percent.mito", 
                     "percent.HB", "batchid", "main_type", 
                     "Type", "Tissue", "subtype")

# Method 1: select these columns directly
all_celltype_new@meta.data <- all_celltype_new@meta.data[, columns_to_keep]

# Check the results
colnames(all_celltype_new@meta.data)
head(all_celltype_new@meta.data)

saveRDS(all_celltype_new,file = "all_celltype_new.rds")


metadata <- all_celltype_new@meta.data


# Define the cell names to query
cells_to_check <- c("zhangyu_AACTCAGCATCACCCT",
                    "zhangyu_AACTCAGTCCCTCAGT",
                    "zhangyu_AACTGGTAGAGATGAG",
                    "zhangyu_AACTTTCCATGACGGA")

# Check whether these cells are in the rownames of metadata
cells_to_check %in% rownames(metadata)
colnames(genus_umi_matrix)

# Assume your two objects are as follows:
# genus_umi_matrix: bacterial abundance matrix (first column is barcode)
# metadata: all_celltype_new@meta.data

# 1️⃣ Replace - with _ in barcodes
genus_umi_matrix$barcode <- gsub("-", "_", genus_umi_matrix$barcode)

# 2️⃣ Put metadata row names in the first column for easy matching
metadata$cell_id <- rownames(metadata)

# 3️⃣ Filter genus_umi_matrix, keeping only cells present in metadata
genus_umi_matrix_filtered <- genus_umi_matrix[genus_umi_matrix$barcode %in% metadata$cell_id, ]

# 4️⃣ Merge the two tables
# Note: if the first column of genus_umi_matrix is barcode, the remaining columns are bacterial abundance
merged_data <- merge(metadata, genus_umi_matrix_filtered,
                     by.x = "cell_id", by.y = "barcode",
                     all.x = TRUE)

# 5️⃣ Check the results
dim(merged_data)
head(merged_data[, 1:10])  # preview the first columns

all_celltype_new@meta.data <- merged_data[match(rownames(all_celltype_new@meta.data), merged_data$cell_id), ]

# Load required packages
library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)

# ========== Part 1: differential analysis, Bacteria-positive vs Bacteria-free ==========

# 1. First identify the genus columns (columns 33 to 168)
bacteria_cols <- colnames(all_celltype_new@meta.data)[14:150]

# 2. Check the data types of these columns
str(all_celltype_new@meta.data[, bacteria_cols[1:5]])  # check data types of the first 5 bacterial genus columns

# 3. Convert the genus columns to numeric (if they are not already)
for(col in bacteria_cols) {
  all_celltype_new@meta.data[[col]] <- as.numeric(as.character(all_celltype_new@meta.data[[col]]))
}

# 4. Handle NA values, replacing NA with 0
all_celltype_new@meta.data[, bacteria_cols][is.na(all_celltype_new@meta.data[, bacteria_cols])] <- 0

# 5. Recompute total bacterial abundance per cell
all_celltype_new@meta.data$total_bacteria <- rowSums(all_celltype_new@meta.data[, bacteria_cols], na.rm = TRUE)

# 6. Check that total_bacteria was computed correctly
summary(all_celltype_new@meta.data$total_bacteria)
table(all_celltype_new@meta.data$total_bacteria > 0)  # check how many cells have detected bacteria

# 7. Classify as Bacteria-positive / Bacteria-free
all_celltype_new@meta.data$bacteria_status <- ifelse(all_celltype_new@meta.data$total_bacteria > 0, 
                                                     "Bacteria detected", "No bacteria detected")

library(ggplot2)
library(dplyr)

colnames(all_celltype_bacteria@meta.data)

# Define bacteria detection status (English)
all_celltype_bacteria@meta.data$bacteria_status <- ifelse(all_celltype_bacteria@meta.data$total_bacteria > 0, 
                                                          "Bacteria-positive", "Bacteria-free")

# Set factor levels for proper ordering
all_celltype_bacteria@meta.data$bacteria_status <- factor(all_celltype_bacteria@meta.data$bacteria_status,
                                                          levels = c("Bacteria-free", "Bacteria-positive"))

saveRDS(all_celltype_new,file = "all_celltype_bacteria.rds")


# ========== Statistics by main cell type ==========
main_type_bacteria_stat <- all_celltype_bacteria@meta.data %>%
  group_by(main_type, bacteria_status) %>%
  summarise(cell_count = n(), .groups = 'drop') %>%
  group_by(main_type) %>%
  mutate(total_cells = sum(cell_count),
         percentage = cell_count / total_cells * 100) %>%
  ungroup()

# ========== Statistics by tissue type ==========
Tissue_bacteria_stat <- all_celltype_bacteria@meta.data %>%
  group_by(Tissue, bacteria_status) %>%
  summarise(cell_count = n(), .groups = 'drop') %>%
  group_by(Tissue) %>%
  mutate(total_cells = sum(cell_count),
         percentage = cell_count / total_cells * 100) %>%
  ungroup()

# ========== Statistics by batch ID (sample) ==========
batchid_bacteria_stat <- all_celltype_bacteria@meta.data %>%
  group_by(batchid, bacteria_status) %>%
  summarise(cell_count = n(), .groups = 'drop') %>%
  group_by(batchid) %>%
  mutate(total_cells = sum(cell_count),
         percentage = cell_count / total_cells * 100) %>%
  ungroup()


# ========== Plot 1: Bacterial detection across cell types ==========
p1 <- ggplot(main_type_bacteria_stat, aes(x = reorder(main_type, -percentage), 
                                          y = percentage, 
                                          fill = bacteria_status)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 11, color = "black"),
        axis.text.y = element_text(size = 11, color = "black"),
        axis.title = element_text(size = 12, face = "bold"),
        legend.position = "top",
        legend.title = element_blank(),
        legend.text = element_text(size = 11),
        panel.grid.major.y = element_line(color = "grey90", linetype = "dashed")) +
  labs(title = "Bacterial Detection Status Across Cell Types",
       x = "Cell Type", 
       y = "Percentage of Cells (%)") +
  scale_fill_manual(values = c("Bacteria-positive" = '#83ab8e', "Bacteria-free" = '#bc9a7f'))

print(p1)

# ========== Plot 2: Bacterial detection across samples ==========
p2 <- ggplot(batchid_bacteria_stat, aes(x = reorder(batchid, -percentage), 
                                        y = percentage, 
                                        fill = bacteria_status)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 11, color = "black"),
        axis.text.y = element_text(size = 11, color = "black"),
        axis.title = element_text(size = 12, face = "bold"),
        legend.position = "top",
        legend.title = element_blank(),
        legend.text = element_text(size = 11),
        panel.grid.major.y = element_line(color = "grey90", linetype = "dashed")) +
  labs(title = "Bacterial Detection Status Across Samples",
       x = "Sample ID", 
       y = "Percentage of Cells (%)") +
  scale_fill_manual(values = c("Bacteria-positive" = "#E64B35", "Bacteria-free" = "#4DBBD5"))

print(p2)

# ========== Plot 3: Bacterial detection across tissue types ==========
p3 <- ggplot(Tissue_bacteria_stat, aes(x = reorder(Tissue, -percentage), 
                                       y = percentage, 
                                       fill = bacteria_status)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 11, color = "black"),
        axis.text.y = element_text(size = 11, color = "black"),
        axis.title = element_text(size = 12, face = "bold"),
        legend.position = "top",
        legend.title = element_blank(),
        legend.text = element_text(size = 11),
        panel.grid.major.y = element_line(color = "grey90", linetype = "dashed")) +
  labs(title = "Bacterial Detection Status Across Tissue Types",
       x = "Tissue Type", 
       y = "Percentage of Cells (%)") +
  scale_fill_manual(values = c("Bacteria-positive" = "#E64B35", "Bacteria-free" = "#4DBBD5"))

print(p3)


ggsave("Fig_bacteria_by_celltype.pdf", p1, width = 8, height = 6, dpi = 300)
ggsave("Fig_bacteria_by_sample.pdf", p2, width = 10, height = 6, dpi = 300)
ggsave("Fig_bacteria_by_tissue.pdf", p3, width = 7, height = 6, dpi = 300)

library(ggplot2)
library(dplyr)
library(tidyr)
library(gridExtra)
# ========== Define the create_pie_data function ==========
create_pie_data <- function(data, group_var, group_value) {
  # subset data for a specific group
  subset_data <- data[data[[group_var]] == group_value, ]
  
  # compute abundance of each genus in the group
  bacteria_abundance <- colSums(subset_data[, bacteria_cols], na.rm = TRUE)
  
  # return NULL if no bacteria were detected
  if(sum(bacteria_abundance) == 0) {
    return(NULL)
  }
  
  # get top 5
  top5 <- names(sort(bacteria_abundance, decreasing = TRUE)[1:10])
  
  # Prepare data
  pie_data <- data.frame(
    bacteria = names(bacteria_abundance),
    abundance = bacteria_abundance
  ) %>%
    filter(abundance > 0) %>%
    mutate(category = ifelse(bacteria %in% top5, bacteria, "Others")) %>%
    group_by(category) %>%
    summarise(total_abundance = sum(abundance)) %>%
    mutate(percentage = total_abundance / sum(total_abundance) * 100)
  
  return(pie_data)
}
# Identify the genus columns (starting at column 33 in your data)
# Adjust if your genus columns sit elsewhere in meta.data
bacteria_cols <- colnames(all_celltype_bacteria@meta.data)[14:150]


# ========== Pie chart: overall bacterial composition (Top10 + Others) ==========

# Compute total abundance per bacterial genus
total_bacteria_abundance <- colSums(all_celltype_bacteria@meta.data[, bacteria_cols], na.rm = TRUE)

# Get the top 5 bacterial genera
top10_bacteria <- names(sort(total_bacteria_abundance, decreasing = TRUE)[1:10])

# Prepare data
pie_data_overall <- data.frame(
  bacteria = names(total_bacteria_abundance),
  abundance = total_bacteria_abundance
) %>%
  mutate(category = ifelse(bacteria %in% top10_bacteria, bacteria, "Others")) %>%
  group_by(category) %>%
  summarise(total_abundance = sum(abundance)) %>%
  mutate(
    percentage = total_abundance / sum(total_abundance) * 100,
    label = paste0(category, "\n", round(percentage, 1), "%")
  ) %>%
  arrange(desc(percentage)) %>%   # ⭐ Sort by percentage in descending order
  mutate(
    category = factor(category, levels = category)  # ⭐ fix the factor order
  )
# Set colours

colors_pie <- c(
  "#223D6C",  # deep navy blue
  "#B53E2B",  # brick red
  "#E7BA52",  # muted gold
  "#408444",  # forest green
  "#431A3D",  # dark purple
  "#7A142C",  # burgundy
  
  "#5D90BA",  # steel blue
  "#91612D",  # dark brown
  "#6E568C",  # muted violet
  "#355070",  # slate blue
  "#588157",  # moss green
  "#C06C84",  # dusty rose
  "#8D6E63",  # taupe brown
  "#4F6D7A",  # blue gray
  "#6B705C",  # olive gray
  
  "#264653",  # deep teal
  "#9A8C98",  # muted lavender gray
  "#BC6C25",  # burnt orange
  "#2A9D8F",  # dark turquoise
  "#774936"   # dark cocoa brown
)

# Plot the overall pie chart
pie_data_overall <- pie_data_overall %>%
  arrange(desc(percentage)) %>%
  mutate(
    category = factor(category, levels = category),
    category_with_pct = paste0(category, " (", round(percentage, 1), "%)"),
    category_with_pct = factor(
      category_with_pct,
      levels = paste0(category, " (", round(percentage, 1), "%)")
    )
  )




library(ggplot2)
library(dplyr)
library(grid)

plot_bacteria_pie <- function(pie_data, title_name, filename_prefix){
  
  
  # sort by proportion
  pie_data <- pie_data %>%
    arrange(desc(percentage)) %>%
    mutate(
      category = factor(category, levels = category),
      category_with_pct = paste0(
        category,
        " (",
        round(percentage,1),
        "%)"
      ),
      category_with_pct = factor(
        category_with_pct,
        levels = category_with_pct
      )
    )
  
  
  # Main plot (with legend)
  p <- ggplot(
    pie_data,
    aes(
      x="",
      y=total_abundance,
      fill=category_with_pct
    )
  )+
    geom_bar(
      stat="identity",
      width=1,
      color="white",
      size=0.5
    )+
    coord_polar(
      "y",
      start=0
    )+
    theme_void()+
    theme(
      legend.position="right",
      legend.text=element_text(size=12),
      legend.title=element_text(size=12,face="bold"),
      plot.title=element_text(
        hjust=0.5,
        size=15,
        face="bold"
      )
    )+
    labs(
      title=title_name,
      fill=""
    )+
    scale_fill_manual(
      values=setNames(
        colors_pie[seq_len(nrow(pie_data))],
        levels(pie_data$category_with_pct)
      )
    )
  
  
  
  # ============================
  # 1. Extract legend
  # ============================
  
  legend <- get_legend(p)
  
  
  # ============================
  # 2. Remove the legend to get a clean pie chart
  # ============================
  
  pie_only <- p +
    theme(
      legend.position="none"
    )
  
  
  
  # save pie chart
  ggsave(
    paste0(filename_prefix,"_pie.pdf"),
    pie_only,
    width=5,
    height=5,
    dpi=300
  )
  
  
  # save legend
  ggsave(
    paste0(filename_prefix,"_legend.pdf"),
    legend,
    width=3,
    height=5,
    dpi=300
  )
  
  
  return(
    list(
      pie=pie_only,
      legend=legend
    )
  )
}

sample_ids <- c(
  "Sample 1",
  "Sample 2",
  "Sample 3",
  "Sample 4",
  "Sample 5",
  "Sample 6"
)


for(sample_id in sample_ids){
  
  pie_data <- create_pie_data(
    all_celltype_bacteria@meta.data,
    "batchid",
    sample_id
  )
  
  
  if(!is.null(pie_data)){
    
    plot_bacteria_pie(
      pie_data,
      paste("Sample:", sample_id),
      paste0(
        "PieChart_Sample_",
        gsub(" ","_",sample_id),
        ".pdf"
      )
    )
    
  }
  
}



cell_types <- c(
  "NSH",
  "T/NK cells",
  "Myeloid cells",
  "B/Plasma cells",
  "Endothelial cells",
  "Fibroblasts",
  "Mast cells"
)



for(cell_type in cell_types){
  
  
  pie_data <- create_pie_data(
    all_celltype_bacteria@meta.data,
    "main_type",
    cell_type
  )
  
  
  if(!is.null(pie_data)){
    
    
    plot_bacteria_pie(
      pie_data,
      paste("Cell Type:", cell_type),
      paste0(
        "PieChart_CellType_",
        gsub("[ /]","_",cell_type),
        ".pdf"
      )
    )
    
  }
  
}



tissues <- c(
  "Primary cervical lesion",
  "Lymph node metastasis"
)



for(tissue in tissues){
  
  
  pie_data <- create_pie_data(
    all_celltype_bacteria@meta.data,
    "Tissue",
    tissue
  )
  
  
  if(!is.null(pie_data)){
    
    
    plot_bacteria_pie(
      pie_data,
      paste("Tissue:", tissue),
      paste0(
        "PieChart_Tissue_",
        gsub(" ","_",tissue),
        ".pdf"
      )
    )
    
  }
  
}


# Functional differential analysis driven by bacteria ####################
unique(NSH_NMF$new_celltype)

subtype_map <- c(
  "NSH_1" = "NECC-S",
  "NSH_2" = "NECC-N",
  "NSH_3" = "NECC-H",
  "NSH_4" = "NECC-A",
  "NSH_5" = "CSCC"
)

NSH_NMF@meta.data$subtype_name <- subtype_map[as.character(NSH_NMF@meta.data$new_celltype)]

# Verify
table(NSH_NMF@meta.data$subtype_name)
table(NSH_NMF@meta.data$new_celltype, NSH_NMF@meta.data$subtype_name)
# Extract cell IDs
nsh_cells <- colnames(NSH_NMF)
bacteria_cells <- as.character(all_celltype_bacteria$cell_id)

# Check that all NSH_NMF cells are in the bacteria table
all(nsh_cells %in% bacteria_cells)

unique(all_celltype_bacteria$cell_id)

match_result <- nsh_cells %in% bacteria_cells

cat("NSH_NMF total cells: ", length(nsh_cells), "\n")
cat("Successfully matched: ", sum(match_result), "\n")
cat("Unmatched: ", sum(!match_result), "\n")
cat("Match rate: ", round(mean(match_result) * 100, 2), "%\n")



# Extract the bacteria-related column names
bacteria_cols <- colnames(all_celltype_bacteria@meta.data)[14:153]

# Create a temporary data frame with cell_id as row names
bacteria_data <- all_celltype_bacteria@meta.data[, bacteria_cols]

rownames(bacteria_data) <- all_celltype_bacteria$cell_id

# Match by cell names (colnames) of NSH_NMF and add the data
NSH_NMF@meta.data[, bacteria_cols] <- bacteria_data[colnames(NSH_NMF), ]

# Verify
dim(NSH_NMF@meta.data)
head(NSH_NMF@meta.data[, c("new_celltype", "Pseudomonas", "Staphylococcus")])

unique(NSH_NMF$subtype_name)

unique(NSH_NMF$new_celltype)

if ("total_bacteria" %in% colnames(NSH_NMF@meta.data)) {
  # compute total bacterial abundance per cell
  cells_with_bacteria <- sum(NSH_NMF$total_bacteria > 0, na.rm = TRUE)
  total_cells <- sum(!is.na(NSH_NMF$total_bacteria))
  
  proportion <- cells_with_bacteria / total_cells
  
  cat("Total cells:", total_cells, "\n")
  cat("Bacteria-positive cells:", cells_with_bacteria, "\n")
  cat("Bacteria-positive proportion:", round(proportion * 100, 2), "%\n")
}

# Method 2: if there is no total_bacteria column, sum all bacteria columns
bacteria_cols <- colnames(NSH_NMF@meta.data)[7:143]

# Compute total bacterial abundance per cell
NSH_NMF$bacteria_sum <- rowSums(NSH_NMF@meta.data[, bacteria_cols], na.rm = TRUE)

# Count bacteria-positive cells
cells_with_bacteria <- sum(NSH_NMF$bacteria_sum > 0, na.rm = TRUE)
total_cells <- nrow(NSH_NMF@meta.data)

proportion <- cells_with_bacteria / total_cells

cat("\n=== Overall bacteria-positive proportion ===\n")
cat("Total cells:", total_cells, "\n")
cat("Bacteria-positive cells:", cells_with_bacteria, "\n")
cat("Proportion bacteria-positive:", round(proportion * 100, 2), "%\n\n")

# Fraction of bacteria-positive cells per subtype
cat("=== Bacteria-positive proportion per subtype ===\n")
bacteria_by_subtype_prop <- NSH_NMF@meta.data %>%
  group_by(subtype_name) %>%
  summarise(
    total_cells = n(),
    cells_with_bacteria = sum(bacteria_sum > 0, na.rm = TRUE),
    proportion = round(cells_with_bacteria / total_cells * 100, 2)
  )

print(bacteria_by_subtype_prop)

# Inspect mean abundance of the dominant bacteria in each subtype
library(dplyr)

# Extract the bacterial column names (assumed columns 14-153, excluding summary columns such as total_bacteria)
bacteria_cols <- colnames(NSH_NMF@meta.data)[7:143]  # exclude the trailing total/status columns


# Check the cell count and bacterial data for each subtype
table(NSH_NMF$subtype_name)

# Check how many cells in each subtype have bacterial data (not all NA)
sapply(unique(NSH_NMF$subtype_name), function(subtype) {
  subtype_cells <- NSH_NMF@meta.data[NSH_NMF$subtype_name == subtype, ]
  sum(!is.na(subtype_cells[, bacteria_cols[1]]))  # count non-NA values in the first bacteria column
})

# Recompute with na.rm = TRUE
bacteria_by_subtype <- NSH_NMF@meta.data %>%
  group_by(subtype_name) %>%
  summarise(across(all_of(bacteria_cols), ~mean(., na.rm = TRUE), .names = "{.col}"))

print(bacteria_by_subtype)

# Recompute the top 10 with na.rm = TRUE
top_bacteria_per_subtype <- lapply(unique(NSH_NMF$subtype_name), function(subtype) {
  subtype_data <- NSH_NMF@meta.data[NSH_NMF$subtype_name == subtype, bacteria_cols]
  avg_abundance <- colMeans(subtype_data, na.rm = TRUE)
  
  # filter out NaN values (all-NA columns produce NaN)
  avg_abundance <- avg_abundance[!is.nan(avg_abundance)]
  
  if (length(avg_abundance) > 0) {
    top10 <- sort(avg_abundance, decreasing = TRUE)[1:min(10, length(avg_abundance))]
    data.frame(
      subtype = subtype,
      bacteria = names(top10),
      avg_abundance = as.numeric(top10),
      stringsAsFactors = FALSE
    )
  } else {
    data.frame(
      subtype = subtype,
      bacteria = NA,
      avg_abundance = NA,
      stringsAsFactors = FALSE
    )
  }
})

top_bacteria_df <- do.call(rbind, top_bacteria_per_subtype)
print(top_bacteria_df)

# Show only subtypes that have data
top_bacteria_df_clean <- top_bacteria_df[!is.na(top_bacteria_df$bacteria), ]

print(top_bacteria_df_clean)

saveRDS(NSH_NMF,file = "NSH_NMF.rds")
# NSH bar chart ############

bacteria_cols <- colnames(NSH_NMF@meta.data)[7:143]

NSH_NMF$bacteria_sum <- rowSums(NSH_NMF@meta.data[, bacteria_cols], na.rm = TRUE)

unique(NSH_NMF$bacteria_sum)


NSH_NMF$bacteria_status <- ifelse(NSH_NMF$bacteria_sum > 0,
                                  "Bacteria-positive",
                                  "Bacteria-free")


# Ensure bacteria_status is a factor
NSH_NMF$bacteria_status <- factor(NSH_NMF$bacteria_status,
                                  levels = c("Bacteria-positive", "Bacteria-free"))

# Check data
table(NSH_NMF$bacteria_status)
table(NSH_NMF$subtype_name, NSH_NMF$bacteria_status)

# Summarize bacterial status per subtype
subtype_bacteria_stat <- NSH_NMF@meta.data %>%
  group_by(subtype_name, bacteria_status) %>%
  summarise(cell_count = n(), .groups = 'drop') %>%
  group_by(subtype_name) %>%
  mutate(total_cells = sum(cell_count),
         percentage = cell_count / total_cells * 100) %>%
  ungroup()

# Plot a stacked bar chart
p1 <- ggplot(subtype_bacteria_stat, aes(x = reorder(subtype_name, -percentage),
                                        y = percentage,
                                        fill = bacteria_status)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 15, color = "black"),
        axis.text.y = element_text(size = 11, color = "black"),
        axis.title = element_text(size = 12, face = "bold"),
        legend.position = "top",
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        panel.grid.major.y = element_line(color = "grey90", linetype = "dashed")) +
  labs(title = "Bacterial Detection Status Across Cell Subtypes",
       x = "Cell Subtype",
       y = "Percentage of Cells (%)") +
  scale_fill_manual(values = c("Bacteria-positive" = "#223D6C", "Bacteria-free" = "#B53E2B"))

print(p1)

ggsave(p1, filename = "Figure_NSHSubtype_Bacteria.pdf", width = 7, height = 5, dpi = 500)



# Pie chart of bacteria for the 5 NSH subgroups ############
bacteria_cols <- colnames(NSH_NMF@meta.data)[7:143]




sample_ids <- c(
  "NECC-S",
  "NECC-N",
  "NECC-H",
  "NECC-A",
  "CSCC"
)


for(sample_id in sample_ids){
  
  pie_data <- create_pie_data(
    NSH_NMF@meta.data,
    "subtype_name",
    sample_id
  )
  
  
  if(!is.null(pie_data)){
    
    plot_bacteria_pie(
      pie_data,
      paste("Sample:", sample_id),
      paste0(
        "PieChart_Sample_",
        gsub(" ","_",sample_id),
        ".pdf"
      )
    )
    
  }
  
}
NSH_NMF <- NSH_NMF_bacteria

# Differential analysis of bacterial functions across NSH subtypes #######
## Group by NSH bacterial status without distinguishing individual bacteria#########
unique(NSH_NMF$bacteria_status)

# Check the grouping results
table(NSH_NMF$bacteria_status)

# Extract CSCC cells
NSH_CSCC <- subset(
  NSH_NMF,
  subset = subtype_name == "CSCC"
)

# Extract NECC-S cells
NECC_S <- subset(
  NSH_NMF,
  subset = subtype_name == "NECC-S"
)


Idents(NSH_NMF) <- "bacteria_status"


saveRDS(NSH_NMF,file = "NSH_NMF_bacteria.rds")

### All bacteria_NSH_CSCC pathway enrichment########

library(BiocParallel)

param <- MulticoreParam(workers = 8)

table(NSH_CSCC$bacteria_status)

pancreas_NSH_CSCC <- RunDEtest(
  srt = NSH_CSCC,
  group_by = "bacteria_status",
  fc.threshold = 1,
  only.pos = FALSE,
  BPPARAM = param
)


VolcanoPlot(srt = pancreas_NSH_CSCC, group_by = "bacteria_status")

bpp <- SnowParam(
  workers = 10,
  type = "SOCK",
  stop.on.error = TRUE
)


pathway <- c("GO_BP","KEGG","WikiPathway")


pancreas_NSH_CSCC <- RunEnrichment(
  srt = pancreas_NSH_CSCC, 
  group_by = "bacteria_status", 
  db = pathway, 
  species = "Homo_sapiens",
  DE_threshold = "avg_log2FC > log2(1) & p_val_adj < 0.05",
  BPPARAM = bpp
)


# Enrichment analysis of the Bacteria-free group
P1_free_CSCC <- EnrichmentPlot(
  srt = pancreas_NSH_CSCC, 
  db = "GO_BP",
  group_by = "bacteria_status", 
  group_use = "Bacteria-free",
  plot_type = "bar",
  topTerm = 10, 
  theme_args = list(
    axis.text.y = element_text(size = 15)
  )
)

P2_free_CSCC <- EnrichmentPlot(
  srt = pancreas_NSH_CSCC, 
  db = "KEGG",
  group_by = "bacteria_status", 
  group_use = "Bacteria-free",
  plot_type = "bar",
  topTerm = 10, 
  theme_args = list(
    axis.text.y = element_text(size = 15)
  )
)

P3_free_CSCC <- EnrichmentPlot(
  srt = pancreas_NSH_CSCC, 
  db = "WikiPathway",
  group_by = "bacteria_status", 
  group_use = "Bacteria-free",
  plot_type = "bar",
  topTerm = 10, 
  theme_args = list(
    axis.text.y = element_text(size = 15)
  )
)



P2_positive_CSCC <- EnrichmentPlot(
  srt = pancreas_NSH_CSCC, 
  db = "KEGG",
  group_by = "bacteria_status", 
  group_use = "Bacteria-positive",
  plot_type = "bar",
  topTerm = 10, 
  theme_args = list(
    axis.text.y = element_text(size = 15)
  )
)


bpp_gsea <- SnowParam(workers = 40, type = "SOCK", stop.on.error = TRUE)

pancreas_sub <- RunGSEA(
  srt = pancreas_NSH_CSCC,
  group_by = "bacteria_status",
  db = "KEGG",
  species = "Homo_sapiens",
  DE_threshold = "p_val_adj < 0.05",
  BPPARAM = bpp_gsea
)

?GSEAPlot
GSEAPlot(
  srt = pancreas_sub,
  db = "KEGG",
  group_by = "bacteria_status",
  group_use = "Bacteria-positive",
  id_use = "hsa04657"
)

kegg_ids <- c(
  "hsa04620", # Toll-like receptor
  "hsa04621", # NOD-like receptor
  "hsa04622", # RIG-I-like receptor
  "hsa04623", # Cytosolic DNA-sensing
  "hsa04625", # C-type lectin receptor
  "hsa04657", # IL-17 signaling
  "hsa04145", # Phagosome
  "hsa04142", # Lysosome
  "hsa05132", # Salmonella infection
  "hsa05150", # Staphylococcus aureus infection
  "hsa05152", # Tuberculosis
  "hsa05165"  # Human papillomavirus infection
)

# Inspect the tool data stored in the object
names(pancreas_sub@tools)

# Inspect the structure of the GSEA results
str(pancreas_sub@tools, max.level = 2)

# Save the Bacteria-free group plots
ggsave(P1_free_CSCC, filename = "Figure_NSH_CSCC_Bacteria_free_GO_BP.pdf", 
       width = 8, height = 4, dpi = 500)

ggsave(P2_free_CSCC, filename = "Figure_NSH_CSCC_Bacteria_free_KEGG.pdf", 
       width = 8, height = 4, dpi = 500)

ggsave(P3_free_CSCC, filename = "Figure_NSH_CSCC_Bacteria_free_WikiPathway.pdf", 
       width = 8, height = 4, dpi = 500)


ggsave(P2_positive_CSCC, filename = "Figure_NSH_CSCC_Bacteria_positive_KEGG.pdf", 
       width = 8, height = 4, dpi = 500)









### All bacteria_NSH_S pathway enrichment############
pancreas_NECC_S <- RunDEtest(
  srt = NECC_S,
  group_by = "bacteria_status",
  fc.threshold = 1,
  only.pos = FALSE,
  BPPARAM = param)

VolcanoPlot(srt = pancreas_NECC_S, group_by = "bacteria_status")

library(BiocParallel)

bpp <- SnowParam(
  workers = 10,
  type = "SOCK",
  stop.on.error = TRUE
)


pathway <- c("GO_BP","KEGG","WikiPathway")

pancreas_NECC_S <- RunEnrichment(
  srt = pancreas_NECC_S, 
  group_by = "bacteria_status", 
  db = pathway, 
  species = "Homo_sapiens",
  DE_threshold = "avg_log2FC > log2(1) & p_val_adj < 0.05",
  BPPARAM = bpp
)

unique(NECC_S$bacteria_status)


# Enrichment analysis of the Negative group
P1_negative_S <- EnrichmentPlot(
  srt = pancreas_NECC_S, 
  db = "GO_BP",
  group_by = "bacteria_status", 
  group_use = "Bacteria-free",
  plot_type = "bar",
  topTerm = 10, 
  theme_args = list(
    axis.text.y = element_text(size = 15)
  )
)

P2_negative_S <- EnrichmentPlot(
  srt = pancreas_NECC_S, 
  db = "KEGG",
  group_by = "bacteria_status", 
  group_use = "Bacteria-free",
  plot_type = "bar",
  topTerm = 10, 
  theme_args = list(
    axis.text.y = element_text(size = 15)
  )
)

P3_negative_S <- EnrichmentPlot(
  srt = pancreas_NECC_S, 
  db = "WikiPathway",
  group_by = "bacteria_status", 
  group_use = "Bacteria-free",
  plot_type = "bar",
  topTerm = 10, 
  theme_args = list(
    axis.text.y = element_text(size = 15)
  )
)

# Enrichment analysis of the Positive group
P1_positive_S <- EnrichmentPlot(
  srt = pancreas_NECC_S, 
  db = "GO_BP",
  group_by = "bacteria_status", 
  group_use = "Bacteria-positive",
  plot_type = "bar",
  topTerm = 10, 
  theme_args = list(
    axis.text.y = element_text(size = 15)
  )
)

P2_positive_S <- EnrichmentPlot(
  srt = pancreas_NECC_S, 
  db = "KEGG",
  group_by = "bacteria_status", 
  group_use = "Bacteria-positive",
  plot_type = "bar",
  topTerm = 10, 
  theme_args = list(
    axis.text.y = element_text(size = 15)
  )
)

P3_positive_S <- EnrichmentPlot(
  srt = pancreas_NECC_S, 
  db = "WikiPathway",
  group_by = "bacteria_status", 
  group_use = "Bacteria-positive",
  plot_type = "bar",
  topTerm = 10, 
  theme_args = list(
    axis.text.y = element_text(size = 15)
  )
)

# Save the Negative group plots
ggsave(P1_negative_S, filename = "Figure_NECC_S_Bacteria-Negative_GO_BP.pdf", 
       width = 8, height = 4, dpi = 500)

ggsave(P2_negative_S, filename = "Figure_NECC_S_Bacteria-Negative_KEGG.pdf", 
       width = 8, height = 4, dpi = 500)

ggsave(P3_negative_S, filename = "Figure_NECC_S_Bacteria-Negative_WikiPathway.pdf", 
       width = 8, height = 4, dpi = 500)

# Save the Positive group plots
ggsave(P1_positive_S, filename = "Figure_NECC_S_Bacteria-positive_GO_BP.pdf", 
       width = 8, height = 4, dpi = 500)

ggsave(P2_positive_S, filename = "Figure_NECC_S_Bacteria-positive_KEGG.pdf", 
       width = 8, height = 4, dpi = 500)

ggsave(P3_positive_S, filename = "Figure_NECC_S_Bacteria-positive_WikiPathway.pdf", 
       width = 8, height = 4, dpi = 500)

## Bacterium 1: Ureaplasma_status ###########


table(NSH_NMF$Ureaplasma)

unique(NSH_NMF$Ureaplasma)

NSH_NMF$Ureaplasma[is.na(NSH_NMF$Ureaplasma)] <- 0

unique(all_celltype_bacteria$Ureaplasma)

colnames(NSH_NMF@meta.data)


NSH_NMF$Ureaplasma_status <- ifelse(
  NSH_NMF$Ureaplasma > 0,
  "Positive",
  "Negative"
)

# Convert to factor
NSH_NMF$Ureaplasma_status <- factor(
  NSH_NMF$Ureaplasma_status,
  levels = c("Negative", "Positive")
)

# Check the grouping results
table(NSH_NMF$Ureaplasma_status)
table(all_celltype_bacteria$main_type)

subset(NSH_NMF,subtype_name=)

table(NSH_NMF$subtype_name)

# Extract CSCC cells
NSH_CSCC <- subset(
  NSH_NMF,
  subset = subtype_name == "CSCC"
)

# Extract NECC-S cells
NECC_S <- subset(
  NSH_NMF,
  subset = subtype_name == "NECC-S"
)


Idents(NSH_NMF) <- "Ureaplasma_status"

### Ureaplasma_NSH_CSCC pathway enrichment########




library(BiocParallel)

param <- MulticoreParam(workers = 8)

pancreas_NSH_CSCC <- RunDEtest(
  srt = NSH_CSCC,
  group_by = "Ureaplasma_status",
  fc.threshold = 1,
  only.pos = FALSE,
  BPPARAM = param
)

VolcanoPlot(srt = pancreas_NSH_CSCC, group_by = "Ureaplasma_status")

library(BiocParallel)

bpp <- SnowParam(
  workers = 10,
  type = "SOCK",
  stop.on.error = TRUE
)


pathway <- c("GO_BP","KEGG","WikiPathway")


pancreas_NSH_CSCC <- RunEnrichment(
  srt = pancreas_NSH_CSCC, 
  group_by = "Ureaplasma_status", 
  db = pathway, 
  species = "Homo_sapiens",
  DE_threshold = "avg_log2FC > log2(1) & p_val_adj < 0.05",
  BPPARAM = bpp
)


P1 <- EnrichmentPlot(
  srt = pancreas_NSH_CSCC, 
  db = "GO_BP",
  group_by = "Ureaplasma_status", 
  group_use = c("Negative", "Positive"),
  plot_type = "bar",
  topTerm = 10
)

P2 <- EnrichmentPlot(
  srt = pancreas_NSH_CSCC, 
  db = "KEGG",
  group_by = "Ureaplasma_status", 
  group_use = c("Negative", "Positive"),
  plot_type = "bar",
  topTerm = 10
)

P3 <- EnrichmentPlot(
  srt = pancreas_NSH_CSCC, 
  db = "WikiPathway",
  group_by = "Ureaplasma_status", 
  group_use = c("Negative", "Positive"),
  plot_type = "bar",
  topTerm = 10
)

ggsave(P1, filename = "Figure_NSH_CSCC_Ureaplasma_GO_BP.pdf", 
       width = 15, height = 5, dpi = 500)

ggsave(P2, filename = "Figure_NSH_CSCC_Ureaplasma_KEGG.pdf", 
       width = 15, height = 5, dpi = 500)

ggsave(P3, filename = "Figure_NSH_CSCC_Ureaplasma_WikiPathway.pdf", 
       width = 15, height = 5, dpi = 500)


### Ureaplasma_NSH_S pathway enrichment############
pancreas_NECC_S <- RunDEtest(
  srt = NECC_S,
  group_by = "Ureaplasma_status",
  fc.threshold = 1,
  only.pos = FALSE,
  BPPARAM = param)

VolcanoPlot(srt = pancreas_NECC_S, group_by = "Ureaplasma_status")

library(BiocParallel)

bpp <- SnowParam(
  workers = 10,
  type = "SOCK",
  stop.on.error = TRUE
)


pathway <- c("GO_BP","KEGG","WikiPathway")

pancreas_NECC_S <- RunEnrichment(
  srt = pancreas_NECC_S, 
  group_by = "Ureaplasma_status", 
  db = pathway, 
  species = "Homo_sapiens",
  DE_threshold = "avg_log2FC > log2(1) & p_val_adj < 0.05",
  BPPARAM = bpp
)


P1 <- EnrichmentPlot(
  srt = pancreas_NECC_S, 
  db = "GO_BP",
  group_by = "Ureaplasma_status", 
  group_use = c("Negative", "Positive"),
  plot_type = "bar",
  topTerm = 10
)

P2 <- EnrichmentPlot(
  srt = pancreas_NECC_S, 
  db = "KEGG",
  group_by = "Ureaplasma_status", 
  group_use = c("Negative", "Positive"),
  plot_type = "bar",
  topTerm = 10
)

P3 <- EnrichmentPlot(
  srt = pancreas_NECC_S, 
  db = "WikiPathway",
  group_by = "Ureaplasma_status", 
  group_use = c("Negative", "Positive"),
  plot_type = "bar",
  topTerm = 10
)

ggsave(P1, filename = "Figure_NECC_S_Ureaplasma_GO_BP.pdf", 
       width = 15, height = 5, dpi = 500)

ggsave(P2, filename = "Figure_NECC_S_Ureaplasma_KEGG.pdf", 
       width = 15, height = 5, dpi = 500)

ggsave(P3, filename = "Figure_NECC_S_Ureaplasma_WikiPathway.pdf", 
       width = 15, height = 5, dpi = 500)

#  Bar plot of T cell subtypes ############

nsh_cells <- colnames(T_subset_new)
bacteria_cells <- as.character(all_celltype_bacteria$cell_id)

# Check that all T_subset_new cells are in the bacteria table
all(nsh_cells %in% bacteria_cells)

unique(all_celltype_bacteria$cell_id)

match_result <- nsh_cells %in% bacteria_cells

cat("T_subset_new total cells: ", length(nsh_cells), "\n")
cat("Successfully matched: ", sum(match_result), "\n")
cat("Unmatched: ", sum(!match_result), "\n")
cat("Match rate: ", round(mean(match_result) * 100, 2), "%\n")

# Extract the bacteria-related column names
bacteria_cols <- colnames(all_celltype_bacteria@meta.data)[14:153]

# Create a temporary data frame with cell_id as row names
bacteria_data <- all_celltype_bacteria@meta.data[, bacteria_cols]

rownames(bacteria_data) <- all_celltype_bacteria$cell_id

# Match by cell names (colnames) of T_subset_new and add the data
T_subset_new@meta.data[, bacteria_cols] <- bacteria_data[colnames(T_subset_new), ]

colnames(T_subset_new@meta.data)


bacteria_cols <- colnames(T_subset_new@meta.data)[36:172]

T_subset_new$bacteria_sum <- rowSums(T_subset_new@meta.data[, bacteria_cols], na.rm = TRUE)

unique(T_subset_new$bacteria_sum)


T_subset_new$bacteria_status <- ifelse(T_subset_new$bacteria_sum > 0,
                                       "Bacteria-positive",
                                       "Bacteria-free")


# Ensure bacteria_status is a factor
T_subset_new$bacteria_status <- factor(T_subset_new$bacteria_status,
                                       levels = c("Bacteria-positive", "Bacteria-free"))

# Check data
table(T_subset_new$bacteria_status)
table(T_subset_new$subtype, T_subset_new$bacteria_status)

# Summarize bacterial status per subtype
subtype_bacteria_stat <- T_subset_new@meta.data %>%
  group_by(subtype, bacteria_status) %>%
  summarise(cell_count = n(), .groups = 'drop') %>%
  group_by(subtype) %>%
  mutate(total_cells = sum(cell_count),
         percentage = cell_count / total_cells * 100) %>%
  ungroup()

# Plot a stacked bar chart
p1 <- ggplot(subtype_bacteria_stat, aes(x = reorder(subtype, -percentage),
                                        y = percentage,
                                        fill = bacteria_status)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 15, color = "black"),
        axis.text.y = element_text(size = 11, color = "black"),
        axis.title = element_text(size = 12, face = "bold"),
        legend.position = "top",
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        panel.grid.major.y = element_line(color = "grey90", linetype = "dashed")) +
  labs(title = "Bacterial Detection Status Across Cell Subtypes",
       x = "Cell Subtype",
       y = "Percentage of Cells (%)") +
  scale_fill_manual(values = c("Bacteria-positive" = "#223D6C", "Bacteria-free" = "#B53E2B"))

print(p1)

ggsave(p1, filename = "Figure_TSubtype_Bacteria.pdf", width = 7, height = 5, dpi = 500)

## T cell functional gene dot plot ############
# Compare functional gene expression by bacterial detection status within three T cell subtypes (descriptive dotplot, not a significance test).
# Run from the Space directory: Rscript Tcell_Bacteria_Function_Dotplot.R
# Optional: Rscript Tcell_Bacteria_Function_Dotplot.R <T_subset_new.rds containing bacteria_status>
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

## T cell pathway enrichment ##################

# Bacteria-positive vs -negative enrichment in the three T cell subtypes

# Analyzed subtypes: IL7R Naive T, GNLY Cytotoxic T, FOXP3 Treg
# Grouping: bacteria_status (Bacteria-positive vs Bacteria-free)


library(BiocParallel)
library(ggplot2)

# Set parallel parameters
bpp <- SnowParam(
  workers = 10,
  type = "SOCK",
  stop.on.error = TRUE
)

# Define the pathway database to analyze
pathway <- c("GO_BP", "KEGG", "WikiPathway")

# Check data
cat("============================================\n")
cat("T cell subtype distribution:\n")
print(table(T_subset_new$subtype))
cat("\nBacterial status distribution:\n")
print(table(T_subset_new$bacteria_status))
cat("============================================\n\n")


# 1. IL7R Naive T cell analysis #####


cat("Starting analysis: IL7R Naive T\n")

# Extract IL7R naive T cells
IL7R_T <- subset(
  T_subset_new,
  subset = subtype == "IL7R Naive T"
)

cat("  Cell count:", ncol(IL7R_T), "\n")
cat("  Bacteria-positive:", sum(IL7R_T$bacteria_status == "Bacteria-positive"), "\n")
cat("  Bacteria-free:", sum(IL7R_T$bacteria_status == "Bacteria-free"), "\n\n")

# Differential expression analysis
IL7R_T <- RunDEtest(
  srt = IL7R_T,
  group_by = "bacteria_status",
  fc.threshold = 1,
  only.pos = FALSE,
  BPPARAM = bpp
)

# Volcano plot - skipped (in case of errors)
tryCatch({
  p_volcano_IL7R <- VolcanoPlot(
    srt = IL7R_T,
    group_by = "bacteria_status"
  )
  ggsave(p_volcano_IL7R,
         filename = "Figure_IL7R_T_bacteria_volcano.pdf",
         width = 8, height = 6, dpi = 500)
}, error = function(e) {
  cat("  Warning: failed to generate the volcano plot, skipping this step\n")
  cat("  Error message:", e$message, "\n")
})

# Enrichment analysis
IL7R_T <- RunEnrichment(
  srt = IL7R_T,
  group_by = "bacteria_status",
  db = pathway,
  species = "Homo_sapiens",
  DE_threshold = "avg_log2FC > log2(1) & p_val_adj < 0.05",
  BPPARAM = bpp
)

# Plot enrichment - Bacteria-free group
P1_IL7R_free <- EnrichmentPlot(
  srt = IL7R_T,
  db = "GO_BP",
  group_by = "bacteria_status",
  group_use = "Bacteria-free",
  plot_type = "bar",
  topTerm = 10, 
  theme_args = list(
    axis.text.y = element_text(size = 15)
  )
)

P2_IL7R_free <- EnrichmentPlot(
  srt = IL7R_T,
  db = "KEGG",
  group_by = "bacteria_status",
  group_use = "Bacteria-free",
  plot_type = "bar",
  topTerm = 10, 
  theme_args = list(
    axis.text.y = element_text(size = 15)
  )
)

P3_IL7R_free <- EnrichmentPlot(
  srt = IL7R_T,
  db = "WikiPathway",
  group_by = "bacteria_status",
  group_use = "Bacteria-free",
  plot_type = "bar",
  topTerm = 10, 
  theme_args = list(
    axis.text.y = element_text(size = 15)
  )
)

# Plot enrichment - Bacteria-positive group
P1_IL7R_pos <- EnrichmentPlot(
  srt = IL7R_T,
  db = "GO_BP",
  group_by = "bacteria_status",
  group_use = "Bacteria-positive",
  plot_type = "bar",
  topTerm = 10, 
  theme_args = list(
    axis.text.y = element_text(size = 15)
  )
)

P2_IL7R_pos <- EnrichmentPlot(
  srt = IL7R_T,
  db = "KEGG",
  group_by = "bacteria_status",
  group_use = "Bacteria-positive",
  plot_type = "bar",
  topTerm = 10, 
  theme_args = list(
    axis.text.y = element_text(size = 15)
  )
)

P3_IL7R_pos <- EnrichmentPlot(
  srt = IL7R_T,
  db = "WikiPathway",
  group_by = "bacteria_status",
  group_use = "Bacteria-positive",
  plot_type = "bar",
  topTerm = 10, 
  theme_args = list(
    axis.text.y = element_text(size = 15)
  )
)

# Save images
ggsave(P1_IL7R_free,
       filename = "Figure_IL7R_T_Bacteria_free_GO_BP.pdf",
       width = 8, height = 4, dpi = 500)
ggsave(P2_IL7R_free,
       filename = "Figure_IL7R_T_Bacteria_free_KEGG.pdf",
       width = 8, height = 4, dpi = 500)
ggsave(P3_IL7R_free,
       filename = "Figure_IL7R_T_Bacteria_free_WikiPathway.pdf",
       width = 8, height = 4, dpi = 500)

ggsave(P1_IL7R_pos,
       filename = "Figure_IL7R_T_Bacteria_positive_GO_BP.pdf",
       width = 8, height = 4, dpi = 500)
ggsave(P2_IL7R_pos,
       filename = "Figure_IL7R_T_Bacteria_positive_KEGG.pdf",
       width = 8, height = 4, dpi = 500)
ggsave(P3_IL7R_pos,
       filename = "Figure_IL7R_T_Bacteria_positive_WikiPathway.pdf",
       width = 8, height = 4, dpi = 500)

cat("IL7R Naive T analysis complete!\n\n")


## 2. GNLY Cytotoxic T cell analysis#####


cat("Starting analysis: GNLY Cytotoxic T\n")

# Extract GNLY cytotoxic T cells
GNLY_T <- subset(
  T_subset_new,
  subset = subtype == "GNLY Cytotoxic T"
)

cat("  Cell count:", ncol(GNLY_T), "\n")
cat("  Bacteria-positive:", sum(GNLY_T$bacteria_status == "Bacteria-positive"), "\n")
cat("  Bacteria-free:", sum(GNLY_T$bacteria_status == "Bacteria-free"), "\n\n")

# Differential expression analysis
GNLY_T <- RunDEtest(
  srt = GNLY_T,
  group_by = "bacteria_status",
  fc.threshold = 1,
  only.pos = FALSE,
  BPPARAM = bpp
)

# Volcano plot - skipped (in case of errors)
tryCatch({
  p_volcano_GNLY <- VolcanoPlot(
    srt = GNLY_T,
    group_by = "bacteria_status"
  )
  ggsave(p_volcano_GNLY,
         filename = "Figure_GNLY_T_bacteria_volcano.pdf",
         width = 8, height = 6, dpi = 500)
}, error = function(e) {
  cat("  Warning: failed to generate the volcano plot, skipping this step\n")
  cat("  Error message:", e$message, "\n")
})

# Enrichment analysis
GNLY_T <- RunEnrichment(
  srt = GNLY_T,
  group_by = "bacteria_status",
  db = pathway,
  species = "Homo_sapiens",
  DE_threshold = "avg_log2FC > log2(1) & p_val_adj < 0.05",
  BPPARAM = bpp, 
  theme_args = list(
    axis.text.y = element_text(size = 15)
  )
)

# Plot enrichment - Bacteria-free group
P1_GNLY_free <- EnrichmentPlot(
  srt = GNLY_T,
  db = "GO_BP",
  group_by = "bacteria_status",
  group_use = "Bacteria-free",
  plot_type = "bar",
  topTerm = 10, 
  theme_args = list(
    axis.text.y = element_text(size = 15)
  )
)

P2_GNLY_free <- EnrichmentPlot(
  srt = GNLY_T,
  db = "KEGG",
  group_by = "bacteria_status",
  group_use = "Bacteria-free",
  plot_type = "bar",
  topTerm = 10, 
  theme_args = list(
    axis.text.y = element_text(size = 15)
  )
)

P3_GNLY_free <- EnrichmentPlot(
  srt = GNLY_T,
  db = "WikiPathway",
  group_by = "bacteria_status",
  group_use = "Bacteria-free",
  plot_type = "bar",
  topTerm = 10, 
  theme_args = list(
    axis.text.y = element_text(size = 15)
  )
)

# Plot enrichment - Bacteria-positive group
P1_GNLY_pos <- EnrichmentPlot(
  srt = GNLY_T,
  db = "GO_BP",
  group_by = "bacteria_status",
  group_use = "Bacteria-positive",
  plot_type = "bar",
  topTerm = 10, 
  theme_args = list(
    axis.text.y = element_text(size = 15)
  )
)

P2_GNLY_pos <- EnrichmentPlot(
  srt = GNLY_T,
  db = "KEGG",
  group_by = "bacteria_status",
  group_use = "Bacteria-positive",
  plot_type = "bar",
  topTerm = 10, 
  theme_args = list(
    axis.text.y = element_text(size = 15)
  )
)

P3_GNLY_pos <- EnrichmentPlot(
  srt = GNLY_T,
  db = "WikiPathway",
  group_by = "bacteria_status",
  group_use = "Bacteria-positive",
  plot_type = "bar",
  topTerm = 10, 
  theme_args = list(
    axis.text.y = element_text(size = 15)
  )
)

# Save images
ggsave(P1_GNLY_free,
       filename = "Figure_GNLY_T_Bacteria_free_GO_BP.pdf",
       width = 8, height = 4, dpi = 500)
ggsave(P2_GNLY_free,
       filename = "Figure_GNLY_T_Bacteria_free_KEGG.pdf",
       width = 8, height = 4, dpi = 500)
ggsave(P3_GNLY_free,
       filename = "Figure_GNLY_T_Bacteria_free_WikiPathway.pdf",
       width = 8, height = 4, dpi = 500)

ggsave(P1_GNLY_pos,
       filename = "Figure_GNLY_T_Bacteria_positive_GO_BP.pdf",
       width = 8, height = 4, dpi = 500)
ggsave(P2_GNLY_pos,
       filename = "Figure_GNLY_T_Bacteria_positive_KEGG.pdf",
       width = 8, height = 4, dpi = 500)
ggsave(P3_GNLY_pos,
       filename = "Figure_GNLY_T_Bacteria_positive_WikiPathway.pdf",
       width = 8, height = 4, dpi = 500)

cat("GNLY Cytotoxic T analysis complete!\n\n")


## 3. FOXP3 Treg cell analysis#####


cat("Starting analysis: FOXP3 Treg\n")

# Extract FOXP3 Treg cells
FOXP3_Treg <- subset(
  T_subset_new,
  subset = subtype == "FOXP3 Treg"
)

cat("  Cell count:", ncol(FOXP3_Treg), "\n")
cat("  Bacteria-positive:", sum(FOXP3_Treg$bacteria_status == "Bacteria-positive"), "\n")
cat("  Bacteria-free:", sum(FOXP3_Treg$bacteria_status == "Bacteria-free"), "\n\n")

# Differential expression analysis
FOXP3_Treg <- RunDEtest(
  srt = FOXP3_Treg,
  group_by = "bacteria_status",
  fc.threshold = 1,
  only.pos = FALSE,
  BPPARAM = bpp
)

# Volcano plot - skipped (in case of errors)
tryCatch({
  p_volcano_FOXP3 <- VolcanoPlot(
    srt = FOXP3_Treg,
    group_by = "bacteria_status"
  )
  ggsave(p_volcano_FOXP3,
         filename = "Figure_FOXP3_Treg_bacteria_volcano.pdf",
         width = 8, height = 6, dpi = 500)
}, error = function(e) {
  cat("  Warning: failed to generate the volcano plot, skipping this step\n")
  cat("  Error message:", e$message, "\n")
})

# Enrichment analysis
FOXP3_Treg <- RunEnrichment(
  srt = FOXP3_Treg,
  group_by = "bacteria_status",
  db = pathway,
  species = "Homo_sapiens",
  DE_threshold = "avg_log2FC > log2(1) & p_val_adj < 0.05",
  BPPARAM = bpp, 
  theme_args = list(
    axis.text.y = element_text(size = 15)
  )
)


# Plot enrichment - Bacteria-positive group
P1_FOXP3_pos <- EnrichmentPlot(
  srt = FOXP3_Treg,
  db = "GO_BP",
  group_by = "bacteria_status",
  group_use = "Bacteria-positive",
  plot_type = "bar",
  topTerm = 10, 
  theme_args = list(
    axis.text.y = element_text(size = 15)
  )
)

P2_FOXP3_pos <- EnrichmentPlot(
  srt = FOXP3_Treg,
  db = "KEGG",
  group_by = "bacteria_status",
  group_use = "Bacteria-positive",
  plot_type = "bar",
  topTerm = 10, 
  theme_args = list(
    axis.text.y = element_text(size = 15)
  )
)

P3_FOXP3_pos <- EnrichmentPlot(
  srt = FOXP3_Treg,
  db = "WikiPathway",
  group_by = "bacteria_status",
  group_use = "Bacteria-positive",
  plot_type = "bar",
  topTerm = 10, 
  theme_args = list(
    axis.text.y = element_text(size = 15)
  )
)


ggsave(P1_FOXP3_pos,
       filename = "Figure_FOXP3_Treg_Bacteria_positive_GO_BP.pdf",
       width = 8, height = 4, dpi = 500)
ggsave(P2_FOXP3_pos,
       filename = "Figure_FOXP3_Treg_Bacteria_positive_KEGG.pdf",
       width = 8, height = 4, dpi = 500)
ggsave(P3_FOXP3_pos,
       filename = "Figure_FOXP3_Treg_Bacteria_positive_WikiPathway.pdf",
       width = 8, height = 4, dpi = 500)






### Match CAF data #######

nsh_cells <- colnames(CAF_subset_new)
bacteria_cells <- as.character(all_celltype_bacteria$cell_id)

# Check that all CAF_subset_new cells are in the bacteria table
all(nsh_cells %in% bacteria_cells)

unique(all_celltype_bacteria$cell_id)

match_result <- nsh_cells %in% bacteria_cells

cat("CAF_subset_new total cells: ", length(nsh_cells), "\n")
cat("Successfully matched: ", sum(match_result), "\n")
cat("Unmatched: ", sum(!match_result), "\n")
cat("Match rate: ", round(mean(match_result) * 100, 2), "%\n")

# Extract the bacteria-related column names
bacteria_cols <- colnames(all_celltype_bacteria@meta.data)[14:153]

# Create a temporary data frame with cell_id as row names
bacteria_data <- all_celltype_bacteria@meta.data[, bacteria_cols]

rownames(bacteria_data) <- all_celltype_bacteria$cell_id

# Match by cell names (colnames) of CAF_subset_new and add the data
CAF_subset_new@meta.data[, bacteria_cols] <- bacteria_data[colnames(CAF_subset_new), ]

colnames(CAF_subset_new@meta.data)


bacteria_cols <- colnames(CAF_subset_new@meta.data)[36:172]

CAF_subset_new$bacteria_sum <- rowSums(CAF_subset_new@meta.data[, bacteria_cols], na.rm = TRUE)

unique(CAF_subset_new$bacteria_sum)


CAF_subset_new$bacteria_status <- ifelse(CAF_subset_new$bacteria_sum > 0,
                                         "Bacteria-positive",
                                         "Bacteria-free")


# Ensure bacteria_status is a factor
CAF_subset_new$bacteria_status <- factor(CAF_subset_new$bacteria_status,
                                         levels = c("Bacteria-positive", "Bacteria-free"))

# Check data
table(CAF_subset_new$bacteria_status)
table(CAF_subset_new$subtype, CAF_subset_new$bacteria_status)

# Myeloid ###########
# 1. Create new subtype labels
Mye_subset_new$subtype_renamed <- as.character(Mye_subset_new$subtype)

# 2. Rename and merge
Mye_subset_new$subtype_renamed[Mye_subset_new$subtype_renamed == "C1QC_Mac"] <- "FOLR2_Mac"
Mye_subset_new$subtype_renamed[Mye_subset_new$subtype_renamed == "FCN1_Mac"] <- "FCN1_Mac"  # unchanged
Mye_subset_new$subtype_renamed[Mye_subset_new$subtype_renamed %in% c("INHBA_Mac", "SPP1_Mac")] <- "PLIN2_Mac"

# 3. Convert to factor
Mye_subset_new$subtype_renamed <- factor(Mye_subset_new$subtype_renamed)

# 4. Check the result after renaming
table(Mye_subset_new$subtype_renamed)

Mye_subset_new$subtype <- Mye_subset_new$subtype_renamed

nsh_cells <- colnames(Mye_subset_new)
bacteria_cells <- as.character(all_celltype_bacteria$cell_id)

# Check that all Mye_subset_new cells are in the bacteria table
all(nsh_cells %in% bacteria_cells)

unique(all_celltype_bacteria$cell_id)

match_result <- nsh_cells %in% bacteria_cells

cat("Mye_subset_new total cells: ", length(nsh_cells), "\n")
cat("Successfully matched: ", sum(match_result), "\n")
cat("Unmatched: ", sum(!match_result), "\n")
cat("Match rate: ", round(mean(match_result) * 100, 2), "%\n")

# Extract the bacteria-related column names
bacteria_cols <- colnames(all_celltype_bacteria@meta.data)[14:153]

# Create a temporary data frame with cell_id as row names
bacteria_data <- all_celltype_bacteria@meta.data[, bacteria_cols]

rownames(bacteria_data) <- all_celltype_bacteria$cell_id

# Match by cell names (colnames) of Mye_subset_new and add the data
Mye_subset_new@meta.data[, bacteria_cols] <- bacteria_data[colnames(Mye_subset_new), ]

colnames(Mye_subset_new@meta.data)


bacteria_cols <- colnames(Mye_subset_new@meta.data)[8:144]

Mye_subset_new$bacteria_sum <- rowSums(Mye_subset_new@meta.data[, bacteria_cols], na.rm = TRUE)

unique(Mye_subset_new$bacteria_sum)


Mye_subset_new$bacteria_status <- ifelse(Mye_subset_new$bacteria_sum > 0,
                                         "Bacteria-positive",
                                         "Bacteria-free")


# Ensure bacteria_status is a factor
Mye_subset_new$bacteria_status <- factor(Mye_subset_new$bacteria_status,
                                         levels = c("Bacteria-positive", "Bacteria-free"))

# Check data
table(Mye_subset_new$bacteria_status)
table(Mye_subset_new$subtype, Mye_subset_new$bacteria_status)

# Summarize bacterial status per subtype
subtype_bacteria_stat <- Mye_subset_new@meta.data %>%
  group_by(subtype, bacteria_status) %>%
  summarise(cell_count = n(), .groups = 'drop') %>%
  group_by(subtype) %>%
  mutate(total_cells = sum(cell_count),
         percentage = cell_count / total_cells * 100) %>%
  ungroup()

# Plot a stacked bar chart
p1 <- ggplot(subtype_bacteria_stat, aes(x = reorder(subtype, -percentage),
                                        y = percentage,
                                        fill = bacteria_status)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 15, color = "black"),
        axis.text.y = element_text(size = 11, color = "black"),
        axis.title = element_text(size = 12, face = "bold"),
        legend.position = "top",
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        panel.grid.major.y = element_line(color = "grey90", linetype = "dashed")) +
  labs(title = "Bacterial Detection Status Across Cell Subtypes",
       x = "Cell Subtype",
       y = "Percentage of Cells (%)") +
  scale_fill_manual(values = c("Bacteria-positive" = "#223D6C", "Bacteria-free" = "#B53E2B"))

print(p1)

ggsave(p1, filename = "Figure_MyeSubtype_Bacteria.pdf", width = 7, height = 5, dpi = 500)


unique(Mye_subset_new$subtype)

unique(Mye_subset_new$bacteria_status)



### Macrophage (merged) bacteria_status pathway enrichment########
### Merge subtypes: FCN1_Mac + PLIN2_Mac + FOLR2_Mac
### Comparison: Bacteria-positive vs Bacteria-free
### Databases: GO_BP, KEGG, WikiPathway
### Bacteria-positive group = enrichment of genes upregulated in the positive group
### Bacteria-free group     = enrichment of genes downregulated in the positive group (upregulated in the bacteria-free group)

library(SCP)
library(Seurat)
library(ggplot2)
library(BiocParallel)

param <- MulticoreParam(workers = 8)

bpp <- SnowParam(
  workers = 10,
  type = "SOCK",
  stop.on.error = TRUE
)

pathway <- c("GO_BP","KEGG","WikiPathway")

### Plot and save; when there are no results just warn, without interrupting the following code
save_enrich_plot <- function(srt, db, group_use, filename, width = 8, height = 4) {
  p <- tryCatch(
    EnrichmentPlot(
      srt = srt,
      db = db,
      group_by = "bacteria_status",
      group_use = group_use,
      plot_type = "bar",
      topTerm = 10,
      theme_args = list(
        axis.text.y = element_text(size = 15)
      )
    ),
    error = function(e) {
      message("No results: ", filename, " -> ", conditionMessage(e))
      NULL
    }
  )
  if (!is.null(p)) {
    ggsave(p, filename = filename, width = width, height = height, dpi = 500)
  }
  invisible(p)
}

### Export the differential gene table and the enrichment result table (save everything, significant or not)
save_enrich_table <- function(srt, prefix) {
  de_name <- grep("^DEtest_bacteria_status", names(srt@tools), value = TRUE)[1]
  enrich_name <- grep("^Enrichment_bacteria_status", names(srt@tools), value = TRUE)[1]
  
  de_res <- srt@tools[[de_name]][["AllMarkers_wilcox"]]
  write.csv(de_res, file = paste0(prefix, "_DEG.csv"), row.names = FALSE)
  
  enrich_res <- srt@tools[[enrich_name]][["enrichment"]]
  write.csv(enrich_res, file = paste0(prefix, "_enrichment_all.csv"), row.names = FALSE)
  
  for (g in c("Bacteria-positive", "Bacteria-free")) {
    for (d in c("GO_BP", "KEGG", "WikiPathway")) {
      tab <- enrich_res[enrich_res$Groups == g & enrich_res$Database == d, ]
      tab <- tab[order(tab$p.adjust), ]
      write.csv(tab,
                file = paste0(prefix, "_", gsub("-", "_", g), "_", d, ".csv"),
                row.names = FALSE)
    }
  }
  
  print(table(enrich_res$Groups, enrich_res$Database))
  invisible(enrich_res)
}



mac_types <- c("FCN1_Mac", "PLIN2_Mac", "FOLR2_Mac")

Mac <- subset(Mye_subset_new, subset = subtype %in% mac_types)
Mac$subtype <- droplevels(Mac$subtype)

### Check cell counts of the two groups after merging
table(Mac$subtype, Mac$bacteria_status)
table(Mac$bacteria_status)


pancreas_Mac <- RunDEtest(
  srt = Mac,
  group_by = "bacteria_status",
  fc.threshold = 1,
  only.pos = FALSE,
  BPPARAM = param
)

VolcanoPlot(srt = pancreas_Mac, group_by = "bacteria_status")


pancreas_Mac <- RunEnrichment(
  srt = pancreas_Mac,
  group_by = "bacteria_status",
  db = pathway,
  species = "Homo_sapiens",
  DE_threshold = "avg_log2FC > log2(1) & p_val_adj < 0.05",
  BPPARAM = bpp
)

save_enrich_table(pancreas_Mac, "Mac_bacteria")

P1 <- VolcanoPlot(
  srt = pancreas_Mac,
  group_by = "bacteria_status"
)

# Bacteria-positive group
P1_positive_Mac <- save_enrich_plot(pancreas_Mac, "GO_BP", "Bacteria-positive",
                                    "Figure_Mac_Bacteria_positive_GO_BP.pdf")
P2_positive_Mac <- save_enrich_plot(pancreas_Mac, "KEGG", "Bacteria-positive",
                                    "Figure_Mac_Bacteria_positive_KEGG.pdf")
P3_positive_Mac <- save_enrich_plot(pancreas_Mac, "WikiPathway", "Bacteria-positive",
                                    "Figure_Mac_Bacteria_positive_WikiPathway.pdf")

# Bacteria-free group
P1_free_Mac <- save_enrich_plot(pancreas_Mac, "GO_BP", "Bacteria-free",
                                "Figure_Mac_Bacteria_free_GO_BP.pdf")
P2_free_Mac <- save_enrich_plot(pancreas_Mac, "KEGG", "Bacteria-free",
                                "Figure_Mac_Bacteria_free_KEGG.pdf")
P3_free_Mac <- save_enrich_plot(pancreas_Mac, "WikiPathway", "Bacteria-free",
                                "Figure_Mac_Bacteria_free_WikiPathway.pdf")

## Mouse immunohistochemistry staining #############
# MIF ##########
library(dplyr)
library(ggplot2)

# Add group information
Data_MIF <- Data_MIF %>%
  mutate(
    Group = ifelse(grepl("^MIF", Image), "MIF", "MOCK"),
    Group = factor(Group, levels = c("MOCK", "MIF"))
  )

# Inspect the grouping
table(Data_MIF$Group)

# Mean H-score comparison between groups
wilcox.test(
  `Mean H-score` ~ Group,
  data = Data_MIF
)

# Group comparison of mean Positive %
wilcox.test(
  `Mean Positive %` ~ Group,
  data = Data_MIF
)


library(ggpubr)

# H-score
p1 <- ggplot(Data_MIF, aes(x = Group, y = `Mean H-score`, fill = Group)) +
  geom_boxplot(width = 0.5, alpha = 0.6, outlier.shape = NA) +
  geom_jitter(width = 0.12, size = 3) +
  stat_compare_means(
    method = "wilcox.test",
    label = "p.format"
  ) +
  scale_fill_manual(values = c("MOCK" = "#7182AE", "MIF" = "#B53E2B")) +
  theme_classic() +
  labs(x = NULL, y = "Mean H-score") +
  theme(legend.position = "none")

# Mean Positive %
p2 <- ggplot(Data_MIF, aes(x = Group, y = `Mean Positive %`, fill = Group)) +
  geom_boxplot(width = 0.5, alpha = 0.6, outlier.shape = NA) +
  geom_jitter(width = 0.12, size = 3) +
  stat_compare_means(
    method = "wilcox.test",
    label = "p.format"
  ) +
  scale_fill_manual(values = c("MOCK" = "#7182AE", "MIF" = "#B53E2B")) +
  theme_classic() +
  labs(x = NULL, y = "Mean Positive %") +
  theme(legend.position = "none")

# Display
p1
p2
str(Data_CD206)
# CD206 ##########
library(dplyr)

Data_CD206_sample <- Data_CD206 %>%
  group_by(Image) %>%
  summarise(
    `CD206+ cells / field` = mean(`CD206+ cells / field`, na.rm = TRUE),
    `CD206+ proportion` = mean(`CD206+ proportion`, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    Group = ifelse(grepl("^MIF", Image), "MIF", "MOCK"),
    Group = factor(Group, levels = c("MOCK", "MIF"))
  )

print(Data_CD206_sample)


# CD206+ cells / field
test_cells <- wilcox.test(
  `CD206+ cells / field` ~ Group,
  data = Data_CD206_sample
)

# CD206+ proportion
test_prop <- wilcox.test(
  `CD206+ proportion` ~ Group,
  data = Data_CD206_sample
)

test_cells
test_prop
library(ggplot2)
library(ggpubr)

# CD206+ cells / field
p1 <- ggplot(Data_CD206_sample,
             aes(x = Group, y = `CD206+ cells / field`, fill = Group)) +
  geom_boxplot(width = 0.5, alpha = 0.6, outlier.shape = NA) +
  geom_jitter(width = 0.08, size = 3) +
  stat_compare_means(method = "wilcox.test", label = "p.format") +
  scale_fill_manual(values = c("MOCK" = "#7182AE", "MIF" = "#B53E2B")) +
  theme_classic() +
  labs(x = NULL, y = "CD206+ cells / field") +
  theme(legend.position = "none")

# CD206+ proportion
p2 <- ggplot(Data_CD206_sample,
             aes(x = Group, y = `CD206+ proportion`, fill = Group)) +
  geom_boxplot(width = 0.5, alpha = 0.6, outlier.shape = NA) +
  geom_jitter(width = 0.08, size = 3) +
  stat_compare_means(method = "wilcox.test", label = "p.format") +
  scale_fill_manual(values = c("MOCK" = "#7182AE", "MIF" = "#B53E2B")) +
  theme_classic() +
  labs(x = NULL, y = "CD206+ proportion") +
  theme(legend.position = "none")

p1
p2


