# Single-cell and Spatial Transcriptomics Analysis Pipeline for Cervical Cancer

This repository contains R scripts for analyzing single-cell RNA-seq and Xenium spatial transcriptomics data from cervical neuroendocrine carcinoma (NECC) samples.

## Project Structure

```
├── 01_Spatial_Transcriptomics/
│   ├── Space_streamlined.R                    # Xenium data processing and integration
│   ├── BANKSY_Niche_CrossSample_Fixed.R      # BANKSY niche identification
│   ├── BANKSY_Tcell_Stage_Marker_Dotplot.R   # T cell stage marker dotplot by niche
│   ├── Export_Xenium_Annotation.R            # Export annotated spatial data
│   ├── Plot_Spatial_By_Sample_Subtype.R      # Spatial plotting functions
│   └── BANKSY_Niche_Dotplot_Layout.R         # Compatibility shim → 05_Utilities/
│
├── 02_Single_Cell_Analysis/
│   ├── NECC.R                                 # Main NECC analysis workflow (Figures 1-4)
│   ├── NCSE_mIHC.R                            # Multiplex IHC, H-score and survival analysis
│   └── Single-cell.R                          # Compatibility shim → NECC.R
│
├── 03_Macrophage_Analysis/
│   ├── Mac_Analysis.R                         # M1/M2 macrophage scoring
│   ├── Mac_Analysis_Niche_Based_Optimized.R  # Niche-based macrophage analysis
│   └── Mac_Analysis_CellChat_v4.R            # Cell-cell communication (CellChat)
│
├── 04_T_Cell_Analysis/
│   └── Tcell_Bacteria_Function_Dotplot.R     # T cell-bacteria interaction analysis
│
├── 05_Utilities/
│   ├── BANKSY_Niche_Dotplot_Layout.R          # Shared niche names, colours and plot layout
│   ├── Top5_Selection_Methods.R              # Feature selection utilities
│   └── Visualize_Niche_Internal_Communication.R  # Niche communication plots
│
└── README.md
```

Scripts that call `source()` expect to be run with their own directory as the
working directory (e.g. `cd 03_Macrophage_Analysis && Rscript Mac_Analysis.R`).

## Analysis Workflow

### 1. Spatial Transcriptomics Processing (`01_Spatial_Transcriptomics/`)

#### Xenium Data Integration (`Space_streamlined.R`)
- Load Xenium outputs from two spatial experiments
- Quality control (nFeature ≥ 10, nCount ≥ 20)
- RPCA integration to remove batch effects
- Label transfer from scRNA-seq reference (`subtype_new`)
- Extract and preserve spatial coordinates

**Key Parameters:**
```r
qc_nFeature_min = 10
qc_nCount_min = 20
integration_npcs = 20
integration_dims = 1:20
```

#### BANKSY Niche Analysis (`BANKSY_Niche_CrossSample_Fixed.R`)
- Spatial neighborhood-aware clustering using BANKSY
- Cross-sample niche identification
- Niche characterization and annotation

### 2. Single-cell RNA-seq Analysis (`02_Single_Cell_Analysis/`)

#### Main Analysis Pipeline (`NECC.R`)
- Data normalization (LogNormalize)
- Variable gene selection (excluding IG/TCR genes)
- Harmony batch correction
- UMAP dimensionality reduction
- Cell type annotation
- NMF-based subtype identification for NSH cells (NSH_1 to NSH_5)

#### Cell Type Identification
- **Major cell types**: B/Plasma cells, Endothelial cells, Fibroblasts, Mast cells, T cells, Myeloid cells, NSH (tumor cells)
- **Bacterial status**: Bacteria-positive vs Bacteria-free cells

#### NSH Subtype Analysis
- 5 NSH subtypes identified by NMF clustering
- Transcription factor regulon activity (RSS scores)
- GO/KEGG/Hallmark pathway enrichment
- Differential abundance across samples/tissues

### 3. Macrophage Analysis (`03_Macrophage_Analysis/`)

#### M1/M2 Polarization (`Mac_Analysis.R`)
- M1, M2, and lipid metabolism signature scoring
- Niche-specific macrophage phenotypes
- CN_NECC_Mac (Niche 3) vs other niches comparison
- Wilcoxon rank-sum tests for statistical significance

**Marker Genes:**
- **M1**: TNF, CXCL9/10/11, CD86, IRF5, IRF1, CD40, IDO1
- **M2**: CCL17/18, VEGFA/B/C, CTSA/C, TGFB1/2/3, MMP14/9, CLEC7A, CD276, MSR1
- **Lipid metabolism**: CD36, PLIN2, LPCAT1, PPARD, FABP5, PPARG, INSIG1

#### Cell Communication (`Mac_Analysis_CellChat_v4.R`)
- CellChat v2 spatial communication analysis
- Niche-stratified analysis
- Unified `scale.distance` for cross-niche comparison
- Mac-Tumor, Mac-T cell, Tumor-T cell interactions
- Top 5 L-R pair identification
- Alluvial plots for communication flow

**Key Features:**
- Spatial-aware distance-dependent communication
- Bootstrap permutation (nboot = 100)
- Interaction range: 250 μm
- Contact range: 10 μm

### 4. T Cell Analysis (`04_T_Cell_Analysis/`)
- T cell marker expression across niches
- Bacteria-associated T cell functional states
- Stage-specific T cell markers

### 5. Clinical Cohort Analysis
- H-SCORE-based patient clustering (k-means, hierarchical, model-based)
- Survival analysis (Kaplan-Meier curves)
- Optimal cluster number determination (silhouette, gap statistic)

## Requirements

### R Version
- R ≥ 4.1.0

### Core Packages
```r
# Single-cell analysis
Seurat (>= 4.3.0)
SeuratObject
harmony
SCP

# Spatial analysis
Banksy (>= 1.0.0)
RANN

# Cell communication
CellChat (>= 2.0.0)

# Visualization
ggplot2
ggalluvial
cowplot
pheatmap
ComplexHeatmap

# Enrichment analysis
clusterProfiler
fgsea

# Utilities
tidyverse
Matrix
dplyr
```

## Input Data Structure

### Xenium Spatial Data
```
data_root/
├── 0100098/
│   └── output-XETG00387__0100098__Region_1__20260821__093553/
│       ├── cell_feature_matrix/
│       ├── cell_boundaries.parquet
│       └── ...
└── 0100101/
    └── output-XETG00387__0100101__Region_1__20260821__093552/
```

### Single-cell Reference
- Seurat object with `subtype_new` metadata
- Required assay: RNA (counts + normalized data)

## Usage Examples

### 1. Process Xenium Data
```r
source("01_Spatial_Transcriptomics/Space_streamlined.R")
# Output: subtype_new_combined.rds
```

### 2. BANKSY Niche Analysis
```r
source("01_Spatial_Transcriptomics/BANKSY_Niche_CrossSample_Fixed.R")
# Output: subtype_new_combined_BANKSY_niche.rds
```

### 3. Macrophage M1/M2 Scoring
```r
source("03_Macrophage_Analysis/Mac_Analysis.R")
# Output: Mac_M1_M2_Lipid_markers_by_niche_dotplot.pdf
```

### 4. Cell Communication Analysis
```r
source("03_Macrophage_Analysis/Mac_Analysis_CellChat_v4.R")
# Output: CellChat_objects_by_niche.rds, river plots, heatmaps
```

## Output Files

### Spatial Analysis
- `subtype_new_combined.rds`: Integrated Xenium object with cell type annotations
- `Xenium_cell_centroids_for_BANKSY.csv`: Cell spatial coordinates
- `spatial_subtype_*.pdf/tiff`: Spatial cell type maps per sample

### Macrophage Analysis
- `05_Mac_M1_M2_Lipid_markers_by_niche_dotplot.pdf`: M1/M2/Lipid marker expression
- `06_Mac_*_score_Niche3_vs_Others_violin.pdf`: Statistical comparisons
- `04_river_plot_*.pdf`: L-R pair communication flow

### Single-cell Analysis
- `Figure1B_UMAP.tiff`: Major cell type UMAP
- `Figure2B_NSH_NMF_umap.tiff`: NSH subtype UMAP
- `enrichment_radar_*.pdf`: GO/KEGG enrichment radars

## Key Analysis Parameters

| Analysis | Parameter | Value | Notes |
|----------|-----------|-------|-------|
| Xenium QC | nFeature_min | 10 | Minimum genes per cell |
| Xenium QC | nCount_min | 20 | Minimum UMI per cell |
| Integration | npcs | 20 | PCA dimensions |
| Harmony | dims | 1:15 | Integration dimensions |
| CellChat | interaction_range | 250 μm | Max L-R interaction distance |
| CellChat | contact_range | 10 μm | Direct contact threshold |
| CellChat | nboot | 100 | Bootstrap permutations |


## Contact

For questions and issues, please open a GitHub issue or contact:
- zf@fjmu.edu.cn
## License

This project is licensed under the MIT License - see the LICENSE file for details.
