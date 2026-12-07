###Subtype assignment by cell proportion and prognostic analysis###########
# --- 1. Load the required R packages ---
library(tidyverse)   # for data processing and ggplot2 plotting
library(pheatmap)    # for drawing heatmaps and clustering
library(RColorBrewer)  # provides nice color palettes
library(readxl)      # if your data are in an Excel file


# --- 2. Prepare data ---
# Save your data as a CSV or Excel file, then read it in.
# Here I build a data frame directly from the data you provided.

colnames(Result_Percent)
# Read the text data as a data frame
df <- Result_Percent
# Strip % and + from column names for convenience
colnames(df) <- c("ID", "NeuroD1", "ASCL2", "SMAD9", "HOXC10")

# Set the ID column as rownames
df_matrix <- df %>% 
  column_to_rownames("ID")

# --- 3. Hierarchical clustering and subtype assignment ---
# Use pheatmap, which clusters and plots in one step
# scale = "row" Z-scores each sample, but here we should scale by gene/marker
# So normalize the columns manually first
data_scaled <- scale(df_matrix)

# Cluster and cut into 4 subtypes (k=4)
# cutree_rows = 4 splits the row (sample) tree into 4 clusters
p <- pheatmap(
  data_scaled,
  cutree_rows = 4,
  clustering_method = "ward.D2", # a robust clustering method
  main = "Hierarchical Clustering of Samples based on TF Expression",
  fontsize_row = 8
)

# Extract the clustering results
# p$tree_row is the row clustering tree
# cutree extracts the groups from a clustering tree
subtypes <- cutree(p$tree_row, k = 4)
subtypes_df <- data.frame(ID = names(subtypes), Subtype = paste0("S", subtypes))

# Merge subtype information back into the original data
df_with_subtypes <- df %>% 
  left_join(subtypes_df, by = "ID")

# Inspect how many samples each subtype has
print("Distribution of samples across subtypes:")
print(table(df_with_subtypes$Subtype))

# --- 4. Draw bubble plot (Dot Plot) ---
# First, reshape the data into "long format" suitable for ggplot
plot_data <- df_with_subtypes %>%
  pivot_longer(cols = c(NeuroD1, ASCL2, SMAD9, HOXC10), 
               names_to = "Marker", 
               values_to = "Percentage") %>%
  # order by subtype and marker cluster order for a cleaner figure
  mutate(
    Subtype = factor(Subtype, levels = paste0("S", p$tree_row$order)),
    Marker = factor(Marker, levels = colnames(df_matrix)[p$tree_col$order])
  )

# Start plotting
bubble_plot <- ggplot(plot_data, aes(x = Marker, y = ID, size = Percentage, color = Percentage)) +
  geom_point(alpha = 0.8) +
  scale_size_continuous(range = c(0.5, 10), name = "% Positive Cells") + # adjust bubble size range
  scale_color_gradientn(colors = brewer.pal(9, "YlOrRd"), name = "% Positive Cells") + # red-yellow color scheme
  facet_grid(Subtype ~ ., scales = "free_y", space = "free_y") + # facet by subtype
  labs(
    title = "Bubble Plot of Transcription Factor Expression by Subtype",
    x = "Transcription Factor",
    y = "Sample ID"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    axis.text.y = element_text(size = 8),
    strip.text.y = element_text(angle = 0, face = "bold"), # subtype labels
    panel.spacing = unit(0.2, "lines"),
    legend.position = "right"
  )

# Show the figure
print(bubble_plot)

# --- 5. Mean marker expression per subtype, used to define subtype signatures ---
subtype_summary <- df_with_subtypes %>%
  group_by(Subtype) %>%
  summarise(
    across(c(NeuroD1, ASCL2, SMAD9, HOXC10), list(mean = mean, sd = sd)),
    Count = n()
  )

print("Mean transcription factor expression profile per subtype:")
print(subtype_summary)


# --- 1. Load the required R packages ---
library(tidyverse)    # data processing and ggplot2
library(cluster)      # PAM and silhouette
library(mclust)       # GMM (optional; comment out if you only want kmeans and pam)
library(RColorBrewer) # color palettes
# --- 2. Prepare data ---
# Build the data frame straight from text (replace with read.csv if the data is in CSV)

df <- Result_Percent

colnames(df) <- c("ID", "NeuroD1", "ASCL2", "SMAD9", "HOXC10")

# Set ID as rownames and build the matrix
df_matrix <- df %>% column_to_rownames("ID")

# Normalize data (Z-score)
data_scaled <- scale(df_matrix)

# --- 3. Choose and run the clustering method ---
# Change this variable to switch method: "kmeans", "pam", "gmm"
method <- "gmm"  # example: start with K-means; switch to "pam" or "gmm" to try others

k <- 4  # number of subtypes

if (method == "kmeans") {
  set.seed(123)  # fix the random seed for reproducibility
  clust <- kmeans(data_scaled, centers = k, nstart = 50)  # nstart runs multiple times for stability
  subtypes <- clust$cluster
} else if (method == "pam") {
  clust <- pam(data_scaled, k = k)
  subtypes <- clust$clustering
} else if (method == "gmm") {
  clust <- Mclust(data_scaled, G = k)  # G is the number of clusters
  subtypes <- clust$classification
} else {
  stop("Please choose a valid method: 'kmeans', 'pam' or 'gmm'")
}

# Create the subtype data frame
subtypes_df <- data.frame(ID = rownames(data_scaled), Subtype = paste0("S", subtypes))

# Merge back into the original data
df_with_subtypes <- df %>% left_join(subtypes_df, by = "ID")

# Compute the silhouette score to assess clustering quality (higher is better, range -1 to 1)
sil <- silhouette(subtypes, dist(data_scaled))
sil_score <- mean(sil[, "sil_width"])
print(paste("Silhouette score (clustering quality):", round(sil_score, 3)))

# Inspect the distribution
print("Distribution of samples across subtypes:")
print(table(df_with_subtypes$Subtype))

# --- 4. Draw bubble plot (Bubble Plot) ---
plot_data <- df_with_subtypes %>%
  pivot_longer(cols = c(NeuroD1, ASCL2, SMAD9, HOXC10), 
               names_to = "Marker", values_to = "Percentage") %>%
  mutate(
    Subtype = factor(Subtype, levels = paste0("S", 1:k)),
    Marker = factor(Marker, levels = colnames(df_matrix))
  )

bubble_plot <- ggplot(plot_data, aes(x = Marker, y = ID, size = Percentage, color = Percentage)) +
  geom_point(alpha = 0.8) +
  scale_size_continuous(range = c(0.5, 10)) +
  scale_color_gradientn(colors = brewer.pal(9, "YlOrRd")) +
  facet_grid(Subtype ~ ., scales = "free_y", space = "free_y") +
  labs(title = paste("Bubble Plot using", toupper(method), "Clustering"), x = "Transcription Factor", y = "Sample ID") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.text.y = element_text(size = 8))

print(bubble_plot)

# --- 5. Summarize mean expression per subtype ---
subtype_summary <- df_with_subtypes %>%
  group_by(Subtype) %>%
  summarise(across(c(NeuroD1, ASCL2, SMAD9, HOXC10), list(mean = mean, sd = sd)), Count = n())

print("Mean transcription factor expression profile per subtype:")
print(subtype_summary)

# Install and load required packages
if (!require("dendextend")) install.packages("dendextend")
library(dendextend)

# Compute the distance matrix
dist_matrix <- dist(data_scaled)

# Hierarchical clustering (try different methods: "ward.D2", "complete", "average", "single")
hc <- hclust(dist_matrix, method = "ward.D2")

# Cut the tree into k clusters
subtypes <- cutree(hc, k = 4)

# Visualize the clustering tree
dend <- as.dendrogram(hc)
dend <- color_branches(dend, k = 5)
plot(dend, main = "Hierarchical Clustering Dendrogram")

# Add subtype labels to the data frame
df_with_subtypes <- df %>% 
  mutate(Subtype = paste0("S", subtypes))


# Install and load required packages
if (!require("dbscan")) install.packages("dbscan")
library(dbscan)

# Run the DBSCAN algorithm
# eps is the neighborhood radius, minPts is the minimum number of points needed to form a core point
dbscan_result <- dbscan(data_scaled, eps = 1.5, minPts = 3)

# Note: DBSCAN may label some points as noise (-1); handle them
subtypes <- dbscan_result$cluster
subtypes[subtypes < 0] <- max(subtypes) + 1  # treat noise points as a separate cluster

# Add subtype labels to the data frame
df_with_subtypes <- df %>% 
  mutate(Subtype = paste0("S", subtypes))

table(df_with_subtypes$Subtype)

# Install and load required packages
if (!require("kernlab")) install.packages("kernlab")
library(kernlab)

# Run spectral clustering
spec_clust <- specc(as.matrix(data_scaled), centers = 5)

# Get the cluster labels
subtypes <- spec_clust@.Data

# Add subtype labels to the data frame
df_with_subtypes <- df %>% 
  mutate(Subtype = paste0("S", subtypes))

unique(df_with_subtypes$Subtype)




# Install and load required packages
if (!require("kohonen")) install.packages("kohonen")
library(kohonen)

# Create the SOM grid (e.g. a 2x2 grid for 4 clusters)
som_grid <- somgrid(xdim = 2, ydim = 2, topo = "rectangular")

# Train the SOM
set.seed(123)
som_model <- som(as.matrix(data_scaled), 
                 grid = som_grid, 
                 rlen = 1000, # iterations
                 alpha = c(0.05, 0.01), # learning rate
                 keep.data = TRUE)

# Get the node assignment for each sample
subtypes <- som_model$unit.classif

# Add subtype labels to the data frame
df_with_subtypes <- df %>% 
  mutate(Subtype = paste0("S", subtypes))

# Visualize SOM results
plot(som_model, type = "changes") # training process
plot(som_model, type = "count") # number of samples per node
plot(som_model, type = "mapping") # sample mapping




# Using the mclust package (mentioned before, with more detailed settings here)
library(mclust)

# Try multiple models and different numbers of clusters
BIC <- mclustBIC(data_scaled)
plot(BIC) # inspect BIC across models and numbers of clusters

# Automatic clustering with the best model and number of clusters
model <- Mclust(data_scaled)  # automatically selects the best model and number of clusters
print(model$modelName) # print the model name
print(model$G) # print the optimal number of clusters

# Or force a specific model and number of clusters
# model <- Mclust(data_scaled, G=4, modelNames="VVV")

subtypes <- model$classification

# Add subtype labels to the data frame
df_with_subtypes <- df %>% 
  mutate(Subtype = paste0("S", subtypes))


# Load required packages
library(survival)
library(survminer)
library(dplyr)
df_with_subtypes
# 1. Merge subtype info with clinical data
# Assume subtype info is in df_with_subtypes, with pathology number or ID as the matching key
# Make sure the correct ID column is used for matching
merged_data <- Clinical %>%
  left_join(df_with_subtypes, by = c("ID" = "ID")) 

# If matching by pathology number, use this instead:
# merged_data <- Clinical %>%
#   left_join(df_with_subtypes, by = c("case_no" = "ID"))

# 2. Check the matching
print(paste("Number of successfully matched samples:", sum(!is.na(merged_data$Subtype))))
print(paste("Number of samples with no matched subtype:", sum(is.na(merged_data$Subtype))))

# 3. Remove samples with no subtype match or missing survival data
surv_data <- merged_data %>%
  filter(!is.na(Subtype)) %>%
  filter(!is.na(os_months) & !is.na(OS_event)) # for OS analysis

dfs_data <- merged_data %>%
  filter(!is.na(Subtype)) %>%
  filter(!is.na(dfs_months) & !is.na(dfs_state)) # for DFS analysis

# 4. Check the number of samples used in the final analysis
print("Number of samples in OS analysis:")
print(table(surv_data$Subtype))

print("Number of samples in DFS analysis:")
print(table(dfs_data$Subtype))

# 5. Create the survival object
# OS survival analysis
surv_obj_os <- Surv(time = surv_data$os_months, event = surv_data$OS_event)
fit_os <- survfit(surv_obj_os ~ Subtype, data = surv_data)

# DFS survival analysis
surv_obj_dfs <- Surv(time = dfs_data$dfs_months, event = dfs_data$dfs_state)
fit_dfs <- survfit(surv_obj_dfs ~ Subtype, data = dfs_data)

# 6. Draw OS survival curves
p_os <- ggsurvplot(
  fit_os,
  data = surv_data,
  pval = TRUE,              # show p-value
  pval.method = TRUE,       # show the test method used
  conf.int = FALSE,         # hide confidence intervals for a cleaner plot
  risk.table = TRUE,        # add risk table
  risk.table.height = 0.25, # risk table height
  palette = "jco",          # color scheme
  title = "Overall Survival by Subtype",
  xlab = "Time (months)",
  legend.labs = levels(factor(surv_data$Subtype)),
  ggtheme = theme_bw()
)

# 7. Draw DFS survival curves
p_dfs <- ggsurvplot(
  fit_dfs,
  data = dfs_data,
  pval = TRUE,
  pval.method = TRUE,
  conf.int = FALSE,
  risk.table = TRUE,
  risk.table.height = 0.25,
  palette = "jco",
  title = "Disease-Free Survival by Subtype",
  xlab = "Time (months)",
  legend.labs = levels(factor(dfs_data$Subtype)),
  ggtheme = theme_bw()
)

# 8. Output the figures
print(p_os)
print(p_dfs)

# 9. Log-rank test for group comparison
os_pairwise <- pairwise_survdiff(Surv(os_months, OS_event) ~ Subtype, 
                                 data = surv_data, p.adjust.method = "BH")
print("Pairwise p-values between OS subtypes:")
print(os_pairwise$p.value)

dfs_pairwise <- pairwise_survdiff(Surv(dfs_months, dfs_state) ~ Subtype, 
                                  data = dfs_data, p.adjust.method = "BH")
print("Pairwise p-values between DFS subtypes:")
print(dfs_pairwise$p.value)




###Subtype assignment and prognosis based on H_SCORE#################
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

# ============= Part 1: clustering with multiple algorithms =============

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
gap_plot <- fviz_nbclust(data_scaled, kmeans, method = "gap_stat", k.max = 8, nboot = 50) +
  labs(title = "Gap statistic method for determining the optimal number of clusters")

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
km_clusters <- paste0("KM", km_res$cluster)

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
  # convert the cluster column to a factor to preserve order
  data[[cluster_col]] <- factor(data[[cluster_col]])
  
  # mean expression per cluster
  gene_avg <- data %>%
    group_by(!!sym(cluster_col)) %>%
    summarise(
      NeuroD1 = mean(NeuroD1_Score, na.rm = TRUE),
      ASCL2 = mean(ASCL2_Score, na.rm = TRUE),
      SMAD9 = mean(SMAD9_Score, na.rm = TRUE),
      HOXC10 = mean(HOXC10_Score, na.rm = TRUE),
      n = n()
    )
  
  # Convert to long format
  gene_long <- gene_avg %>%
    pivot_longer(cols = c(NeuroD1, ASCL2, SMAD9, HOXC10),
                 names_to = "Gene", values_to = "Expression")
  
  # create bubble plot
  p <- ggplot(gene_long, aes(x = !!sym(cluster_col), y = Gene, size = Expression, color = Expression)) +
    geom_point(alpha = 0.7) +
    scale_size_continuous(range = c(3, 15)) +
    scale_color_viridis_c() +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      panel.grid.major = element_line(color = "gray90"),
      panel.grid.minor = element_blank()
    ) +
    labs(
      title = paste("Gene expression pattern -", title),
      x = "Clustering",
      y = "Gene",
      size = "Expression",
      color = "Expression"
    ) +
    # add sample count labels
    geom_text(aes(label = paste("n=", n), y = "HOXC10"), 
              vjust = 2, color = "black", size = 3)
  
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

# Show all bubble plots
grid.arrange(
  km_plot, hc_c_plot, hc_a_plot, 
  hc_w_plot, pam_plot, mc_plot, 
  ncol = 2
)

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
      t(scale(t(mat))), # normalize the genes
      name = "Z-score",
      column_title = paste("Sample clustering -", method),
      row_split = ordered_data[[method]],
      cluster_columns = FALSE,
      cluster_rows = TRUE,
      show_column_names = FALSE,
      right_annotation = row_anno
    )
  )
}

# ============= Part 2: survival analysis =============

# 7. Merge the clustering results with clinical data
merged_data_list <- list()

# Survival analysis for each clustering method
for (method in c("K_means", "HC_Complete", "HC_Average", "HC_Ward", "PAM", "Mclust")) {
  # Extract results from the current clustering method
  current_clusters <- cluster_results %>%
    select(ID, !!sym(method))
  
  # Rename columns for easier merging
  names(current_clusters)[2] <- "Subtype"
  
  # merge current clustering results with clinical data
  merged_data <- Clinical %>%
    left_join(current_clusters, by = c("ID" = "ID"))
  
  # check matches
  cat("\n", method, " clustering method:\n")
  cat("Samples successfully matched:", sum(!is.na(merged_data$Subtype)), "\n")
  cat("Samples without a matched subtype:", sum(is.na(merged_data$Subtype)), "\n")
  
  # store in a list
  merged_data_list[[method]] <- merged_data
}

# 8. Draw survival curves for each clustering method
generate_survival_plots <- function(merged_data, method_name) {
  # Remove samples with unmatched subtype or missing survival data
  surv_data <- merged_data %>%
    filter(!is.na(Subtype)) %>%
    filter(!is.na(os_months) & !is.na(OS_event))
  
  dfs_data <- merged_data %>%
    filter(!is.na(Subtype)) %>%
    filter(!is.na(dfs_months) & !is.na(dfs_state))
  
  # number of samples per cluster
  cat("\n", method_name, " OS analysis sample count:\n")
  print(table(surv_data$Subtype))
  
  cat("\n", method_name, " DFS analysis sample count:\n")
  print(table(dfs_data$Subtype))
  
  # ensure at least two groups, each with at least one sample
  if (length(unique(surv_data$Subtype)) < 2 || min(table(surv_data$Subtype)) < 1) {
    cat("Warning: too few samples or too few groups for OS analysis\n")
    os_plot <- NULL
  } else {
    # create the survival object
    surv_obj_os <- Surv(time = surv_data$os_months, event = surv_data$OS_event)
    fit_os <- survfit(surv_obj_os ~ Subtype, data = surv_data)
    
    # plot the OS survival curve
    os_plot <- ggsurvplot(
      fit_os,
      data = surv_data,
      pval = TRUE,
      pval.method = TRUE,
      conf.int = FALSE,
      risk.table = TRUE,
      risk.table.height = 0.25,
      palette = "jco",
      title = paste("Overall Survival by", method_name, "Subtype"),
      xlab = "Time (months)",
      legend.labs = levels(factor(surv_data$Subtype)),
      ggtheme = theme_bw()
    )
    
    # OS pairwise comparisons between subtypes
    if (length(unique(surv_data$Subtype)) > 2) {
      os_pairwise <- pairwise_survdiff(Surv(os_months, OS_event) ~ Subtype, 
                                       data = surv_data, p.adjust.method = "BH")
      cat("\n", method_name, "OS subtype pairwise comparison p-values:\n")
      print(os_pairwise$p.value)
    }
  }
  
  # Process DFS data the same way
  if (length(unique(dfs_data$Subtype)) < 2 || min(table(dfs_data$Subtype)) < 1) {
    cat("Warning: too few samples or too few groups for DFS analysis\n")
    dfs_plot <- NULL
  } else {
    surv_obj_dfs <- Surv(time = dfs_data$dfs_months, event = dfs_data$dfs_state)
    fit_dfs <- survfit(surv_obj_dfs ~ Subtype, data = dfs_data)
    
    dfs_plot <- ggsurvplot(
      fit_dfs,
      data = dfs_data,
      pval = TRUE,
      pval.method = TRUE,
      conf.int = FALSE,
      risk.table = TRUE,
      risk.table.height = 0.25,
      palette = "jco",
      title = paste("Disease-Free Survival by", method_name, "Subtype"),
      xlab = "Time (months)",
      legend.labs = levels(factor(dfs_data$Subtype)),
      ggtheme = theme_bw()
    )
    
    # DFS pairwise comparisons between subtypes
    if (length(unique(dfs_data$Subtype)) > 2) {
      dfs_pairwise <- pairwise_survdiff(Surv(dfs_months, dfs_state) ~ Subtype, 
                                        data = dfs_data, p.adjust.method = "BH")
      cat("\n", method_name, "DFS subtype pairwise comparison p-values:\n")
      print(dfs_pairwise$p.value)
    }
  }
  
  return(list(os_plot = os_plot, dfs_plot = dfs_plot))
}

# 9. Survival curves for each clustering method
survival_plots <- list()
for (method in names(merged_data_list)) {
  cat("\n\n===== Survival differences by", method, "clustering method =====\n")
  survival_plots[[method]] <- generate_survival_plots(merged_data_list[[method]], method)
}

# 10. Show all survival curves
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

# 11. Save clustering results
write.csv(cluster_results, "multi_clustering_results.csv", row.names = FALSE)

# Print the sample distribution of clusters for each method
for (method in c("K_means", "HC_Complete", "HC_Average", "HC_Ward", "PAM", "Mclust")) {
  cat("\n", method, " clustering sample distribution:\n")
  print(table(cluster_results[[method]]))
}















###Summarize cell area##########
if (!require("tidyverse")) install.packages("tidyverse")
library(tidyverse)

# Get all CSV files in the current directory
csv_files <- list.files(path = ".", pattern = "\\.csv$", full.names = TRUE)
# Assume latin1 encoding works; update the main loop
# Use the correct column names
results <- data.frame(Sample = character(), 
                      Total_Cell_Area = numeric(), 
                      Total_Nucleus_Area = numeric())

for (file in csv_files) {
  tryCatch({
    # read with latin1 encoding
    data <- read.csv(file, fileEncoding = "latin1", check.names = FALSE)
    
    # check for data rows
    if(nrow(data) == 0) {
      cat("Warning: file", basename(file), "has no data rows\n")
      next
    }
    
    # use the correct column names
    cell_col <- "Cell Area(¦Ìm2)"
    nucleus_col <- "Nucleus Area(¦Ìm2)"
    
    if (cell_col %in% names(data) && nucleus_col %in% names(data)) {
      # compute the total
      total_cell_area <- sum(as.numeric(data[[cell_col]]), na.rm = TRUE)
      total_nucleus_area <- sum(as.numeric(data[[nucleus_col]]), na.rm = TRUE)
      
      results <- rbind(results, data.frame(
        Sample = basename(file),
        Total_Cell_Area = total_cell_area,
        Total_Nucleus_Area = total_nucleus_area
      ))
      cat("Successfully processed file:", basename(file), "- Cell:", total_cell_area, "Nucleus:", total_nucleus_area, "\n")
    } else {
      cat("Warning: file", basename(file), "is missing required columns\n")
      cat("Available columns:", paste(names(data), collapse = ", "), "\n")
    }
  }, error = function(e) {
    cat("Error processing file", basename(file), ":", e$message, "\n")
  })
}

# Save results
write.csv(results, "area_summary_results.csv", row.names = FALSE, fileEncoding = "UTF-8")

# Output summary
cat("\nProcessing summary:\n")
cat("Processed ", length(csv_files), " CSV files in total\n")
cat("Successfully processed", nrow(results), "files\n")
cat("Results saved to area_summary_results.csv\n")

# Show the first few rows of results
if(nrow(results) > 0) {
  cat("\nFirst rows of results:\n")
  print(head(results))
}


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

# ============= Step 1: data preprocessing and density calculation =============

# 1. Compute cell density and convert units
# Convert square micrometres to square millimetres (1 mm² = 1,000,000 μm²)
Result_processed <- Result_MJ %>%
  mutate(
    # convert area units: μm² → mm²
    Area_1_mm2 = Area_1 / 1000000,
    Area_2_mm2 = Area_2 / 1000000,
    
    # compute cell density (cells/mm²)
    NeuroD1_Density = NeuroD1_Cells / Area_1_mm2,
    ASCL2_Density = ASCL2_Cells / Area_1_mm2,
    SMAD9_Density = SMAD9_Cells / Area_2_mm2,
    HOXC10_Density = HOXC10_Cells / Area_2_mm2
  ) %>%
  # Select columns for analysis
  select(ID, NeuroD1_Density, ASCL2_Density, SMAD9_Density, HOXC10_Density)

# Inspect the distribution of the density data
cat("Cell density summary statistics:\n")
summary(Result_processed[, -1])

# Check for outliers
cat("\nCheck outliers:\n")
sapply(Result_processed[, -1], function(x) sum(is.na(x) | is.infinite(x)))

# Visualize the density distribution
density_long <- Result_processed %>%
  pivot_longer(cols = -ID, names_to = "Marker", values_to = "Density")

density_dist_plot <- ggplot(density_long, aes(x = Marker, y = Density, fill = Marker)) +
  geom_violin(alpha = 0.7) +
  geom_boxplot(width = 0.2, fill = "white", alpha = 0.8) +
  scale_y_log10() +  # log scale to better show the distribution
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Cell density distribution (cells/mm²)",
       y = "Density (log10 scale)",
       x = "Marker") +
  scale_fill_viridis_d()

print(density_dist_plot)

# ============= Step 2: clustering with multiple algorithms =============

# 2. Data preparation
data <- Result_processed %>%
  column_to_rownames("ID")

# Normalize the data so all metrics are on a comparable scale
data_scaled <- scale(data)

# Check the normalized data
cat("\nStatistics after normalization:\n")
summary(data_scaled)

# 3. Determine the optimal number of clusters
set.seed(123) # set the seed to make results reproducible

# 3.1 Silhouette method
sil_plot <- fviz_nbclust(data_scaled, kmeans, method = "silhouette", k.max = 8) +
  labs(title = "Silhouette method for determining the optimal number of clusters")

# 3.2 Gap statistic
gap_plot <- fviz_nbclust(data_scaled, kmeans, method = "gap_stat", k.max = 8, nboot = 50) +
  labs(title = "Gap statistic method for determining the optimal number of clusters")

# 3.3 Elbow method
wss_plot <- fviz_nbclust(data_scaled, kmeans, method = "wss", k.max = 8) +
  labs(title = "Elbow method for determining the optimal number of clusters")

# Show the plot for choosing the optimal number of clusters
grid.arrange(sil_plot, gap_plot, wss_plot, ncol = 3)

# 4. Run several clustering algorithms
k <- 4  # can be adjusted based on the results above

# 4.1 K-means clustering
set.seed(123)
km_res <- kmeans(data_scaled, centers = k)
km_clusters <- paste0("KM", km_res$cluster)

# 4.2 Hierarchical clustering
hc_complete <- hclust(dist(data_scaled), method = "complete")
hc_average <- hclust(dist(data_scaled), method = "average")
hc_ward <- hclust(dist(data_scaled), method = "ward.D2")

# Cut the tree to get the clustering
hc_complete_clusters <- paste0("HC_C", cutree(hc_complete, k = k))
hc_average_clusters <- paste0("HC_A", cutree(hc_average, k = k))
hc_ward_clusters <- paste0("HC_W", cutree(hc_ward, k = k))

# 4.3 PAM clustering (Partitioning Around Medoids)
pam_res <- pam(data_scaled, k = k)
pam_clusters <- paste0("PAM", pam_res$clustering)

# 4.4 Model clustering (Model-based clustering)
mclust_res <- Mclust(data_scaled, G = k)
mclust_clusters <- paste0("MC", mclust_res$classification)

# 5. Combine all clustering results
cluster_results <- data.frame(
  ID = rownames(data),
  K_means = km_clusters,
  HC_Complete = hc_complete_clusters,
  HC_Average = hc_average_clusters,
  HC_Ward = hc_ward_clusters,
  PAM = pam_clusters,
  Mclust = mclust_clusters
)

# Add the original density data columns
cluster_results <- cluster_results %>%
  left_join(Result_processed, by = "ID")

# 6. Bubble plot for each clustering method
generate_bubble_plot <- function(data, cluster_col, title) {
  # convert the cluster column to a factor to preserve order
  data[[cluster_col]] <- factor(data[[cluster_col]])
  
  # mean density per cluster
  gene_avg <- data %>%
    group_by(!!sym(cluster_col)) %>%
    summarise(
      NeuroD1 = mean(NeuroD1_Density, na.rm = TRUE),
      ASCL2 = mean(ASCL2_Density, na.rm = TRUE),
      SMAD9 = mean(SMAD9_Density, na.rm = TRUE),
      HOXC10 = mean(HOXC10_Density, na.rm = TRUE),
      n = n()
    )
  
  # Convert to long format
  gene_long <- gene_avg %>%
    pivot_longer(cols = c(NeuroD1, ASCL2, SMAD9, HOXC10),
                 names_to = "Gene", values_to = "Density")
  
  # create bubble plot
  p <- ggplot(gene_long, aes(x = !!sym(cluster_col), y = Gene, size = Density, color = Density)) +
    geom_point(alpha = 0.7) +
    scale_size_continuous(range = c(3, 15)) +
    scale_color_viridis_c(trans = "log10") +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      panel.grid.major = element_line(color = "gray90"),
      panel.grid.minor = element_blank()
    ) +
    labs(
      title = paste("Cell density pattern -", title),
      x = "Clustering",
      y = "Marker",
      size = "Density (cells/mm²)",
      color = "Density (cells/mm²)"
    ) +
    # add sample count labels
    geom_text(aes(label = paste("n=", n), y = "HOXC10"), 
              vjust = 2, color = "black", size = 3)
  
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

# Show all bubble plots
grid.arrange(
  km_plot, hc_c_plot, hc_a_plot, 
  hc_w_plot, pam_plot, mc_plot, 
  ncol = 2
)

# 7. Generate the heatmap
for (method in c("K_means", "HC_Complete", "HC_Average", "HC_Ward", "PAM", "Mclust")) {
  # order data by cluster
  ordered_data <- plot_data %>%
    arrange(!!sym(method))
  
  # create density matrix
  mat <- ordered_data %>%
    select(NeuroD1_Density, ASCL2_Density, SMAD9_Density, HOXC10_Density) %>%
    as.matrix()
  
  # log transform to reduce the influence of extreme values
  mat_log <- log10(mat + 1)
  
  # Create colors for each clustering level
  cluster_levels <- unique(ordered_data[[method]])
  cluster_colors <- setNames(rainbow(length(cluster_levels)), cluster_levels)
  
  # create column annotation
  col_anno <- HeatmapAnnotation(
    Cluster = ordered_data[[method]],
    col = list(Cluster = cluster_colors),
    show_legend = TRUE
  )
  
  # plot heatmap
  print(
    Heatmap(
      t(scale(t(mat_log))), # normalize the markers
      name = "Z-score\n(log10)",
      column_title = paste("Cell density clustering heatmap -", method),
      column_split = ordered_data[[method]],
      cluster_columns = FALSE,
      cluster_rows = TRUE,
      show_column_names = FALSE,
      top_annotation = col_anno,
      row_names_gp = gpar(fontsize = 10)
    )
  )
}

# ============= Step 3: survival analysis =============

# 8. Merge the clustering results with clinical data
merged_data_list <- list()

# Survival analysis for each clustering method
for (method in c("K_means", "HC_Complete", "HC_Average", "HC_Ward", "PAM", "Mclust")) {
  # Extract results from the current clustering method
  current_clusters <- cluster_results %>%
    select(ID, !!sym(method))
  
  # Rename columns for easier merging
  names(current_clusters)[2] <- "Subtype"
  
  # merge current clustering results with clinical data
  merged_data <- Clinical %>%
    left_join(current_clusters, by = c("ID" = "ID"))
  
  # check matches
  cat("\n", method, " clustering method:\n")
  cat("Samples successfully matched:", sum(!is.na(merged_data$Subtype)), "\n")
  cat("Samples without a matched subtype:", sum(is.na(merged_data$Subtype)), "\n")
  
  # store in a list
  merged_data_list[[method]] <- merged_data
}

# 9. Draw survival curves for each clustering method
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
  
  # OS survival curve
  if (length(unique(surv_data$Subtype)) < 2 || min(table(surv_data$Subtype)) < 1) {
    cat("Warning: too few samples or too few groups for OS analysis\n")
    os_plot <- NULL
  } else {
    fit_os <- survfit(Surv(os_months, OS_event) ~ Subtype, data = surv_data)
    
    os_plot <- ggsurvplot(
      fit_os,
      data = surv_data,
      pval = TRUE,
      conf.int = FALSE,
      risk.table = TRUE,
      risk.table.height = 0.25,
      palette = "jco",
      title = paste("Overall Survival by", method_name, "Subtype"),
      xlab = "Time (months)",
      legend.labs = levels(factor(surv_data$Subtype)),
      ggtheme = theme_bw()
    )
    
    # OS pairwise comparisons: fix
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
      pval = TRUE,
      conf.int = FALSE,
      risk.table = TRUE,
      risk.table.height = 0.25,
      palette = "jco",
      title = paste("Disease-Free Survival by", method_name, "Subtype"),
      xlab = "Time (months)",
      legend.labs = levels(factor(dfs_data$Subtype)),
      ggtheme = theme_bw()
    )
    
    # DFS pairwise comparisons: fix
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

# 10. Survival curves for each clustering method
survival_plots <- list()
for (method in names(merged_data_list)) {
  cat("\n\n===== Survival differences by", method, "clustering method =====\n")
  survival_plots[[method]] <- generate_survival_plots(merged_data_list[[method]], method)
}

# 11. Show all survival curves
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

# ============= Step 4: summarize and save results =============

# 12. Density correlation analysis
correlation_plot <- corrplot::corrplot(
  cor(data), 
  method = "color", 
  type = "upper", 
  order = "hclust",
  tl.cex = 0.8,
  tl.col = "black",
  tl.srt = 45,
  title = "Cell density correlation analysis"
)

# 13. Save all results
write.csv(Result_processed, "cell_density_data.csv", row.names = FALSE)
write.csv(cluster_results, "multi_clustering_results_density.csv", row.names = FALSE)

# Print the sample distribution of clusters for each method
for (method in c("K_means", "HC_Complete", "HC_Average", "HC_Ward", "PAM", "Mclust")) {
  cat("\n", method, " clustering sample distribution:\n")
  print(table(cluster_results[[method]]))
}

# 14. Final violin plots of the feature distributions
final_violin_plot <- Result_processed %>%
  left_join(cluster_results %>% select(ID, K_means), by = "ID") %>%
  pivot_longer(cols = c(NeuroD1_Density, ASCL2_Density, SMAD9_Density, HOXC10_Density),
               names_to = "Marker", values_to = "Density") %>%
  ggplot(aes(x = K_means, y = Density, fill = K_means)) +
  geom_violin(alpha = 0.7) +
  geom_boxplot(width = 0.2, fill = "white", alpha = 0.8) +
  facet_wrap(~Marker, scales = "free_y") +
  scale_y_log10() +
  theme_minimal() +
  labs(title = "Cell density distribution of K-means clustering results",
       x = "Clustering",
       y = "Density (cells/mm², log10 scale)") +
  scale_fill_viridis_d()

print(final_violin_plot)

cat("\n\n=============== Analysis complete ===============\n")
cat("Data processing complete! Steps performed:\n")
cat("1. Convert cell counts to density (cells/mm²)\n")
cat("2. Multiple clustering algorithms\n")
cat("3. Visualize clustering results (bubble plot, heatmap)\n")
cat("4. Survival analysis and Kaplan-Meier curves\n")
cat("5. Save results and statistical report\n")
############# Binary prognostic expression analysis##########################
# ====== 1. Load required packages ======
library(tidyverse)
library(survival)
library(survminer)
library(patchwork)
library(glmnet)
library(ggpubr)
library(gtsummary)
library(timeROC)
library(forestmodel)
library(RColorBrewer)
library(pheatmap)

# ====== 2. Data preparation ======
# Merge expression and clinical data
analysis_data <- Result_Percent %>%
  rename(ID = 1, NeuroD1 = 2, ASCL2 = 3, SMAD9 = 4, HOXC10 = 5) %>%
  left_join(Clinical, by = "ID") %>%
  filter(!is.na(os_months) & !is.na(OS_event))  # drop samples with missing survival data

# Create the variables needed for the analysis
markers <- c("NeuroD1", "ASCL2", "SMAD9", "HOXC10")

# ====== 3. Split high/low expression groups by median ======
marker_groups <- analysis_data %>%
  mutate(
    NeuroD1_group = ifelse(NeuroD1 >= median(NeuroD1), "High", "Low"),
    ASCL2_group = ifelse(ASCL2 >= median(ASCL2), "High", "Low"),
    SMAD9_group = ifelse(SMAD9 >= median(SMAD9), "High", "Low"),
    HOXC10_group = ifelse(HOXC10 >= median(HOXC10), "High", "Low")
  )

# Convert high/low groups to factor
marker_groups <- marker_groups %>%
  mutate(across(ends_with("_group"), ~factor(., levels = c("Low", "High"))))

# ====== 4. Survival analysis for each marker ======
# 4.1 Kaplan-Meier curves and log-rank test
# Modified create_survival_plot function
# Alternative: use base survival package functions
create_basic_survival_plot <- function(marker) {
  group_var <- paste0(marker, "_group")
  group_values <- marker_groups[[group_var]]
  
  surv_obj <- Surv(marker_groups$os_months, marker_groups$OS_event)
  fit <- survfit(surv_obj ~ group_values)
  
  # use base plot functions
  plot(fit, col = c("blue", "red"), lwd = 2, 
       xlab = "Time (months)", ylab = "Survival Probability",
       main = paste(marker, "Expression and Survival"))
  legend("topright", legend = c("Low", "High"), 
         col = c("blue", "red"), lwd = 2)
  
  # return the fit object for downstream analysis
  return(fit)
}

# Run survival analysis
survival_plots <- lapply(markers, create_survival_plot)

# Create a survival curve for each marker
survival_plots <- lapply(markers, create_survival_plot)
names(survival_plots) <- markers

# ====== 5. Univariate Cox regression ======
# 5.1 Univariate Cox analysis of continuous expression levels
univariate_cox_results <- data.frame(
  Marker = character(),
  HR = numeric(),
  lower_CI = numeric(),
  upper_CI = numeric(),
  p_value = numeric(),
  stringsAsFactors = FALSE
)

for (marker in markers) {
  formula <- as.formula(paste0("Surv(os_months, OS_event) ~ ", marker))
  cox_model <- coxph(formula, data = analysis_data)
  summary_cox <- summary(cox_model)
  
  # Extract HR and 95% CI
  hr <- exp(coef(cox_model))
  ci <- exp(confint(cox_model))
  
  univariate_cox_results <- rbind(
    univariate_cox_results,
    data.frame(
      Marker = marker,
      HR = hr,
      lower_CI = ci[1],
      upper_CI = ci[2],
      p_value = summary_cox$coefficients[, "Pr(>|z|)"]
    )
  )
}

# Add significance markers for p-values
univariate_cox_results$significance <- ifelse(univariate_cox_results$p_value < 0.05, "*", "")
univariate_cox_results$significance[univariate_cox_results$p_value < 0.01] <- "**"
univariate_cox_results$significance[univariate_cox_results$p_value < 0.001] <- "***"

# 5.2 Univariate Cox analysis of high/low expression groups
univariate_cox_group_results <- data.frame(
  Marker = character(),
  HR = numeric(),
  lower_CI = numeric(),
  upper_CI = numeric(),
  p_value = numeric(),
  stringsAsFactors = FALSE
)

for (marker in markers) {
  group_var <- paste0(marker, "_group")
  formula <- as.formula(paste0("Surv(os_months, OS_event) ~ ", group_var))
  cox_model <- coxph(formula, data = marker_groups)
  summary_cox <- summary(cox_model)
  
  # Extract HR and 95% CI
  hr <- exp(coef(cox_model))
  ci <- exp(confint(cox_model))
  
  univariate_cox_group_results <- rbind(
    univariate_cox_group_results,
    data.frame(
      Marker = paste0(marker, " (High vs. Low)"),
      HR = hr,
      lower_CI = ci[1],
      upper_CI = ci[2],
      p_value = summary_cox$coefficients[, "Pr(>|z|)"]
    )
  )
}

# Add significance markers for p-values
univariate_cox_group_results$significance <- ifelse(univariate_cox_group_results$p_value < 0.05, "*", "")
univariate_cox_group_results$significance[univariate_cox_group_results$p_value < 0.01] <- "**"
univariate_cox_group_results$significance[univariate_cox_group_results$p_value < 0.001] <- "***"

# ====== 6. Multivariate Cox regression ======
# 6.1 Multivariate Cox analysis based on continuous expression values
multivariate_formula <- as.formula(paste0("Surv(os_months, OS_event) ~ ", paste(markers, collapse = " + ")))
multivariate_cox <- coxph(multivariate_formula, data = analysis_data)
multi_cox_summary <- summary(multivariate_cox)

# 6.2 Tidy up the multivariate Cox results
multi_cox_results <- data.frame(
  Marker = names(coef(multivariate_cox)),
  HR = exp(coef(multivariate_cox)),
  lower_CI = exp(confint(multivariate_cox))[, 1],
  upper_CI = exp(confint(multivariate_cox))[, 2],
  p_value = multi_cox_summary$coefficients[, "Pr(>|z|)"]
)

# Add significance markers for p-values
multi_cox_results$significance <- ifelse(multi_cox_results$p_value < 0.05, "*", "")
multi_cox_results$significance[multi_cox_results$p_value < 0.01] <- "**"
multi_cox_results$significance[multi_cox_results$p_value < 0.001] <- "***"

# ====== 7. Draw forest plot ======
# 7.1 Univariate Cox regression forest plot
create_forest_plot <- function(cox_results, title) {
  # Prepare data
  plot_data <- cox_results %>%
    mutate(
      HR_CI = paste0(round(HR, 2), " (", round(lower_CI, 2), "-", round(upper_CI, 2), ")"),
      p_formatted = ifelse(p_value < 0.001, "< 0.001", round(p_value, 3)),
      Marker = factor(Marker, levels = rev(Marker))
    )
  
  # create forest plot
  forest_plot <- ggplot(plot_data, aes(y = Marker)) +
    # add a vertical reference line
    geom_vline(xintercept = 1, linetype = "dashed", color = "darkgray") +
    # add the HR point and confidence interval
    geom_point(aes(x = HR), size = 3) +
    geom_errorbarh(aes(xmin = lower_CI, xmax = upper_CI), height = 0.2) +
    # add HR and p-value labels
    geom_text(aes(x = max(upper_CI) * 1.1, label = HR_CI), hjust = 0) +
    geom_text(aes(x = max(upper_CI) * 1.5, label = paste0("p = ", p_formatted, " ", significance)), hjust = 0) +
    # set the x-axis range and title
    scale_x_continuous(
      trans = "log10",
      breaks = c(0.1, 0.5, 1, 2, 5),
      limits = c(min(plot_data$lower_CI) * 0.8, max(plot_data$upper_CI) * 2)
    ) +
    labs(
      title = title,
      x = "Hazard Ratio (log scale)",
      y = ""
    ) +
    theme_minimal() +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text.y = element_text(face = "bold")
    )
  
  return(forest_plot)
}

# Create univariate and multivariate Cox regression forest plots
uni_forest_continuous <- create_forest_plot(univariate_cox_results, "Univariate Cox - Continuous Expression")
uni_forest_groups <- create_forest_plot(univariate_cox_group_results, "Univariate Cox - High vs. Low Expression")
multi_forest <- create_forest_plot(multi_cox_results, "Multivariate Cox Analysis")

# ====== 8. ROC curve analysis ======
# Compute ROC curves for survival prediction of each marker
create_time_roc <- function(marker, time_points = c(12, 36, 60)) {
  # Extract expression values
  marker_values <- analysis_data[[marker]]
  
  # compute time-dependent ROC curve
  time_roc_result <- try({
    timeROC(
      T = analysis_data$os_months,
      delta = analysis_data$OS_event,
      marker = marker_values,
      cause = 1,
      times = time_points,
      ROC = TRUE
    )
  }, silent = TRUE)
  
  if (inherits(time_roc_result, "try-error")) {
    return(NULL)
  }
  
  # create ROC curve plot
  auc_values <- sapply(1:length(time_points), function(i) {
    round(time_roc_result$AUC[i], 3)
  })
  
  auc_text <- paste0(
    time_points, "-month AUC: ", auc_values
  )
  
  # plot ROC curve
  plot_data <- data.frame()
  for (i in 1:length(time_points)) {
    temp <- data.frame(
      FPR = time_roc_result$FP[, i],
      TPR = time_roc_result$TP[, i],
      Time = paste0(time_points[i], " months")
    )
    plot_data <- rbind(plot_data, temp)
  }
  
  plot_data$Time <- factor(plot_data$Time, levels = paste0(time_points, " months"))
  
  p <- ggplot(plot_data, aes(x = FPR, y = TPR, color = Time)) +
    geom_line(size = 1) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "darkgray") +
    scale_color_brewer(palette = "Set1") +
    labs(
      title = paste0(marker, " Survival Prediction"),
      x = "False Positive Rate",
      y = "True Positive Rate"
    ) +
    theme_bw() +
    theme(legend.position = "bottom") +
    coord_equal() +
    annotate(
      "text",
      x = 0.75, y = 0.25,
      label = paste(auc_text, collapse = "\n"),
      hjust = 0, size = 3
    )
  
  return(p)
}

# Create time-dependent ROC curves for each marker
time_roc_plots <- lapply(markers, create_time_roc)
names(time_roc_plots) <- markers

# ====== 9. Draw combined heatmap ======
# Prepare heatmap data
heatmap_data <- analysis_data[, markers]
rownames(heatmap_data) <- analysis_data$ID

# Prepare annotation data
annotation_data <- data.frame(
  row.names = analysis_data$ID
)

# For each marker, add its high/low grouping to the annotation data
for (marker in markers) {
  group_var <- paste0(marker, "_group")
  annotation_data[[group_var]] <- marker_groups[[group_var]]
}

# Set the annotation colours
ann_colors <- list()
for (marker in markers) {
  group_var <- paste0(marker, "_group")
  ann_colors[[group_var]] <- c("Low" = "#1B9E77", "High" = "#D95F02")
}

# Plot the heatmap
expression_heatmap <- pheatmap(
  t(scale(heatmap_data)),  # transpose and Z-score normalization
  annotation_col = annotation_data,
  annotation_colors = ann_colors,
  clustering_distance_rows = "correlation",
  clustering_distance_cols = "correlation",
  clustering_method = "ward.D2",
  show_colnames = FALSE,
  main = "Expression Patterns and Survival Groups",
  annotation_names_col = FALSE,
  fontsize_row = 10,
  angle_col = 45
)

# ====== 10. Combine survival risk scores ======
# 10.1 Risk score from the multivariate Cox model
# Extract significant markers
sig_markers <- multi_cox_results$Marker[multi_cox_results$p_value < 0.05]

if (length(sig_markers) > 0) {
  # create risk score
  risk_score <- rep(0, nrow(analysis_data))
  
  for (marker in sig_markers) {
    # get the coefficients
    coef_val <- coef(multivariate_cox)[marker]
    risk_score <- risk_score + coef_val * analysis_data[[marker]]
  }
  
  # Add risk scores to the data
  analysis_data$risk_score <- risk_score
  
  # split into high/low risk groups by median
  analysis_data$risk_group <- ifelse(risk_score >= median(risk_score), "High Risk", "Low Risk")
  
  # survival curve for the risk score
  risk_fit <- survfit(Surv(os_months, OS_event) ~ risk_group, data = analysis_data)
  
  risk_plot <- ggsurvplot(
    risk_fit,
    data = analysis_data,
    palette = c("#1B9E77", "#D95F02"),
    pval = TRUE,
    pval.method = TRUE,
    conf.int = TRUE,
    xlab = "Time (months)",
    ylab = "Overall Survival Probability",
    legend.title = "Risk Group",
    legend.labs = c("Low Risk", "High Risk"),
    risk.table = TRUE,
    risk.table.height = 0.3,
    ggtheme = theme_bw(),
    title = "Combined Risk Score and Survival"
  )
  
  # risk score distribution plot
  risk_dist_plot <- ggplot(analysis_data, aes(x = risk_score, fill = risk_group)) +
    geom_density(alpha = 0.6) +
    scale_fill_manual(values = c("Low Risk" = "#1B9E77", "High Risk" = "#D95F02")) +
    labs(
      title = "Risk Score Distribution",
      x = "Risk Score",
      y = "Density"
    ) +
    theme_bw() +
    theme(legend.position = "bottom")
  
  # 10.2 ROC curve for the risk score
  risk_roc <- try({
    timeROC(
      T = analysis_data$os_months,
      delta = analysis_data$OS_event,
      marker = analysis_data$risk_score,
      cause = 1,
      times = c(12, 36, 60),
      ROC = TRUE
    )
  }, silent = TRUE)
  
  if (!inherits(risk_roc, "try-error")) {
    risk_auc_values <- round(risk_roc$AUC, 3)
    
    risk_auc_text <- paste0(
      c(12, 36, 60), "-month AUC: ", risk_auc_values
    )
    
    risk_roc_data <- data.frame()
    for (i in 1:length(c(12, 36, 60))) {
      temp <- data.frame(
        FPR = risk_roc$FP[, i],
        TPR = risk_roc$TP[, i],
        Time = paste0(c(12, 36, 60)[i], " months")
      )
      risk_roc_data <- rbind(risk_roc_data, temp)
    }
    
    risk_roc_data$Time <- factor(risk_roc_data$Time, levels = paste0(c(12, 36, 60), " months"))
    
    risk_roc_plot <- ggplot(risk_roc_data, aes(x = FPR, y = TPR, color = Time)) +
      geom_line(size = 1) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "darkgray") +
      scale_color_brewer(palette = "Set1") +
      labs(
        title = "Combined Risk Score Survival Prediction",
        x = "False Positive Rate",
        y = "True Positive Rate"
      ) +
      theme_bw() +
      theme(legend.position = "bottom") +
      coord_equal() +
      annotate(
        "text",
        x = 0.75, y = 0.25,
        label = paste(risk_auc_text, collapse = "\n"),
        hjust = 0, size = 3
      )
  }
}

# ====== 11. Output results ======
# 11.1 Print univariate Cox regression results
print(knitr::kable(univariate_cox_results, 
                   caption = "Univariate Cox Regression - Continuous Expression",
                   digits = 3))

print(knitr::kable(univariate_cox_group_results, 
                   caption = "Univariate Cox Regression - High vs. Low Expression",
                   digits = 3))

# 11.2 Print multivariate Cox regression results
print(knitr::kable(multi_cox_results, 
                   caption = "Multivariate Cox Regression",
                   digits = 3))

# 11.3 Output the forest plot
print(uni_forest_continuous)
print(uni_forest_groups)
print(multi_forest)

# 11.4 Output survival curves for each marker
for (marker in markers) {
  print(survival_plots[[marker]])
}

# 11.5 Output ROC curves for each marker
for (marker in markers) {
  if (!is.null(time_roc_plots[[marker]])) {
    print(time_roc_plots[[marker]])
  }
}

# 11.6 Output the expression heatmap
print(expression_heatmap)

# 11.7 If a risk score was created, output its plots
if (exists("risk_plot")) {
  print(risk_plot)
  print(risk_dist_plot)
  
  if (exists("risk_roc_plot")) {
    print(risk_roc_plot)
  }
}

# ====== 12. Export data tables ======
# Create an Excel file with all analysis results
if (requireNamespace("openxlsx", quietly = TRUE)) {
  library(openxlsx)
  
  wb <- createWorkbook()
  
  # Add univariate Cox regression results
  addWorksheet(wb, "Univariate Cox - Continuous")
  writeData(wb, "Univariate Cox - Continuous", univariate_cox_results)
  
  addWorksheet(wb, "Univariate Cox - Groups")
  writeData(wb, "Univariate Cox - Groups", univariate_cox_group_results)
  
  # Add multivariate Cox regression results
  addWorksheet(wb, "Multivariate Cox")
  writeData(wb, "Multivariate Cox", multi_cox_results)
  
  # export risk score data (if present)
  if (exists("risk_score")) {
    risk_data <- analysis_data %>%
      select(ID, os_months, OS_event, risk_score, risk_group)
    
    addWorksheet(wb, "Risk Scores")
    writeData(wb, "Risk Scores", risk_data)
  }
  
  # save Excel file
  saveWorkbook(wb, "Marker_Survival_Analysis_Results.xlsx", overwrite = TRUE)
}

# Create a summary figure (combining the most important panels)
if (requireNamespace("ggpubr", quietly = TRUE) & requireNamespace("patchwork", quietly = TRUE)) {
  library(ggpubr)
  library(patchwork)
  
  # Select the survival curve of the marker with the smallest p-value
  min_p_marker <- univariate_cox_results$Marker[which.min(univariate_cox_results$p_value)]
  best_survival_plot <- survival_plots[[min_p_marker]]
  
  # Combine plots
  summary_plot <- (uni_forest_continuous | multi_forest) / 
    (best_survival_plot$plot | (if (exists("risk_plot")) risk_plot$plot else NULL))
  
  print(summary_plot)
  
  # save summary figure
  ggsave("Marker_Survival_Summary.png", summary_plot, width = 12, height = 10, dpi = 300)
}


# ====== Prognostic analysis based on high/low marker expression ======

# --- 1. Load the required R packages ---
library(tidyverse)
library(survival)
library(survminer)
library(gridExtra)

# --- 2. Data preparation ---
# Rename the columns and merge clinical data
analysis_data <- Result_Percent %>%
  rename(ID = 1, NeuroD1 = 2, ASCL2 = 3, SMAD9 = 4, HOXC10 = 5) %>%
  left_join(Clinical, by = "ID") %>%
  filter(!is.na(os_months) & !is.na(OS_event))  # drop samples with missing OS data

# Check data
print(paste("Number of samples used in OS analysis:", nrow(analysis_data)))

# If DFS data are available, prepare the DFS analysis data too
dfs_analysis_data <- Result_Percent %>%
  rename(ID = 1, NeuroD1 = 2, ASCL2 = 3, SMAD9 = 4, HOXC10 = 5) %>%
  left_join(Clinical, by = "ID") %>%
  filter(!is.na(dfs_months) & !is.na(dfs_state))  # drop samples with missing DFS data

print(paste("Number of samples used in DFS analysis:", nrow(dfs_analysis_data)))

# --- 3. Split high/low expression groups by median ---
markers <- c("NeuroD1", "ASCL2", "SMAD9", "HOXC10")

# Create high/low groups for the OS data
os_marker_groups <- analysis_data %>%
  mutate(
    NeuroD1_group = ifelse(NeuroD1 >= median(NeuroD1, na.rm = TRUE), "High", "Low"),
    ASCL2_group = ifelse(ASCL2 >= median(ASCL2, na.rm = TRUE), "High", "Low"),
    SMAD9_group = ifelse(SMAD9 >= median(SMAD9, na.rm = TRUE), "High", "Low"),
    HOXC10_group = ifelse(HOXC10 >= median(HOXC10, na.rm = TRUE), "High", "Low")
  ) %>%
  mutate(across(ends_with("_group"), ~factor(., levels = c("Low", "High"))))

# Create high/low groups for the DFS data
dfs_marker_groups <- dfs_analysis_data %>%
  mutate(
    NeuroD1_group = ifelse(NeuroD1 >= median(NeuroD1, na.rm = TRUE), "High", "Low"),
    ASCL2_group = ifelse(ASCL2 >= median(ASCL2, na.rm = TRUE), "High", "Low"),
    SMAD9_group = ifelse(SMAD9 >= median(SMAD9, na.rm = TRUE), "High", "Low"),
    HOXC10_group = ifelse(HOXC10 >= median(HOXC10, na.rm = TRUE), "High", "Low")
  ) %>%
  mutate(across(ends_with("_group"), ~factor(., levels = c("Low", "High"))))

# Fully rewritten survival analysis function - avoids building the formula dynamically
create_dfs_survival_plot <- function(marker) {
  # get data
  data <- dfs_marker_groups
  group_var <- paste0(marker, "_group")
  
  # check whether the grouping variable exists
  if(!group_var %in% colnames(data)) {
    stop(paste("Grouping variable", group_var, "not found in the data"))
  }
  
  # Remove missing values
  complete_data <- data[!is.na(data$dfs_months) & !is.na(data$dfs_state) & !is.na(data[[group_var]]), ]
  
  # Create the survival object and grouping vector directly
  surv_obj <- Surv(complete_data$dfs_months, complete_data$dfs_state)
  group_vec <- complete_data[[group_var]]
  
  # create survfit object
  fit <- survfit(surv_obj ~ group_vec)
  
  # compute p value
  log_rank <- survdiff(surv_obj ~ group_vec)
  p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
  
  # compute hazard ratio
  cox_model <- coxph(surv_obj ~ group_vec)
  
  # Safely extract HR and CI
  if(length(coef(cox_model)) > 0 && !is.na(coef(cox_model)[1])) {
    hr <- round(exp(coef(cox_model)), 2)
    ci <- round(exp(confint(cox_model)), 2)
    hr_text <- paste0("HR = ", hr, " (95% CI: ", ci[1], "-", ci[2], ")")
  } else {
    hr_text <- "HR not available"
  }
  
  # Prepare data for ggsurvplot - rename grouping column to standard name
  plot_data <- complete_data
  plot_data$group <- plot_data[[group_var]]
  
  # Recreate the survfit object for plotting
  fit_plot <- survfit(Surv(dfs_months, dfs_state) ~ group, data = plot_data)
  
  # create survival curve
  p <- ggsurvplot(
    fit_plot,
    data = plot_data,
    palette = c("#00AFBB", "#FC4E07"),
    pval = TRUE,
    conf.int = TRUE,
    xlab = "Time (months)",
    ylab = "Disease-Free Survival Probability",
    legend.title = paste0(marker, " Expression"),
    legend.labs = c("High", "Low"),  # note: this order may need adjusting
    risk.table = TRUE,
    risk.table.height = 0.25,
    ggtheme = theme_bw(),
    title = paste0("DFS: ", marker, " Expression")
  )
  
  # Add hazard ratio annotation
  if(!is.na(max(plot_data$dfs_months, na.rm = TRUE))) {
    max_time <- max(plot_data$dfs_months, na.rm = TRUE)
    p$plot <- p$plot + 
      annotate("text", x = max_time * 0.7, 
               y = 0.2, label = hr_text, size = 3.5)
  }
  
  return(p)
}

# Rewrite the OS survival analysis function the same way
create_os_survival_plot <- function(marker) {
  # get data
  data <- os_marker_groups
  group_var <- paste0(marker, "_group")
  
  # check whether the grouping variable exists
  if(!group_var %in% colnames(data)) {
    stop(paste("Grouping variable", group_var, "not found in the data"))
  }
  
  # Remove missing values
  complete_data <- data[!is.na(data$os_months) & !is.na(data$OS_event) & !is.na(data[[group_var]]), ]
  
  # Create the survival object and grouping vector directly
  surv_obj <- Surv(complete_data$os_months, complete_data$OS_event)
  group_vec <- complete_data[[group_var]]
  
  # create survfit object
  fit <- survfit(surv_obj ~ group_vec)
  
  # compute p value
  log_rank <- survdiff(surv_obj ~ group_vec)
  p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
  
  # compute hazard ratio
  cox_model <- coxph(surv_obj ~ group_vec)
  
  # Safely extract HR and CI
  if(length(coef(cox_model)) > 0 && !is.na(coef(cox_model)[1])) {
    hr <- round(exp(coef(cox_model)), 2)
    ci <- round(exp(confint(cox_model)), 2)
    hr_text <- paste0("HR = ", hr, " (95% CI: ", ci[1], "-", ci[2], ")")
  } else {
    hr_text <- "HR not available"
  }
  
  # Prepare data for ggsurvplot - rename grouping column to standard name
  plot_data <- complete_data
  plot_data$group <- plot_data[[group_var]]
  
  # Recreate the survfit object for plotting
  fit_plot <- survfit(Surv(os_months, OS_event) ~ group, data = plot_data)
  
  # create survival curve
  p <- ggsurvplot(
    fit_plot,
    data = plot_data,
    palette = c("#2E9FDF", "#E7B800"),
    pval = TRUE,
    conf.int = TRUE,
    xlab = "Time (months)",
    ylab = "Overall Survival Probability",
    legend.title = paste0(marker, " Expression"),
    legend.labs = c("High", "Low"),  # note: this order may need adjusting
    risk.table = TRUE,
    risk.table.height = 0.25,
    ggtheme = theme_bw(),
    title = paste0("OS: ", marker, " Expression")
  )
  
  # Add hazard ratio annotation
  if(!is.na(max(plot_data$os_months, na.rm = TRUE))) {
    max_time <- max(plot_data$os_months, na.rm = TRUE)
    p$plot <- p$plot + 
      annotate("text", x = max_time * 0.7, 
               y = 0.2, label = hr_text, size = 3.5)
  }
  
  return(p)
}

# Test one marker first to see whether it works
print("=== Test a single marker ===")
test_marker <- "NeuroD1"
print(paste("Testing", test_marker))

# Check data
print("Check the first rows of the DFS data:")
print(head(dfs_marker_groups[, c("dfs_months", "dfs_state", paste0(test_marker, "_group"))]))

print("Check the first rows of the OS data:")
print(head(os_marker_groups[, c("os_months", "OS_event", paste0(test_marker, "_group"))]))

# Test DFS
tryCatch({
  test_dfs_plot <- create_dfs_survival_plot(test_marker)
  print("DFS test passed!")
  print(test_dfs_plot)
}, error = function(e) {
  print(paste("DFS test failed:", e$message))
  print("Detailed error:")
  print(e)
})

# Test OS
tryCatch({
  test_os_plot <- create_os_survival_plot(test_marker)
  print("OS test passed!")
  print(test_os_plot)
}, error = function(e) {
  print(paste("OS test failed:", e$message))
  print("Detailed error:")
  print(e)
})

# --- 5. Create OS survival curves for each marker ---
print("=== Creating OS survival curves ===")
os_survival_plots <- list()

for(i in 1:length(markers)) {
  marker <- markers[i]
  print(paste("Processing", marker, "OS analysis..."))
  
  tryCatch({
    os_survival_plots[[marker]] <- create_os_survival_plot(marker)
    print(paste(marker, "OS analysis complete"))
  }, error = function(e) {
    print(paste("Error processing", marker, ":", e$message))
  })
}

# Show the OS survival curves
for(marker in names(os_survival_plots)) {
  print(os_survival_plots[[marker]])
}

# --- 6. Create DFS survival curves for each marker ---
print("=== Creating DFS survival curves ===")
dfs_survival_plots <- list()

for(i in 1:length(markers)) {
  marker <- markers[i]
  print(paste("Processing", marker, "DFS analysis..."))
  
  tryCatch({
    dfs_survival_plots[[marker]] <- create_dfs_survival_plot(marker)
    print(paste(marker, "DFS analysis complete"))
  }, error = function(e) {
    print(paste("Error processing", marker, ":", e$message))
  })
}

# Show the DFS survival curves
for(marker in names(dfs_survival_plots)) {
  print(dfs_survival_plots[[marker]])
}

# --- 7. Build the summary statistics table ---
print("=== Build summary statistics table ===")

# Summary of OS analysis results
os_results <- data.frame(
  Marker = character(),
  HR = numeric(),
  CI_lower = numeric(),
  CI_upper = numeric(),
  P_value = numeric(),
  stringsAsFactors = FALSE
)

for(marker in markers) {
  group_var <- paste0(marker, "_group")
  
  tryCatch({
    surv_formula <- as.formula(paste("Surv(os_months, OS_event) ~", group_var))
    cox <- coxph(surv_formula, data = os_marker_groups)
    log_rank <- survdiff(surv_formula, data = os_marker_groups)
    
    if(length(coef(cox)) > 0) {
      hr <- exp(coef(cox))
      ci <- exp(confint(cox))
      p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
      
      os_results <- rbind(os_results, data.frame(
        Marker = marker,
        HR = round(hr, 3),
        CI_lower = round(ci[1], 3),
        CI_upper = round(ci[2], 3),
        P_value = round(p_value, 3)
      ))
    }
  }, error = function(e) {
    print(paste("Error computing OS statistics for", marker, ":", e$message))
  })
}

print("=== Summary of OS analysis results ===")
print(os_results)

# Summary of DFS analysis results
dfs_results <- data.frame(
  Marker = character(),
  HR = numeric(),
  CI_lower = numeric(),
  CI_upper = numeric(),
  P_value = numeric(),
  stringsAsFactors = FALSE
)

for(marker in markers) {
  group_var <- paste0(marker, "_group")
  
  tryCatch({
    surv_formula <- as.formula(paste("Surv(dfs_months, dfs_state) ~", group_var))
    cox <- coxph(surv_formula, data = dfs_marker_groups)
    log_rank <- survdiff(surv_formula, data = dfs_marker_groups)
    
    if(length(coef(cox)) > 0) {
      hr <- exp(coef(cox))
      ci <- exp(confint(cox))
      p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
      
      dfs_results <- rbind(dfs_results, data.frame(
        Marker = marker,
        HR = round(hr, 3),
        CI_lower = round(ci[1], 3),
        CI_upper = round(ci[2], 3),
        P_value = round(p_value, 3)
      ))
    }
  }, error = function(e) {
    print(paste("Error computing DFS statistics for", marker, ":", e$message))
  })
}

print("=== Summary of DFS analysis results ===")
print(dfs_results)

# --- 8. Inspect sample distribution per group ---
print("=== Sample distribution by high/low expression group for each marker in OS analysis ===")
for(marker in markers) {
  group_var <- paste0(marker, "_group")
  cat("\n", marker, ":\n")
  print(table(os_marker_groups[[group_var]]))
}

print("\n=== Sample distribution by high/low expression group for each marker in DFS analysis ===")
for(marker in markers) {
  group_var <- paste0(marker, "_group")
  cat("\n", marker, ":\n")
  print(table(dfs_marker_groups[[group_var]]))
}

# ====== Prognostic analysis based on optimal marker cutoff ======

# --- 1. Load the required R packages ---
library(tidyverse)
library(survival)
library(survminer)
library(gridExtra)
library(maxstat)  # for the maximally selected statistic method

# --- 2. Data preparation ---
# Rename the columns and merge clinical data
analysis_data <- Result_Percent %>%
  rename(ID = 1, NeuroD1 = 2, ASCL2 = 3, SMAD9 = 4, HOXC10 = 5) %>%
  left_join(Clinical, by = "ID") %>%
  filter(!is.na(os_months) & !is.na(OS_event))  # drop samples with missing OS data

# Check data
print(paste("Number of samples used in OS analysis:", nrow(analysis_data)))

# If DFS data are available, prepare the DFS analysis data too
dfs_analysis_data <- Result_Percent %>%
  rename(ID = 1, NeuroD1 = 2, ASCL2 = 3, SMAD9 = 4, HOXC10 = 5) %>%
  left_join(Clinical, by = "ID") %>%
  filter(!is.na(dfs_months) & !is.na(dfs_state))  # drop samples with missing DFS data

print(paste("Number of samples used in DFS analysis:", nrow(dfs_analysis_data)))

# --- 3. Define the marker list ---
markers <- c("NeuroD1", "ASCL2", "SMAD9", "HOXC10")

# --- 4. Group by optimal cutoff ---
# 4.1 Optimal cutoff for OS data
print("=== Computing the optimal cutoff for OS data ===")
os_cutpoints <- list()
os_marker_groups <- analysis_data

for(i in 1:length(markers)) {
  marker <- markers[i]
  
  tryCatch({
    # use surv_cutpoint to determine the optimal cutoff
    res.cut <- surv_cutpoint(
      data = analysis_data,
      time = "os_months",
      event = "OS_event",
      variables = marker,
      minprop = 0.1,  # at least 10% of the samples per group
      progressbar = FALSE
    )
    
    # extract the cutoff
    cutpoint <- res.cut$cutpoint[1, "cutpoint"]
    os_cutpoints[[marker]] <- cutpoint
    
    # group by the cutoff
    group_var <- paste0(marker, "_group")
    os_marker_groups[[group_var]] <- ifelse(
      os_marker_groups[[marker]] >= cutpoint, 
      "High", "Low"
    )
    os_marker_groups[[group_var]] <- factor(
      os_marker_groups[[group_var]], 
      levels = c("Low", "High")
    )
    
    print(paste(marker, "optimal OS cutpoint:", round(cutpoint, 2)))
    
  }, error = function(e) {
    print(paste("Error computing OS optimal cutpoint for", marker, ":", e$message))
    
    # fall back to the median on error
    cutpoint <- median(analysis_data[[marker]], na.rm = TRUE)
    os_cutpoints[[marker]] <- cutpoint
    
    # split at the median
    group_var <- paste0(marker, "_group")
    os_marker_groups[[group_var]] <- ifelse(
      os_marker_groups[[marker]] >= cutpoint, 
      "High", "Low"
    )
    os_marker_groups[[group_var]] <- factor(
      os_marker_groups[[group_var]], 
      levels = c("Low", "High")
    )
    
    print(paste(marker, "using median as cutpoint:", round(cutpoint, 2), "(due to error)"))
  })
}

# 4.2 Optimal cutoff for DFS data
print("=== Computing the optimal cutoff for DFS data ===")
dfs_cutpoints <- list()
dfs_marker_groups <- dfs_analysis_data

for(i in 1:length(markers)) {
  marker <- markers[i]
  
  tryCatch({
    # use surv_cutpoint to determine the optimal cutoff
    res.cut <- surv_cutpoint(
      data = dfs_analysis_data,
      time = "dfs_months",
      event = "dfs_state",
      variables = marker,
      minprop = 0.1,  # at least 10% of the samples per group
      progressbar = FALSE
    )
    
    # extract the cutoff
    cutpoint <- res.cut$cutpoint[1, "cutpoint"]
    dfs_cutpoints[[marker]] <- cutpoint
    
    # group by the cutoff
    group_var <- paste0(marker, "_group")
    dfs_marker_groups[[group_var]] <- ifelse(
      dfs_marker_groups[[marker]] >= cutpoint, 
      "High", "Low"
    )
    dfs_marker_groups[[group_var]] <- factor(
      dfs_marker_groups[[group_var]], 
      levels = c("Low", "High")
    )
    
    print(paste(marker, "optimal DFS cutpoint:", round(cutpoint, 2)))
    
  }, error = function(e) {
    print(paste("Error computing DFS optimal cutpoint for", marker, ":", e$message))
    
    # fall back to the median on error
    cutpoint <- median(dfs_analysis_data[[marker]], na.rm = TRUE)
    dfs_cutpoints[[marker]] <- cutpoint
    
    # split at the median
    group_var <- paste0(marker, "_group")
    dfs_marker_groups[[group_var]] <- ifelse(
      dfs_marker_groups[[marker]] >= cutpoint, 
      "High", "Low"
    )
    dfs_marker_groups[[group_var]] <- factor(
      dfs_marker_groups[[group_var]], 
      levels = c("Low", "High")
    )
    
    print(paste(marker, "using median as cutpoint:", round(cutpoint, 2), "(due to error)"))
  })
}

# --- 5. Create the survival analysis function ---
# DFS survival analysis function
create_dfs_survival_plot <- function(marker) {
  # get data
  data <- dfs_marker_groups
  group_var <- paste0(marker, "_group")
  cutpoint <- dfs_cutpoints[[marker]]
  
  # check whether the grouping variable exists
  if(!group_var %in% colnames(data)) {
    stop(paste("Grouping variable", group_var, "not found in the data"))
  }
  
  # Remove missing values
  complete_data <- data[!is.na(data$dfs_months) & !is.na(data$dfs_state) & !is.na(data[[group_var]]), ]
  
  # Create the survival object and grouping vector directly
  surv_obj <- Surv(complete_data$dfs_months, complete_data$dfs_state)
  group_vec <- complete_data[[group_var]]
  
  # create survfit object
  fit <- survfit(surv_obj ~ group_vec)
  
  # compute p value
  log_rank <- survdiff(surv_obj ~ group_vec)
  p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
  
  # compute hazard ratio
  cox_model <- coxph(surv_obj ~ group_vec)
  
  # Safely extract HR and CI
  if(length(coef(cox_model)) > 0 && !is.na(coef(cox_model)[1])) {
    hr <- round(exp(coef(cox_model)), 2)
    ci <- round(exp(confint(cox_model)), 2)
    hr_text <- paste0("HR = ", hr, " (95% CI: ", ci[1], "-", ci[2], ")")
  } else {
    hr_text <- "HR not available"
  }
  
  # Prepare data for ggsurvplot - rename grouping column to standard name
  plot_data <- complete_data
  plot_data$group <- plot_data[[group_var]]
  
  # Recreate the survfit object for plotting
  fit_plot <- survfit(Surv(dfs_months, dfs_state) ~ group, data = plot_data)
  
  # create survival curve
  p <- ggsurvplot(
    fit_plot,
    data = plot_data,
    palette = c("#00AFBB", "#FC4E07"),
    pval = TRUE,
    conf.int = TRUE,
    xlab = "Time (months)",
    ylab = "Disease-Free Survival Probability",
    legend.title = paste0(marker, " Expression"),
    legend.labs = c("Low", "High"),
    risk.table = TRUE,
    risk.table.height = 0.25,
    ggtheme = theme_bw(),
    title = paste0("DFS: ", marker, " Expression (cutpoint = ", round(cutpoint, 2), ")")
  )
  
  # Add hazard ratio annotation
  if(!is.na(max(plot_data$dfs_months, na.rm = TRUE))) {
    max_time <- max(plot_data$dfs_months, na.rm = TRUE)
    p$plot <- p$plot + 
      annotate("text", x = max_time * 0.7, 
               y = 0.2, label = hr_text, size = 3.5)
  }
  
  return(p)
}

# OS survival analysis function
create_os_survival_plot <- function(marker) {
  # get data
  data <- os_marker_groups
  group_var <- paste0(marker, "_group")
  cutpoint <- os_cutpoints[[marker]]
  
  # check whether the grouping variable exists
  if(!group_var %in% colnames(data)) {
    stop(paste("Grouping variable", group_var, "not found in the data"))
  }
  
  # Remove missing values
  complete_data <- data[!is.na(data$os_months) & !is.na(data$OS_event) & !is.na(data[[group_var]]), ]
  
  # Create the survival object and grouping vector directly
  surv_obj <- Surv(complete_data$os_months, complete_data$OS_event)
  group_vec <- complete_data[[group_var]]
  
  # create survfit object
  fit <- survfit(surv_obj ~ group_vec)
  
  # compute p value
  log_rank <- survdiff(surv_obj ~ group_vec)
  p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
  
  # compute hazard ratio
  cox_model <- coxph(surv_obj ~ group_vec)
  
  # Safely extract HR and CI
  if(length(coef(cox_model)) > 0 && !is.na(coef(cox_model)[1])) {
    hr <- round(exp(coef(cox_model)), 2)
    ci <- round(exp(confint(cox_model)), 2)
    hr_text <- paste0("HR = ", hr, " (95% CI: ", ci[1], "-", ci[2], ")")
  } else {
    hr_text <- "HR not available"
  }
  
  # Prepare data for ggsurvplot - rename grouping column to standard name
  plot_data <- complete_data
  plot_data$group <- plot_data[[group_var]]
  
  # Recreate the survfit object for plotting
  fit_plot <- survfit(Surv(os_months, OS_event) ~ group, data = plot_data)
  
  # create survival curve
  p <- ggsurvplot(
    fit_plot,
    data = plot_data,
    palette = c("#2E9FDF", "#E7B800"),
    pval = TRUE,
    conf.int = TRUE,
    xlab = "Time (months)",
    ylab = "Overall Survival Probability",
    legend.title = paste0(marker, " Expression"),
    legend.labs = c("Low", "High"),
    risk.table = TRUE,
    risk.table.height = 0.25,
    ggtheme = theme_bw(),
    title = paste0("OS: ", marker, " Expression (cutpoint = ", round(cutpoint, 2), ")")
  )
  
  # Add hazard ratio annotation
  if(!is.na(max(plot_data$os_months, na.rm = TRUE))) {
    max_time <- max(plot_data$os_months, na.rm = TRUE)
    p$plot <- p$plot + 
      annotate("text", x = max_time * 0.7, 
               y = 0.2, label = hr_text, size = 3.5)
  }
  
  return(p)
}

# --- 6. Test individual markers ---
print("=== Test a single marker ===")
test_marker <- "NeuroD1"
print(paste("Testing", test_marker))

# Check data
print("Check the first rows of the DFS data:")
print(head(dfs_marker_groups[, c("dfs_months", "dfs_state", paste0(test_marker, "_group"))]))

print("Check the first rows of the OS data:")
print(head(os_marker_groups[, c("os_months", "OS_event", paste0(test_marker, "_group"))]))

# Test DFS
tryCatch({
  test_dfs_plot <- create_dfs_survival_plot(test_marker)
  print("DFS test passed!")
  print(test_dfs_plot)
}, error = function(e) {
  print(paste("DFS test failed:", e$message))
  print("Detailed error:")
  print(e)
})

# Test OS
tryCatch({
  test_os_plot <- create_os_survival_plot(test_marker)
  print("OS test passed!")
  print(test_os_plot)
}, error = function(e) {
  print(paste("OS test failed:", e$message))
  print("Detailed error:")
  print(e)
})

# --- 7. Create OS survival curves for each marker ---
print("=== Creating OS survival curves ===")
os_survival_plots <- list()

for(i in 1:length(markers)) {
  marker <- markers[i]
  print(paste("Processing", marker, "OS analysis..."))
  
  tryCatch({
    os_survival_plots[[marker]] <- create_os_survival_plot(marker)
    print(paste(marker, "OS analysis complete"))
  }, error = function(e) {
    print(paste("Error processing", marker, ":", e$message))
  })
}

# Show the OS survival curves
for(marker in names(os_survival_plots)) {
  print(os_survival_plots[[marker]])
}

# --- 8. Create DFS survival curves for each marker ---
print("=== Creating DFS survival curves ===")
dfs_survival_plots <- list()

for(i in 1:length(markers)) {
  marker <- markers[i]
  print(paste("Processing", marker, "DFS analysis..."))
  
  tryCatch({
    dfs_survival_plots[[marker]] <- create_dfs_survival_plot(marker)
    print(paste(marker, "DFS analysis complete"))
  }, error = function(e) {
    print(paste("Error processing", marker, ":", e$message))
  })
}

# Show the DFS survival curves
for(marker in names(dfs_survival_plots)) {
  print(dfs_survival_plots[[marker]])
}

# --- 9. Build the summary statistics table ---
print("=== Build summary statistics table ===")

# Summary of OS analysis results
os_results <- data.frame(
  Marker = character(),
  Cutpoint = numeric(),
  HR = numeric(),
  CI_lower = numeric(),
  CI_upper = numeric(),
  P_value = numeric(),
  stringsAsFactors = FALSE
)

for(marker in markers) {
  group_var <- paste0(marker, "_group")
  
  tryCatch({
    # use a direct vector approach instead of a formula
    complete_data <- os_marker_groups[!is.na(os_marker_groups$os_months) & 
                                        !is.na(os_marker_groups$OS_event) & 
                                        !is.na(os_marker_groups[[group_var]]), ]
    
    surv_obj <- Surv(complete_data$os_months, complete_data$OS_event)
    group_vec <- complete_data[[group_var]]
    
    cox <- coxph(surv_obj ~ group_vec)
    log_rank <- survdiff(surv_obj ~ group_vec)
    
    if(length(coef(cox)) > 0) {
      hr <- exp(coef(cox))
      ci <- exp(confint(cox))
      p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
      
      os_results <- rbind(os_results, data.frame(
        Marker = marker,
        Cutpoint = round(os_cutpoints[[marker]], 3),
        HR = round(hr, 3),
        CI_lower = round(ci[1], 3),
        CI_upper = round(ci[2], 3),
        P_value = round(p_value, 4)
      ))
    }
  }, error = function(e) {
    print(paste("Error computing OS statistics for", marker, ":", e$message))
  })
}

print("=== Summary of OS analysis results ===")
print(os_results)

# Summary of DFS analysis results
dfs_results <- data.frame(
  Marker = character(),
  Cutpoint = numeric(),
  HR = numeric(),
  CI_lower = numeric(),
  CI_upper = numeric(),
  P_value = numeric(),
  stringsAsFactors = FALSE
)

for(marker in markers) {
  group_var <- paste0(marker, "_group")
  
  tryCatch({
    # use a direct vector approach instead of a formula
    complete_data <- dfs_marker_groups[!is.na(dfs_marker_groups$dfs_months) & 
                                         !is.na(dfs_marker_groups$dfs_state) & 
                                         !is.na(dfs_marker_groups[[group_var]]), ]
    
    surv_obj <- Surv(complete_data$dfs_months, complete_data$dfs_state)
    group_vec <- complete_data[[group_var]]
    
    cox <- coxph(surv_obj ~ group_vec)
    log_rank <- survdiff(surv_obj ~ group_vec)
    
    if(length(coef(cox)) > 0) {
      hr <- exp(coef(cox))
      ci <- exp(confint(cox))
      p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
      
      dfs_results <- rbind(dfs_results, data.frame(
        Marker = marker,
        Cutpoint = round(dfs_cutpoints[[marker]], 3),
        HR = round(hr, 3),
        CI_lower = round(ci[1], 3),
        CI_upper = round(ci[2], 3),
        P_value = round(p_value, 4)
      ))
    }
  }, error = function(e) {
    print(paste("Error computing DFS statistics for", marker, ":", e$message))
  })
}

print("=== Summary of DFS analysis results ===")
print(dfs_results)

# --- 10. Inspect sample distribution per group ---
print("=== Sample distribution by high/low expression group for each marker in OS analysis ===")
for(marker in markers) {
  group_var <- paste0(marker, "_group")
  cat("\n", marker, ":\n")
  print(table(os_marker_groups[[group_var]]))
}

print("\n=== Sample distribution by high/low expression group for each marker in DFS analysis ===")
for(marker in markers) {
  group_var <- paste0(marker, "_group")
  cat("\n", marker, ":\n")
  print(table(dfs_marker_groups[[group_var]]))
}

# --- 11. Save results ---
# Save the OS and DFS result tables
write.csv(os_results, "OS_optimal_cutpoint_results.csv", row.names = FALSE)
write.csv(dfs_results, "DFS_optimal_cutpoint_results.csv", row.names = FALSE)

# Save all survival curves as PDF
pdf("OS_survival_curves_optimal_cutpoint.pdf", width = 10, height = 8)
for(marker in names(os_survival_plots)) {
  print(os_survival_plots[[marker]])
}
dev.off()

pdf("DFS_survival_curves_optimal_cutpoint.pdf", width = 10, height = 8)
for(marker in names(dfs_survival_plots)) {
  print(dfs_survival_plots[[marker]])
}
dev.off()

# Save cutoff values
cutpoints_df <- data.frame(
  Marker = markers,
  OS_cutpoint = sapply(markers, function(m) os_cutpoints[[m]]),
  DFS_cutpoint = sapply(markers, function(m) dfs_cutpoints[[m]])
)
write.csv(cutpoints_df, "optimal_cutpoints.csv", row.names = FALSE)

# Print an analysis-complete message
print("=== Survival analysis based on the optimal cutoff complete ===")
###High/low grouping based on H-score##################
# --- 1. Load the required R packages ---
library(tidyverse)
library(survival)
library(survminer)
library(gridExtra)

# --- 2. Data preparation ---
# Rename the columns and merge clinical data
analysis_data <- Result_IH %>%
  rename(ID = 1, SMAD9 = SMAD9_Score, HOXC10 = HOXC10_Score, 
         NeuroD1 = NeuroD1_Score, ASCL2 = ASCL2_Score) %>%
  left_join(Clinical, by = "ID") %>%
  filter(!is.na(os_months) & !is.na(OS_event))  # drop samples with missing OS data

# Check data
print(paste("Number of samples used in OS analysis:", nrow(analysis_data)))

# If DFS data are available, prepare the DFS analysis data too
dfs_analysis_data <- Result_IH %>%
  rename(ID = 1, SMAD9 = SMAD9_Score, HOXC10 = HOXC10_Score, 
         NeuroD1 = NeuroD1_Score, ASCL2 = ASCL2_Score) %>%
  left_join(Clinical, by = "ID") %>%
  filter(!is.na(dfs_months) & !is.na(dfs_state))  # drop samples with missing DFS data

print(paste("Number of samples used in DFS analysis:", nrow(dfs_analysis_data)))

# --- 3. Split high/low expression groups by median ---
markers <- c("NeuroD1", "ASCL2", "SMAD9", "HOXC10")

# Create high/low groups for the OS data
os_marker_groups <- analysis_data %>%
  mutate(
    NeuroD1_group = ifelse(NeuroD1 >= median(NeuroD1, na.rm = TRUE), "High", "Low"),
    ASCL2_group = ifelse(ASCL2 >= median(ASCL2, na.rm = TRUE), "High", "Low"),
    SMAD9_group = ifelse(SMAD9 >= median(SMAD9, na.rm = TRUE), "High", "Low"),
    HOXC10_group = ifelse(HOXC10 >= median(HOXC10, na.rm = TRUE), "High", "Low")
  ) %>%
  mutate(across(ends_with("_group"), ~factor(., levels = c("Low", "High"))))

# Create high/low groups for the DFS data
dfs_marker_groups <- dfs_analysis_data %>%
  mutate(
    NeuroD1_group = ifelse(NeuroD1 >= median(NeuroD1, na.rm = TRUE), "High", "Low"),
    ASCL2_group = ifelse(ASCL2 >= median(ASCL2, na.rm = TRUE), "High", "Low"),
    SMAD9_group = ifelse(SMAD9 >= median(SMAD9, na.rm = TRUE), "High", "Low"),
    HOXC10_group = ifelse(HOXC10 >= median(HOXC10, na.rm = TRUE), "High", "Low")
  ) %>%
  mutate(across(ends_with("_group"), ~factor(., levels = c("Low", "High"))))

# Fully rewritten survival analysis function - avoids building the formula dynamically
create_dfs_survival_plot <- function(marker) {
  # get data
  data <- dfs_marker_groups
  group_var <- paste0(marker, "_group")
  
  # check whether the grouping variable exists
  if(!group_var %in% colnames(data)) {
    stop(paste("Grouping variable", group_var, "not found in the data"))
  }
  
  # Remove missing values
  complete_data <- data[!is.na(data$dfs_months) & !is.na(data$dfs_state) & !is.na(data[[group_var]]), ]
  
  # Create the survival object and grouping vector directly
  surv_obj <- Surv(complete_data$dfs_months, complete_data$dfs_state)
  group_vec <- complete_data[[group_var]]
  
  # create survfit object
  fit <- survfit(surv_obj ~ group_vec)
  
  # compute p value
  log_rank <- survdiff(surv_obj ~ group_vec)
  p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
  
  # compute hazard ratio
  cox_model <- coxph(surv_obj ~ group_vec)
  
  # Safely extract HR and CI
  if(length(coef(cox_model)) > 0 && !is.na(coef(cox_model)[1])) {
    hr <- round(exp(coef(cox_model)), 2)
    ci <- round(exp(confint(cox_model)), 2)
    hr_text <- paste0("HR = ", hr, " (95% CI: ", ci[1], "-", ci[2], ")")
  } else {
    hr_text <- "HR not available"
  }
  
  # Prepare data for ggsurvplot - rename grouping column to standard name
  plot_data <- complete_data
  plot_data$group <- plot_data[[group_var]]
  
  # Recreate the survfit object for plotting
  fit_plot <- survfit(Surv(dfs_months, dfs_state) ~ group, data = plot_data)
  
  # create survival curve
  p <- ggsurvplot(
    fit_plot,
    data = plot_data,
    palette = c("#00AFBB", "#FC4E07"),
    pval = TRUE,
    conf.int = TRUE,
    xlab = "Time (months)",
    ylab = "Disease-Free Survival Probability",
    legend.title = paste0(marker, " Score"),  # changed to Score
    legend.labs = c("Low", "High"),
    risk.table = TRUE,
    risk.table.height = 0.25,
    ggtheme = theme_bw(),
    title = paste0("DFS: ", marker, " Score")  # changed to Score
  )
  
  # Add hazard ratio annotation
  if(!is.na(max(plot_data$dfs_months, na.rm = TRUE))) {
    max_time <- max(plot_data$dfs_months, na.rm = TRUE)
    p$plot <- p$plot + 
      annotate("text", x = max_time * 0.7, 
               y = 0.2, label = hr_text, size = 3.5)
  }
  
  return(p)
}

# Rewrite the OS survival analysis function the same way
create_os_survival_plot <- function(marker) {
  # get data
  data <- os_marker_groups
  group_var <- paste0(marker, "_group")
  
  # check whether the grouping variable exists
  if(!group_var %in% colnames(data)) {
    stop(paste("Grouping variable", group_var, "not found in the data"))
  }
  
  # Remove missing values
  complete_data <- data[!is.na(data$os_months) & !is.na(data$OS_event) & !is.na(data[[group_var]]), ]
  
  # Create the survival object and grouping vector directly
  surv_obj <- Surv(complete_data$os_months, complete_data$OS_event)
  group_vec <- complete_data[[group_var]]
  
  # create survfit object
  fit <- survfit(surv_obj ~ group_vec)
  
  # compute p value
  log_rank <- survdiff(surv_obj ~ group_vec)
  p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
  
  # compute hazard ratio
  cox_model <- coxph(surv_obj ~ group_vec)
  
  # Safely extract HR and CI
  if(length(coef(cox_model)) > 0 && !is.na(coef(cox_model)[1])) {
    hr <- round(exp(coef(cox_model)), 2)
    ci <- round(exp(confint(cox_model)), 2)
    hr_text <- paste0("HR = ", hr, " (95% CI: ", ci[1], "-", ci[2], ")")
  } else {
    hr_text <- "HR not available"
  }
  
  # Prepare data for ggsurvplot - rename grouping column to standard name
  plot_data <- complete_data
  plot_data$group <- plot_data[[group_var]]
  
  # Recreate the survfit object for plotting
  fit_plot <- survfit(Surv(os_months, OS_event) ~ group, data = plot_data)
  
  # create survival curve
  p <- ggsurvplot(
    fit_plot,
    data = plot_data,
    palette = c("#2E9FDF", "#E7B800"),
    pval = TRUE,
    conf.int = TRUE,
    xlab = "Time (months)",
    ylab = "Overall Survival Probability",
    legend.title = paste0(marker, " Score"),  # changed to Score
    legend.labs = c("Low", "High"),
    risk.table = TRUE,
    risk.table.height = 0.25,
    ggtheme = theme_bw(),
    title = paste0("OS: ", marker, " Score")  # changed to Score
  )
  
  # Add hazard ratio annotation
  if(!is.na(max(plot_data$os_months, na.rm = TRUE))) {
    max_time <- max(plot_data$os_months, na.rm = TRUE)
    p$plot <- p$plot + 
      annotate("text", x = max_time * 0.7, 
               y = 0.2, label = hr_text, size = 3.5)
  }
  
  return(p)
}

# Test one marker first to see whether it works
print("=== Test a single marker ===")
test_marker <- "NeuroD1"
print(paste("Testing", test_marker))

# Check data
print("Check the first rows of the DFS data:")
print(head(dfs_marker_groups[, c("dfs_months", "dfs_state", paste0(test_marker, "_group"))]))

print("Check the first rows of the OS data:")
print(head(os_marker_groups[, c("os_months", "OS_event", paste0(test_marker, "_group"))]))

# Test DFS
tryCatch({
  test_dfs_plot <- create_dfs_survival_plot(test_marker)
  print("DFS test passed!")
  print(test_dfs_plot)
}, error = function(e) {
  print(paste("DFS test failed:", e$message))
  print("Detailed error:")
  print(e)
})

# Test OS
tryCatch({
  test_os_plot <- create_os_survival_plot(test_marker)
  print("OS test passed!")
  print(test_os_plot)
}, error = function(e) {
  print(paste("OS test failed:", e$message))
  print("Detailed error:")
  print(e)
})

# --- 5. Create OS survival curves for each marker ---
print("=== Creating OS survival curves ===")
os_survival_plots <- list()

for(i in 1:length(markers)) {
  marker <- markers[i]
  print(paste("Processing", marker, "OS analysis..."))
  
  tryCatch({
    os_survival_plots[[marker]] <- create_os_survival_plot(marker)
    print(paste(marker, "OS analysis complete"))
  }, error = function(e) {
    print(paste("Error processing", marker, ":", e$message))
  })
}

# Show the OS survival curves
for(marker in names(os_survival_plots)) {
  print(os_survival_plots[[marker]])
}

# --- 6. Create DFS survival curves for each marker ---
print("=== Creating DFS survival curves ===")
dfs_survival_plots <- list()

for(i in 1:length(markers)) {
  marker <- markers[i]
  print(paste("Processing", marker, "DFS analysis..."))
  
  tryCatch({
    dfs_survival_plots[[marker]] <- create_dfs_survival_plot(marker)
    print(paste(marker, "DFS analysis complete"))
  }, error = function(e) {
    print(paste("Error processing", marker, ":", e$message))
  })
}

# Show the DFS survival curves
for(marker in names(dfs_survival_plots)) {
  print(dfs_survival_plots[[marker]])
}

# --- 7. Build the summary statistics table ---
print("=== Build summary statistics table ===")

# Summary of OS analysis results
os_results <- data.frame(
  Marker = character(),
  HR = numeric(),
  CI_lower = numeric(),
  CI_upper = numeric(),
  P_value = numeric(),
  stringsAsFactors = FALSE
)

for(marker in markers) {
  group_var <- paste0(marker, "_group")
  
  tryCatch({
    # use a direct vector approach instead of a formula
    complete_data <- os_marker_groups[!is.na(os_marker_groups$os_months) & 
                                        !is.na(os_marker_groups$OS_event) & 
                                        !is.na(os_marker_groups[[group_var]]), ]
    
    surv_obj <- Surv(complete_data$os_months, complete_data$OS_event)
    group_vec <- complete_data[[group_var]]
    
    cox <- coxph(surv_obj ~ group_vec)
    log_rank <- survdiff(surv_obj ~ group_vec)
    
    if(length(coef(cox)) > 0) {
      hr <- exp(coef(cox))
      ci <- exp(confint(cox))
      p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
      
      os_results <- rbind(os_results, data.frame(
        Marker = marker,
        HR = round(hr, 3),
        CI_lower = round(ci[1], 3),
        CI_upper = round(ci[2], 3),
        P_value = round(p_value, 3)
      ))
    }
  }, error = function(e) {
    print(paste("Error computing OS statistics for", marker, ":", e$message))
  })
}

print("=== Summary of OS analysis results ===")
print(os_results)

# Summary of DFS analysis results
dfs_results <- data.frame(
  Marker = character(),
  HR = numeric(),
  CI_lower = numeric(),
  CI_upper = numeric(),
  P_value = numeric(),
  stringsAsFactors = FALSE
)

for(marker in markers) {
  group_var <- paste0(marker, "_group")
  
  tryCatch({
    # use a direct vector approach instead of a formula
    complete_data <- dfs_marker_groups[!is.na(dfs_marker_groups$dfs_months) & 
                                         !is.na(dfs_marker_groups$dfs_state) & 
                                         !is.na(dfs_marker_groups[[group_var]]), ]
    
    surv_obj <- Surv(complete_data$dfs_months, complete_data$dfs_state)
    group_vec <- complete_data[[group_var]]
    
    cox <- coxph(surv_obj ~ group_vec)
    log_rank <- survdiff(surv_obj ~ group_vec)
    
    if(length(coef(cox)) > 0) {
      hr <- exp(coef(cox))
      ci <- exp(confint(cox))
      p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
      
      dfs_results <- rbind(dfs_results, data.frame(
        Marker = marker,
        HR = round(hr, 3),
        CI_lower = round(ci[1], 3),
        CI_upper = round(ci[2], 3),
        P_value = round(p_value, 3)
      ))
    }
  }, error = function(e) {
    print(paste("Error computing DFS statistics for", marker, ":", e$message))
  })
}

print("=== Summary of DFS analysis results ===")
print(dfs_results)

# --- 8. Inspect sample distribution per group ---
print("=== Sample distribution by high/low expression group for each marker in OS analysis ===")
for(marker in markers) {
  group_var <- paste0(marker, "_group")
  cat("\n", marker, ":\n")
  print(table(os_marker_groups[[group_var]]))
}

print("\n=== Sample distribution by high/low expression group for each marker in DFS analysis ===")
for(marker in markers) {
  group_var <- paste0(marker, "_group")
  cat("\n", marker, ":\n")
  print(table(dfs_marker_groups[[group_var]]))
}

# --- 9. Save results ---
# Save the OS and DFS result tables
write.csv(os_results, "OS_score_results_summary.csv", row.names = FALSE)
write.csv(dfs_results, "DFS_score_results_summary.csv", row.names = FALSE)

# Save all survival curves as PDF
pdf("OS_survival_curves_scores.pdf", width = 10, height = 8)
for(marker in names(os_survival_plots)) {
  print(os_survival_plots[[marker]])
}
dev.off()

pdf("DFS_survival_curves_scores.pdf", width = 10, height = 8)
for(marker in names(dfs_survival_plots)) {
  print(dfs_survival_plots[[marker]])
}
dev.off()

# Print an analysis-complete message
print("=== Survival analysis based on score complete ===")

###Optimal cutoff grouping based on H-score##################
# --- 1. Load the required R packages ---
library(tidyverse)
library(survival)
library(survminer)
library(gridExtra)
library(maxstat)  # for the maximally selected statistic method

# --- 2. Data preparation ---
# Rename the columns and merge clinical data
analysis_data <- Result_IH %>%
  rename(ID = 1, SMAD9 = SMAD9_Score, HOXC10 = HOXC10_Score, 
         NeuroD1 = NeuroD1_Score, ASCL2 = ASCL2_Score) %>%
  left_join(Clinical, by = "ID") %>%
  filter(!is.na(os_months) & !is.na(OS_event))  # drop samples with missing OS data

# Check data
print(paste("Number of samples used in OS analysis:", nrow(analysis_data)))

# If DFS data are available, prepare the DFS analysis data too
dfs_analysis_data <- Result_IH %>%
  rename(ID = 1, SMAD9 = SMAD9_Score, HOXC10 = HOXC10_Score, 
         NeuroD1 = NeuroD1_Score, ASCL2 = ASCL2_Score) %>%
  left_join(Clinical, by = "ID") %>%
  filter(!is.na(dfs_months) & !is.na(dfs_state))  # drop samples with missing DFS data

print(paste("Number of samples used in DFS analysis:", nrow(dfs_analysis_data)))

# --- 3. Define the marker list ---
markers <- c("NeuroD1", "ASCL2", "SMAD9", "HOXC10")

# --- 4. Group by optimal cutoff ---
# 4.1 Optimal cutoff for OS data
print("=== Computing the optimal cutoff for OS data ===")
os_cutpoints <- list()
os_marker_groups <- analysis_data

for(i in 1:length(markers)) {
  marker <- markers[i]
  
  tryCatch({
    # use surv_cutpoint to determine the optimal cutoff
    res.cut <- surv_cutpoint(
      data = analysis_data,
      time = "os_months",
      event = "OS_event",
      variables = marker,
      minprop = 0.1,  # at least 10% of the samples per group
      progressbar = FALSE
    )
    
    # extract the cutoff
    cutpoint <- res.cut$cutpoint[1, "cutpoint"]
    os_cutpoints[[marker]] <- cutpoint
    
    # group by the cutoff
    group_var <- paste0(marker, "_group")
    os_marker_groups[[group_var]] <- ifelse(
      os_marker_groups[[marker]] >= cutpoint, 
      "High", "Low"
    )
    os_marker_groups[[group_var]] <- factor(
      os_marker_groups[[group_var]], 
      levels = c("Low", "High")
    )
    
    print(paste(marker, "optimal OS cutpoint:", round(cutpoint, 2)))
    
  }, error = function(e) {
    print(paste("Error computing OS optimal cutpoint for", marker, ":", e$message))
    
    # fall back to the median on error
    cutpoint <- median(analysis_data[[marker]], na.rm = TRUE)
    os_cutpoints[[marker]] <- cutpoint
    
    # split at the median
    group_var <- paste0(marker, "_group")
    os_marker_groups[[group_var]] <- ifelse(
      os_marker_groups[[marker]] >= cutpoint, 
      "High", "Low"
    )
    os_marker_groups[[group_var]] <- factor(
      os_marker_groups[[group_var]], 
      levels = c("Low", "High")
    )
    
    print(paste(marker, "using median as cutpoint:", round(cutpoint, 2), "(due to error)"))
  })
}

# 4.2 Optimal cutoff for DFS data
print("=== Computing the optimal cutoff for DFS data ===")
dfs_cutpoints <- list()
dfs_marker_groups <- dfs_analysis_data

for(i in 1:length(markers)) {
  marker <- markers[i]
  
  tryCatch({
    # use surv_cutpoint to determine the optimal cutoff
    res.cut <- surv_cutpoint(
      data = dfs_analysis_data,
      time = "dfs_months",
      event = "dfs_state",
      variables = marker,
      minprop = 0.1,  # at least 10% of the samples per group
      progressbar = FALSE
    )
    
    # extract the cutoff
    cutpoint <- res.cut$cutpoint[1, "cutpoint"]
    dfs_cutpoints[[marker]] <- cutpoint
    
    # group by the cutoff
    group_var <- paste0(marker, "_group")
    dfs_marker_groups[[group_var]] <- ifelse(
      dfs_marker_groups[[marker]] >= cutpoint, 
      "High", "Low"
    )
    dfs_marker_groups[[group_var]] <- factor(
      dfs_marker_groups[[group_var]], 
      levels = c("Low", "High")
    )
    
    print(paste(marker, "optimal DFS cutpoint:", round(cutpoint, 2)))
    
  }, error = function(e) {
    print(paste("Error computing DFS optimal cutpoint for", marker, ":", e$message))
    
    # fall back to the median on error
    cutpoint <- median(dfs_analysis_data[[marker]], na.rm = TRUE)
    dfs_cutpoints[[marker]] <- cutpoint
    
    # split at the median
    group_var <- paste0(marker, "_group")
    dfs_marker_groups[[group_var]] <- ifelse(
      dfs_marker_groups[[marker]] >= cutpoint, 
      "High", "Low"
    )
    dfs_marker_groups[[group_var]] <- factor(
      dfs_marker_groups[[group_var]], 
      levels = c("Low", "High")
    )
    
    print(paste(marker, "using median as cutpoint:", round(cutpoint, 2), "(due to error)"))
  })
}

# --- 5. Create the survival analysis function ---
# DFS survival analysis function
create_dfs_survival_plot <- function(marker) {
  # get data
  data <- dfs_marker_groups
  group_var <- paste0(marker, "_group")
  cutpoint <- dfs_cutpoints[[marker]]
  
  # check whether the grouping variable exists
  if(!group_var %in% colnames(data)) {
    stop(paste("Grouping variable", group_var, "not found in the data"))
  }
  
  # Remove missing values
  complete_data <- data[!is.na(data$dfs_months) & !is.na(data$dfs_state) & !is.na(data[[group_var]]), ]
  
  # Create the survival object and grouping vector directly
  surv_obj <- Surv(complete_data$dfs_months, complete_data$dfs_state)
  group_vec <- complete_data[[group_var]]
  
  # create survfit object
  fit <- survfit(surv_obj ~ group_vec)
  
  # compute p value
  log_rank <- survdiff(surv_obj ~ group_vec)
  p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
  
  # compute hazard ratio
  cox_model <- coxph(surv_obj ~ group_vec)
  
  # Safely extract HR and CI
  if(length(coef(cox_model)) > 0 && !is.na(coef(cox_model)[1])) {
    hr <- round(exp(coef(cox_model)), 2)
    ci <- round(exp(confint(cox_model)), 2)
    hr_text <- paste0("HR = ", hr, " (95% CI: ", ci[1], "-", ci[2], ")")
  } else {
    hr_text <- "HR not available"
  }
  
  # Prepare data for ggsurvplot - rename grouping column to standard name
  plot_data <- complete_data
  plot_data$group <- plot_data[[group_var]]
  
  # Recreate the survfit object for plotting
  fit_plot <- survfit(Surv(dfs_months, dfs_state) ~ group, data = plot_data)
  
  # create survival curve
  p <- ggsurvplot(
    fit_plot,
    data = plot_data,
    palette = c("#00AFBB", "#FC4E07"),
    pval = TRUE,
    conf.int = TRUE,
    xlab = "Time (months)",
    ylab = "Disease-Free Survival Probability",
    legend.title = paste0(marker, " Score"),
    legend.labs = c("Low", "High"),
    risk.table = TRUE,
    risk.table.height = 0.25,
    ggtheme = theme_bw(),
    title = paste0("DFS: ", marker, " Score (cutpoint = ", round(cutpoint, 2), ")")
  )
  
  # Add hazard ratio annotation
  if(!is.na(max(plot_data$dfs_months, na.rm = TRUE))) {
    max_time <- max(plot_data$dfs_months, na.rm = TRUE)
    p$plot <- p$plot + 
      annotate("text", x = max_time * 0.7, 
               y = 0.2, label = hr_text, size = 3.5)
  }
  
  return(p)
}

# OS survival analysis function
create_os_survival_plot <- function(marker) {
  # get data
  data <- os_marker_groups
  group_var <- paste0(marker, "_group")
  cutpoint <- os_cutpoints[[marker]]
  
  # check whether the grouping variable exists
  if(!group_var %in% colnames(data)) {
    stop(paste("Grouping variable", group_var, "not found in the data"))
  }
  
  # Remove missing values
  complete_data <- data[!is.na(data$os_months) & !is.na(data$OS_event) & !is.na(data[[group_var]]), ]
  
  # Create the survival object and grouping vector directly
  surv_obj <- Surv(complete_data$os_months, complete_data$OS_event)
  group_vec <- complete_data[[group_var]]
  
  # create survfit object
  fit <- survfit(surv_obj ~ group_vec)
  
  # compute p value
  log_rank <- survdiff(surv_obj ~ group_vec)
  p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
  
  # compute hazard ratio
  cox_model <- coxph(surv_obj ~ group_vec)
  
  # Safely extract HR and CI
  if(length(coef(cox_model)) > 0 && !is.na(coef(cox_model)[1])) {
    hr <- round(exp(coef(cox_model)), 2)
    ci <- round(exp(confint(cox_model)), 2)
    hr_text <- paste0("HR = ", hr, " (95% CI: ", ci[1], "-", ci[2], ")")
  } else {
    hr_text <- "HR not available"
  }
  
  # Prepare data for ggsurvplot - rename grouping column to standard name
  plot_data <- complete_data
  plot_data$group <- plot_data[[group_var]]
  
  # Recreate the survfit object for plotting
  fit_plot <- survfit(Surv(os_months, OS_event) ~ group, data = plot_data)
  
  # create survival curve
  p <- ggsurvplot(
    fit_plot,
    data = plot_data,
    palette = c("#2E9FDF", "#E7B800"),
    pval = TRUE,
    conf.int = TRUE,
    xlab = "Time (months)",
    ylab = "Overall Survival Probability",
    legend.title = paste0(marker, " Score"),
    legend.labs = c("Low", "High"),
    risk.table = TRUE,
    risk.table.height = 0.25,
    ggtheme = theme_bw(),
    title = paste0("OS: ", marker, " Score (cutpoint = ", round(cutpoint, 2), ")")
  )
  
  # Add hazard ratio annotation
  if(!is.na(max(plot_data$os_months, na.rm = TRUE))) {
    max_time <- max(plot_data$os_months, na.rm = TRUE)
    p$plot <- p$plot + 
      annotate("text", x = max_time * 0.7, 
               y = 0.2, label = hr_text, size = 3.5)
  }
  
  return(p)
}

# --- 6. Test individual markers ---
print("=== Test a single marker ===")
test_marker <- "NeuroD1"
print(paste("Testing", test_marker))

# Check data
print("Check the first rows of the DFS data:")
print(head(dfs_marker_groups[, c("dfs_months", "dfs_state", paste0(test_marker, "_group"))]))

print("Check the first rows of the OS data:")
print(head(os_marker_groups[, c("os_months", "OS_event", paste0(test_marker, "_group"))]))

# Test DFS
tryCatch({
  test_dfs_plot <- create_dfs_survival_plot(test_marker)
  print("DFS test passed!")
  print(test_dfs_plot)
}, error = function(e) {
  print(paste("DFS test failed:", e$message))
  print("Detailed error:")
  print(e)
})

# Test OS
tryCatch({
  test_os_plot <- create_os_survival_plot(test_marker)
  print("OS test passed!")
  print(test_os_plot)
}, error = function(e) {
  print(paste("OS test failed:", e$message))
  print("Detailed error:")
  print(e)
})

# --- 7. Create OS survival curves for each marker ---
print("=== Creating OS survival curves ===")
os_survival_plots <- list()

for(i in 1:length(markers)) {
  marker <- markers[i]
  print(paste("Processing", marker, "OS analysis..."))
  
  tryCatch({
    os_survival_plots[[marker]] <- create_os_survival_plot(marker)
    print(paste(marker, "OS analysis complete"))
  }, error = function(e) {
    print(paste("Error processing", marker, ":", e$message))
  })
}

# Show the OS survival curves
for(marker in names(os_survival_plots)) {
  print(os_survival_plots[[marker]])
}

# --- 8. Create DFS survival curves for each marker ---
print("=== Creating DFS survival curves ===")
dfs_survival_plots <- list()

for(i in 1:length(markers)) {
  marker <- markers[i]
  print(paste("Processing", marker, "DFS analysis..."))
  
  tryCatch({
    dfs_survival_plots[[marker]] <- create_dfs_survival_plot(marker)
    print(paste(marker, "DFS analysis complete"))
  }, error = function(e) {
    print(paste("Error processing", marker, ":", e$message))
  })
}

# Show the DFS survival curves
for(marker in names(dfs_survival_plots)) {
  print(dfs_survival_plots[[marker]])
}

# --- 9. Build the summary statistics table ---
print("=== Build summary statistics table ===")

# Summary of OS analysis results
os_results <- data.frame(
  Marker = character(),
  Cutpoint = numeric(),
  HR = numeric(),
  CI_lower = numeric(),
  CI_upper = numeric(),
  P_value = numeric(),
  stringsAsFactors = FALSE
)

for(marker in markers) {
  group_var <- paste0(marker, "_group")
  
  tryCatch({
    # use a direct vector approach instead of a formula
    complete_data <- os_marker_groups[!is.na(os_marker_groups$os_months) & 
                                        !is.na(os_marker_groups$OS_event) & 
                                        !is.na(os_marker_groups[[group_var]]), ]
    
    surv_obj <- Surv(complete_data$os_months, complete_data$OS_event)
    group_vec <- complete_data[[group_var]]
    
    cox <- coxph(surv_obj ~ group_vec)
    log_rank <- survdiff(surv_obj ~ group_vec)
    
    if(length(coef(cox)) > 0) {
      hr <- exp(coef(cox))
      ci <- exp(confint(cox))
      p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
      
      os_results <- rbind(os_results, data.frame(
        Marker = marker,
        Cutpoint = round(os_cutpoints[[marker]], 3),
        HR = round(hr, 3),
        CI_lower = round(ci[1], 3),
        CI_upper = round(ci[2], 3),
        P_value = round(p_value, 4)
      ))
    }
  }, error = function(e) {
    print(paste("Error computing OS statistics for", marker, ":", e$message))
  })
}

print("=== Summary of OS analysis results ===")
print(os_results)

# Summary of DFS analysis results
dfs_results <- data.frame(
  Marker = character(),
  Cutpoint = numeric(),
  HR = numeric(),
  CI_lower = numeric(),
  CI_upper = numeric(),
  P_value = numeric(),
  stringsAsFactors = FALSE
)

for(marker in markers) {
  group_var <- paste0(marker, "_group")
  
  tryCatch({
    # use a direct vector approach instead of a formula
    complete_data <- dfs_marker_groups[!is.na(dfs_marker_groups$dfs_months) & 
                                         !is.na(dfs_marker_groups$dfs_state) & 
                                         !is.na(dfs_marker_groups[[group_var]]), ]
    
    surv_obj <- Surv(complete_data$dfs_months, complete_data$dfs_state)
    group_vec <- complete_data[[group_var]]
    
    cox <- coxph(surv_obj ~ group_vec)
    log_rank <- survdiff(surv_obj ~ group_vec)
    
    if(length(coef(cox)) > 0) {
      hr <- exp(coef(cox))
      ci <- exp(confint(cox))
      p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
      
      dfs_results <- rbind(dfs_results, data.frame(
        Marker = marker,
        Cutpoint = round(dfs_cutpoints[[marker]], 3),
        HR = round(hr, 3),
        CI_lower = round(ci[1], 3),
        CI_upper = round(ci[2], 3),
        P_value = round(p_value, 4)
      ))
    }
  }, error = function(e) {
    print(paste("Error computing DFS statistics for", marker, ":", e$message))
  })
}

print("=== Summary of DFS analysis results ===")
print(dfs_results)

# --- 10. Inspect sample distribution per group ---
print("=== Sample distribution by high/low expression group for each marker in OS analysis ===")
for(marker in markers) {
  group_var <- paste0(marker, "_group")
  cat("\n", marker, ":\n")
  print(table(os_marker_groups[[group_var]]))
}

print("\n=== Sample distribution by high/low expression group for each marker in DFS analysis ===")
for(marker in markers) {
  group_var <- paste0(marker, "_group")
  cat("\n", marker, ":\n")
  print(table(dfs_marker_groups[[group_var]]))
}

# --- 11. Save results ---
# Save the OS and DFS result tables
write.csv(os_results, "OS_score_optimal_cutpoint_results.csv", row.names = FALSE)
write.csv(dfs_results, "DFS_score_optimal_cutpoint_results.csv", row.names = FALSE)

# Save all survival curves as PDF
pdf("OS_survival_curves_score_optimal_cutpoint.pdf", width = 10, height = 8)
for(marker in names(os_survival_plots)) {
  print(os_survival_plots[[marker]])
}
dev.off()

pdf("DFS_survival_curves_score_optimal_cutpoint.pdf", width = 10, height = 8)
for(marker in names(dfs_survival_plots)) {
  print(dfs_survival_plots[[marker]])
}
dev.off()

# Save cutoff values
cutpoints_df <- data.frame(
  Marker = markers,
  OS_cutpoint = sapply(markers, function(m) os_cutpoints[[m]]),
  DFS_cutpoint = sapply(markers, function(m) dfs_cutpoints[[m]])
)
write.csv(cutpoints_df, "score_optimal_cutpoints.csv", row.names = FALSE)

# Print an analysis-complete message
print("=== Survival analysis based on the optimal H-score cutoff complete ===")
###Compute from density#######################
# --- 1. Load the required R packages ---
library(tidyverse)
library(survival)
library(survminer)
library(gridExtra)
# Convert square micrometres to square millimetres (1 mm² = 1,000,000 μm²)
Result_processed <- Result_MJ %>%
  mutate(
    # convert area units: μm² → mm²
    Area_1_mm2 = Area_1 / 1000000,
    Area_2_mm2 = Area_2 / 1000000,
    
    # compute cell density (cells/mm²)
    NeuroD1_Density = NeuroD1_Cells / Area_1_mm2,
    ASCL2_Density = ASCL2_Cells / Area_1_mm2,
    SMAD9_Density = SMAD9_Cells / Area_2_mm2,
    HOXC10_Density = HOXC10_Cells / Area_2_mm2
  ) %>%
  # Select columns for analysis
  select(ID, NeuroD1_Density, ASCL2_Density, SMAD9_Density, HOXC10_Density)

# --- 2. Data preparation ---
# Use the density data computed earlier
density_data <- Result_processed  # previously computed density data

# Check density data
print("Structure of the density data:")
str(density_data)
print("First rows of the density data:")
head(density_data)

# Merge density data and clinical data
analysis_data <- density_data %>%
  left_join(Clinical, by = "ID") %>%
  filter(!is.na(os_months) & !is.na(OS_event))  # drop samples with missing OS data

# Check data
print(paste("Number of samples used in OS analysis:", nrow(analysis_data)))

# If DFS data are available, prepare the DFS analysis data too
dfs_analysis_data <- density_data %>%
  left_join(Clinical, by = "ID") %>%
  filter(!is.na(dfs_months) & !is.na(dfs_state))  # drop samples with missing DFS data

print(paste("Number of samples used in DFS analysis:", nrow(dfs_analysis_data)))

# --- 3. Split high/low density groups by median ---
markers <- c("NeuroD1", "ASCL2", "SMAD9", "HOXC10")

# Create high/low groups for the OS data
os_marker_groups <- analysis_data %>%
  mutate(
    NeuroD1_group = ifelse(NeuroD1_Density >= median(NeuroD1_Density, na.rm = TRUE), "High", "Low"),
    ASCL2_group = ifelse(ASCL2_Density >= median(ASCL2_Density, na.rm = TRUE), "High", "Low"),
    SMAD9_group = ifelse(SMAD9_Density >= median(SMAD9_Density, na.rm = TRUE), "High", "Low"),
    HOXC10_group = ifelse(HOXC10_Density >= median(HOXC10_Density, na.rm = TRUE), "High", "Low")
  ) %>%
  mutate(across(ends_with("_group"), ~factor(., levels = c("Low", "High"))))

# Create high/low groups for the DFS data
dfs_marker_groups <- dfs_analysis_data %>%
  mutate(
    NeuroD1_group = ifelse(NeuroD1_Density >= median(NeuroD1_Density, na.rm = TRUE), "High", "Low"),
    ASCL2_group = ifelse(ASCL2_Density >= median(ASCL2_Density, na.rm = TRUE), "High", "Low"),
    SMAD9_group = ifelse(SMAD9_Density >= median(SMAD9_Density, na.rm = TRUE), "High", "Low"),
    HOXC10_group = ifelse(HOXC10_Density >= median(HOXC10_Density, na.rm = TRUE), "High", "Low")
  ) %>%
  mutate(across(ends_with("_group"), ~factor(., levels = c("Low", "High"))))

# --- 4. Create the survival analysis function ---
# DFS survival analysis function
create_dfs_survival_plot <- function(marker) {
  # get data
  data <- dfs_marker_groups
  group_var <- paste0(marker, "_group")
  
  # check whether the grouping variable exists
  if(!group_var %in% colnames(data)) {
    stop(paste("Grouping variable", group_var, "not found in the data"))
  }
  
  # Remove missing values
  complete_data <- data[!is.na(data$dfs_months) & !is.na(data$dfs_state) & !is.na(data[[group_var]]), ]
  
  # Create the survival object and grouping vector directly
  surv_obj <- Surv(complete_data$dfs_months, complete_data$dfs_state)
  group_vec <- complete_data[[group_var]]
  
  # create survfit object
  fit <- survfit(surv_obj ~ group_vec)
  
  # compute p value
  log_rank <- survdiff(surv_obj ~ group_vec)
  p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
  
  # compute hazard ratio
  cox_model <- coxph(surv_obj ~ group_vec)
  
  # Safely extract HR and CI
  if(length(coef(cox_model)) > 0 && !is.na(coef(cox_model)[1])) {
    hr <- round(exp(coef(cox_model)), 2)
    ci <- round(exp(confint(cox_model)), 2)
    hr_text <- paste0("HR = ", hr, " (95% CI: ", ci[1], "-", ci[2], ")")
  } else {
    hr_text <- "HR not available"
  }
  
  # Prepare data for ggsurvplot - rename grouping column to standard name
  plot_data <- complete_data
  plot_data$group <- plot_data[[group_var]]
  
  # Recreate the survfit object for plotting
  fit_plot <- survfit(Surv(dfs_months, dfs_state) ~ group, data = plot_data)
  
  # create survival curve
  p <- ggsurvplot(
    fit_plot,
    data = plot_data,
    palette = c("#00AFBB", "#FC4E07"),
    pval = TRUE,
    conf.int = TRUE,
    xlab = "Time (months)",
    ylab = "Disease-Free Survival Probability",
    legend.title = paste0(marker, " Density"),  # changed to Density
    legend.labs = c("Low", "High"),
    risk.table = TRUE,
    risk.table.height = 0.25,
    ggtheme = theme_bw(),
    title = paste0("DFS: ", marker, " Density")  # changed to Density
  )
  
  # Add hazard ratio annotation
  if(!is.na(max(plot_data$dfs_months, na.rm = TRUE))) {
    max_time <- max(plot_data$dfs_months, na.rm = TRUE)
    p$plot <- p$plot + 
      annotate("text", x = max_time * 0.7, 
               y = 0.2, label = hr_text, size = 3.5)
  }
  
  return(p)
}

# OS survival analysis function
create_os_survival_plot <- function(marker) {
  # get data
  data <- os_marker_groups
  group_var <- paste0(marker, "_group")
  
  # check whether the grouping variable exists
  if(!group_var %in% colnames(data)) {
    stop(paste("Grouping variable", group_var, "not found in the data"))
  }
  
  # Remove missing values
  complete_data <- data[!is.na(data$os_months) & !is.na(data$OS_event) & !is.na(data[[group_var]]), ]
  
  # Create the survival object and grouping vector directly
  surv_obj <- Surv(complete_data$os_months, complete_data$OS_event)
  group_vec <- complete_data[[group_var]]
  
  # create survfit object
  fit <- survfit(surv_obj ~ group_vec)
  
  # compute p value
  log_rank <- survdiff(surv_obj ~ group_vec)
  p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
  
  # compute hazard ratio
  cox_model <- coxph(surv_obj ~ group_vec)
  
  # Safely extract HR and CI
  if(length(coef(cox_model)) > 0 && !is.na(coef(cox_model)[1])) {
    hr <- round(exp(coef(cox_model)), 2)
    ci <- round(exp(confint(cox_model)), 2)
    hr_text <- paste0("HR = ", hr, " (95% CI: ", ci[1], "-", ci[2], ")")
  } else {
    hr_text <- "HR not available"
  }
  
  # Prepare data for ggsurvplot - rename grouping column to standard name
  plot_data <- complete_data
  plot_data$group <- plot_data[[group_var]]
  
  # Recreate the survfit object for plotting
  fit_plot <- survfit(Surv(os_months, OS_event) ~ group, data = plot_data)
  
  # create survival curve
  p <- ggsurvplot(
    fit_plot,
    data = plot_data,
    palette = c("#2E9FDF", "#E7B800"),
    pval = TRUE,
    conf.int = TRUE,
    xlab = "Time (months)",
    ylab = "Overall Survival Probability",
    legend.title = paste0(marker, " Density"),  # changed to Density
    legend.labs = c("Low", "High"),
    risk.table = TRUE,
    risk.table.height = 0.25,
    ggtheme = theme_bw(),
    title = paste0("OS: ", marker, " Density")  # changed to Density
  )
  
  # Add hazard ratio annotation
  if(!is.na(max(plot_data$os_months, na.rm = TRUE))) {
    max_time <- max(plot_data$os_months, na.rm = TRUE)
    p$plot <- p$plot + 
      annotate("text", x = max_time * 0.7, 
               y = 0.2, label = hr_text, size = 3.5)
  }
  
  return(p)
}

# --- 5. Test individual markers ---
print("=== Test a single marker ===")
test_marker <- "NeuroD1"
print(paste("Testing", test_marker))

# Check data
print("Check the first rows of the DFS data:")
print(head(dfs_marker_groups[, c("dfs_months", "dfs_state", paste0(test_marker, "_group"))]))

print("Check the first rows of the OS data:")
print(head(os_marker_groups[, c("os_months", "OS_event", paste0(test_marker, "_group"))]))

# Test DFS
tryCatch({
  test_dfs_plot <- create_dfs_survival_plot(test_marker)
  print("DFS test passed!")
  print(test_dfs_plot)
}, error = function(e) {
  print(paste("DFS test failed:", e$message))
  print("Detailed error:")
  print(e)
})

# Test OS
tryCatch({
  test_os_plot <- create_os_survival_plot(test_marker)
  print("OS test passed!")
  print(test_os_plot)
}, error = function(e) {
  print(paste("OS test failed:", e$message))
  print("Detailed error:")
  print(e)
})

# --- 6. Create OS survival curves for each marker ---
print("=== Creating OS survival curves ===")
os_survival_plots <- list()

for(i in 1:length(markers)) {
  marker <- markers[i]
  print(paste("Processing", marker, "OS analysis..."))
  
  tryCatch({
    os_survival_plots[[marker]] <- create_os_survival_plot(marker)
    print(paste(marker, "OS analysis complete"))
  }, error = function(e) {
    print(paste("Error processing", marker, ":", e$message))
  })
}

# Show the OS survival curves
for(marker in names(os_survival_plots)) {
  print(os_survival_plots[[marker]])
}

# --- 7. Create DFS survival curves for each marker ---
print("=== Creating DFS survival curves ===")
dfs_survival_plots <- list()

for(i in 1:length(markers)) {
  marker <- markers[i]
  print(paste("Processing", marker, "DFS analysis..."))
  
  tryCatch({
    dfs_survival_plots[[marker]] <- create_dfs_survival_plot(marker)
    print(paste(marker, "DFS analysis complete"))
  }, error = function(e) {
    print(paste("Error processing", marker, ":", e$message))
  })
}

# Show the DFS survival curves
for(marker in names(dfs_survival_plots)) {
  print(dfs_survival_plots[[marker]])
}

# --- 8. Build the summary statistics table ---
print("=== Build summary statistics table ===")

# Summary of OS analysis results
os_results <- data.frame(
  Marker = character(),
  HR = numeric(),
  CI_lower = numeric(),
  CI_upper = numeric(),
  P_value = numeric(),
  stringsAsFactors = FALSE
)

for(marker in markers) {
  group_var <- paste0(marker, "_group")
  
  tryCatch({
    # use a direct vector approach instead of a formula
    complete_data <- os_marker_groups[!is.na(os_marker_groups$os_months) & 
                                        !is.na(os_marker_groups$OS_event) & 
                                        !is.na(os_marker_groups[[group_var]]), ]
    
    surv_obj <- Surv(complete_data$os_months, complete_data$OS_event)
    group_vec <- complete_data[[group_var]]
    
    cox <- coxph(surv_obj ~ group_vec)
    log_rank <- survdiff(surv_obj ~ group_vec)
    
    if(length(coef(cox)) > 0) {
      hr <- exp(coef(cox))
      ci <- exp(confint(cox))
      p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
      
      os_results <- rbind(os_results, data.frame(
        Marker = marker,
        HR = round(hr, 3),
        CI_lower = round(ci[1], 3),
        CI_upper = round(ci[2], 3),
        P_value = round(p_value, 3)
      ))
    }
  }, error = function(e) {
    print(paste("Error computing OS statistics for", marker, ":", e$message))
  })
}

print("=== Summary of OS analysis results ===")
print(os_results)

# Summary of DFS analysis results
dfs_results <- data.frame(
  Marker = character(),
  HR = numeric(),
  CI_lower = numeric(),
  CI_upper = numeric(),
  P_value = numeric(),
  stringsAsFactors = FALSE
)

for(marker in markers) {
  group_var <- paste0(marker, "_group")
  
  tryCatch({
    # use a direct vector approach instead of a formula
    complete_data <- dfs_marker_groups[!is.na(dfs_marker_groups$dfs_months) & 
                                         !is.na(dfs_marker_groups$dfs_state) & 
                                         !is.na(dfs_marker_groups[[group_var]]), ]
    
    surv_obj <- Surv(complete_data$dfs_months, complete_data$dfs_state)
    group_vec <- complete_data[[group_var]]
    
    cox <- coxph(surv_obj ~ group_vec)
    log_rank <- survdiff(surv_obj ~ group_vec)
    
    if(length(coef(cox)) > 0) {
      hr <- exp(coef(cox))
      ci <- exp(confint(cox))
      p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
      
      dfs_results <- rbind(dfs_results, data.frame(
        Marker = marker,
        HR = round(hr, 3),
        CI_lower = round(ci[1], 3),
        CI_upper = round(ci[2], 3),
        P_value = round(p_value, 3)
      ))
    }
  }, error = function(e) {
    print(paste("Error computing DFS statistics for", marker, ":", e$message))
  })
}

print("=== Summary of DFS analysis results ===")
print(dfs_results)

# --- 9. Inspect sample distribution per group ---
print("=== Sample distribution by high/low density group for each marker in OS analysis ===")
for(marker in markers) {
  group_var <- paste0(marker, "_group")
  cat("\n", marker, ":\n")
  print(table(os_marker_groups[[group_var]]))
}

print("\n=== Sample distribution by high/low density group for each marker in DFS analysis ===")
for(marker in markers) {
  group_var <- paste0(marker, "_group")
  cat("\n", marker, ":\n")
  print(table(dfs_marker_groups[[group_var]]))
}

# --- 10. Save results ---
# Save the OS and DFS result tables
write.csv(os_results, "OS_density_results_summary.csv", row.names = FALSE)
write.csv(dfs_results, "DFS_density_results_summary.csv", row.names = FALSE)

# Save all survival curves as PDF
pdf("OS_survival_curves_density.pdf", width = 10, height = 8)
for(marker in names(os_survival_plots)) {
  print(os_survival_plots[[marker]])
}
dev.off()

pdf("DFS_survival_curves_density.pdf", width = 10, height = 8)
for(marker in names(dfs_survival_plots)) {
  print(dfs_survival_plots[[marker]])
}
dev.off()

# Print an analysis-complete message
print("=== Survival analysis based on cell density complete ===")
###Cell density_optimal cutoff###############
# --- 1. Load the required R packages ---
library(tidyverse)
library(survival)
library(survminer)
library(gridExtra)
library(maxstat)  # for the maximally selected statistic method

# --- 2. Data preparation ---
# Use the density data computed earlier
density_data <- Result_processed  # previously computed density data

# Check density data
print("Structure of the density data:")
str(density_data)
print("First rows of the density data:")
head(density_data)

# Merge density data and clinical data
analysis_data <- density_data %>%
  left_join(Clinical, by = "ID") %>%
  filter(!is.na(os_months) & !is.na(OS_event))  # drop samples with missing OS data

# Check data
print(paste("Number of samples used in OS analysis:", nrow(analysis_data)))

# If DFS data are available, prepare the DFS analysis data too
dfs_analysis_data <- density_data %>%
  left_join(Clinical, by = "ID") %>%
  filter(!is.na(dfs_months) & !is.na(dfs_state))  # drop samples with missing DFS data

print(paste("Number of samples used in DFS analysis:", nrow(dfs_analysis_data)))

# --- 3. Define the marker list ---
markers <- c("NeuroD1", "ASCL2", "SMAD9", "HOXC10")
density_cols <- paste0(markers, "_Density")

# --- 4. Group by optimal cutoff ---
# 4.1 Optimal cutoff for OS data
print("=== Computing the optimal cutoff for OS data ===")
os_cutpoints <- list()
os_marker_groups <- analysis_data

for(i in 1:length(markers)) {
  marker <- markers[i]
  density_col <- paste0(marker, "_Density")
  
  tryCatch({
    # use surv_cutpoint to determine the optimal cutoff
    res.cut <- surv_cutpoint(
      data = analysis_data,
      time = "os_months",
      event = "OS_event",
      variables = density_col,
      minprop = 0.1,  # at least 10% of the samples per group
      progressbar = FALSE
    )
    
    # extract the cutoff
    cutpoint <- res.cut$cutpoint[1, "cutpoint"]
    os_cutpoints[[marker]] <- cutpoint
    
    # group by the cutoff
    group_var <- paste0(marker, "_group")
    os_marker_groups[[group_var]] <- ifelse(
      os_marker_groups[[density_col]] >= cutpoint, 
      "High", "Low"
    )
    os_marker_groups[[group_var]] <- factor(
      os_marker_groups[[group_var]], 
      levels = c("Low", "High")
    )
    
    print(paste(marker, "optimal OS cutpoint:", round(cutpoint, 2)))
    
  }, error = function(e) {
    print(paste("Error computing OS optimal cutpoint for", marker, ":", e$message))
    
    # fall back to the median on error
    cutpoint <- median(analysis_data[[density_col]], na.rm = TRUE)
    os_cutpoints[[marker]] <- cutpoint
    
    # split at the median
    group_var <- paste0(marker, "_group")
    os_marker_groups[[group_var]] <- ifelse(
      os_marker_groups[[density_col]] >= cutpoint, 
      "High", "Low"
    )
    os_marker_groups[[group_var]] <- factor(
      os_marker_groups[[group_var]], 
      levels = c("Low", "High")
    )
    
    print(paste(marker, "using median as cutpoint:", round(cutpoint, 2), "(due to error)"))
  })
}

# 4.2 Optimal cutoff for DFS data
print("=== Computing the optimal cutoff for DFS data ===")
dfs_cutpoints <- list()
dfs_marker_groups <- dfs_analysis_data

for(i in 1:length(markers)) {
  marker <- markers[i]
  density_col <- paste0(marker, "_Density")
  
  tryCatch({
    # use surv_cutpoint to determine the optimal cutoff
    res.cut <- surv_cutpoint(
      data = dfs_analysis_data,
      time = "dfs_months",
      event = "dfs_state",
      variables = density_col,
      minprop = 0.1,  # at least 10% of the samples per group
      progressbar = FALSE
    )
    
    # extract the cutoff
    cutpoint <- res.cut$cutpoint[1, "cutpoint"]
    dfs_cutpoints[[marker]] <- cutpoint
    
    # group by the cutoff
    group_var <- paste0(marker, "_group")
    dfs_marker_groups[[group_var]] <- ifelse(
      dfs_marker_groups[[density_col]] >= cutpoint, 
      "High", "Low"
    )
    dfs_marker_groups[[group_var]] <- factor(
      dfs_marker_groups[[group_var]], 
      levels = c("Low", "High")
    )
    
    print(paste(marker, "optimal DFS cutpoint:", round(cutpoint, 2)))
    
  }, error = function(e) {
    print(paste("Error computing DFS optimal cutpoint for", marker, ":", e$message))
    
    # fall back to the median on error
    cutpoint <- median(dfs_analysis_data[[density_col]], na.rm = TRUE)
    dfs_cutpoints[[marker]] <- cutpoint
    
    # split at the median
    group_var <- paste0(marker, "_group")
    dfs_marker_groups[[group_var]] <- ifelse(
      dfs_marker_groups[[density_col]] >= cutpoint, 
      "High", "Low"
    )
    dfs_marker_groups[[group_var]] <- factor(
      dfs_marker_groups[[group_var]], 
      levels = c("Low", "High")
    )
    
    print(paste(marker, "using median as cutpoint:", round(cutpoint, 2), "(due to error)"))
  })
}

# --- 5. Create the survival analysis function ---
# DFS survival analysis function
create_dfs_survival_plot <- function(marker) {
  # get data
  data <- dfs_marker_groups
  group_var <- paste0(marker, "_group")
  density_col <- paste0(marker, "_Density")
  cutpoint <- dfs_cutpoints[[marker]]
  
  # check whether the grouping variable exists
  if(!group_var %in% colnames(data)) {
    stop(paste("Grouping variable", group_var, "not found in the data"))
  }
  
  # Remove missing values
  complete_data <- data[!is.na(data$dfs_months) & !is.na(data$dfs_state) & !is.na(data[[group_var]]), ]
  
  # Create the survival object and grouping vector directly
  surv_obj <- Surv(complete_data$dfs_months, complete_data$dfs_state)
  group_vec <- complete_data[[group_var]]
  
  # create survfit object
  fit <- survfit(surv_obj ~ group_vec)
  
  # compute p value
  log_rank <- survdiff(surv_obj ~ group_vec)
  p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
  
  # compute hazard ratio
  cox_model <- coxph(surv_obj ~ group_vec)
  
  # Safely extract HR and CI
  if(length(coef(cox_model)) > 0 && !is.na(coef(cox_model)[1])) {
    hr <- round(exp(coef(cox_model)), 2)
    ci <- round(exp(confint(cox_model)), 2)
    hr_text <- paste0("HR = ", hr, " (95% CI: ", ci[1], "-", ci[2], ")")
  } else {
    hr_text <- "HR not available"
  }
  
  # Prepare data for ggsurvplot - rename grouping column to standard name
  plot_data <- complete_data
  plot_data$group <- plot_data[[group_var]]
  
  # Recreate the survfit object for plotting
  fit_plot <- survfit(Surv(dfs_months, dfs_state) ~ group, data = plot_data)
  
  # create survival curve
  p <- ggsurvplot(
    fit_plot,
    data = plot_data,
    palette = c("#00AFBB", "#FC4E07"),
    pval = TRUE,
    conf.int = TRUE,
    xlab = "Time (months)",
    ylab = "Disease-Free Survival Probability",
    legend.title = paste0(marker, " Density"),
    legend.labs = c("Low", "High"),
    risk.table = TRUE,
    risk.table.height = 0.25,
    ggtheme = theme_bw(),
    title = paste0("DFS: ", marker, " Density (cutpoint = ", round(cutpoint, 2), ")")
  )
  
  # Add hazard ratio annotation
  if(!is.na(max(plot_data$dfs_months, na.rm = TRUE))) {
    max_time <- max(plot_data$dfs_months, na.rm = TRUE)
    p$plot <- p$plot + 
      annotate("text", x = max_time * 0.7, 
               y = 0.2, label = hr_text, size = 3.5)
  }
  
  return(p)
}

# OS survival analysis function
create_os_survival_plot <- function(marker) {
  # get data
  data <- os_marker_groups
  group_var <- paste0(marker, "_group")
  density_col <- paste0(marker, "_Density")
  cutpoint <- os_cutpoints[[marker]]
  
  # check whether the grouping variable exists
  if(!group_var %in% colnames(data)) {
    stop(paste("Grouping variable", group_var, "not found in the data"))
  }
  
  # Remove missing values
  complete_data <- data[!is.na(data$os_months) & !is.na(data$OS_event) & !is.na(data[[group_var]]), ]
  
  # Create the survival object and grouping vector directly
  surv_obj <- Surv(complete_data$os_months, complete_data$OS_event)
  group_vec <- complete_data[[group_var]]
  
  # create survfit object
  fit <- survfit(surv_obj ~ group_vec)
  
  # compute p value
  log_rank <- survdiff(surv_obj ~ group_vec)
  p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
  
  # compute hazard ratio
  cox_model <- coxph(surv_obj ~ group_vec)
  
  # Safely extract HR and CI
  if(length(coef(cox_model)) > 0 && !is.na(coef(cox_model)[1])) {
    hr <- round(exp(coef(cox_model)), 2)
    ci <- round(exp(confint(cox_model)), 2)
    hr_text <- paste0("HR = ", hr, " (95% CI: ", ci[1], "-", ci[2], ")")
  } else {
    hr_text <- "HR not available"
  }
  
  # Prepare data for ggsurvplot - rename grouping column to standard name
  plot_data <- complete_data
  plot_data$group <- plot_data[[group_var]]
  
  # Recreate the survfit object for plotting
  fit_plot <- survfit(Surv(os_months, OS_event) ~ group, data = plot_data)
  
  # create survival curve
  p <- ggsurvplot(
    fit_plot,
    data = plot_data,
    palette = c("#2E9FDF", "#E7B800"),
    pval = TRUE,
    conf.int = TRUE,
    xlab = "Time (months)",
    ylab = "Overall Survival Probability",
    legend.title = paste0(marker, " Density"),
    legend.labs = c("Low", "High"),
    risk.table = TRUE,
    risk.table.height = 0.25,
    ggtheme = theme_bw(),
    title = paste0("OS: ", marker, " Density (cutpoint = ", round(cutpoint, 2), ")")
  )
  
  # Add hazard ratio annotation
  if(!is.na(max(plot_data$os_months, na.rm = TRUE))) {
    max_time <- max(plot_data$os_months, na.rm = TRUE)
    p$plot <- p$plot + 
      annotate("text", x = max_time * 0.7, 
               y = 0.2, label = hr_text, size = 3.5)
  }
  
  return(p)
}

# --- 6. Test individual markers ---
print("=== Test a single marker ===")
test_marker <- "NeuroD1"
print(paste("Testing", test_marker))

# Check data
print("Check the first rows of the DFS data:")
print(head(dfs_marker_groups[, c("dfs_months", "dfs_state", paste0(test_marker, "_group"))]))

print("Check the first rows of the OS data:")
print(head(os_marker_groups[, c("os_months", "OS_event", paste0(test_marker, "_group"))]))

# Test DFS
tryCatch({
  test_dfs_plot <- create_dfs_survival_plot(test_marker)
  print("DFS test passed!")
  print(test_dfs_plot)
}, error = function(e) {
  print(paste("DFS test failed:", e$message))
  print("Detailed error:")
  print(e)
})

# Test OS
tryCatch({
  test_os_plot <- create_os_survival_plot(test_marker)
  print("OS test passed!")
  print(test_os_plot)
}, error = function(e) {
  print(paste("OS test failed:", e$message))
  print("Detailed error:")
  print(e)
})

# --- 7. Create OS survival curves for each marker ---
print("=== Creating OS survival curves ===")
os_survival_plots <- list()

for(i in 1:length(markers)) {
  marker <- markers[i]
  print(paste("Processing", marker, "OS analysis..."))
  
  tryCatch({
    os_survival_plots[[marker]] <- create_os_survival_plot(marker)
    print(paste(marker, "OS analysis complete"))
  }, error = function(e) {
    print(paste("Error processing", marker, ":", e$message))
  })
}

# Show the OS survival curves
for(marker in names(os_survival_plots)) {
  print(os_survival_plots[[marker]])
}

# --- 8. Create DFS survival curves for each marker ---
print("=== Creating DFS survival curves ===")
dfs_survival_plots <- list()

for(i in 1:length(markers)) {
  marker <- markers[i]
  print(paste("Processing", marker, "DFS analysis..."))
  
  tryCatch({
    dfs_survival_plots[[marker]] <- create_dfs_survival_plot(marker)
    print(paste(marker, "DFS analysis complete"))
  }, error = function(e) {
    print(paste("Error processing", marker, ":", e$message))
  })
}

# Show the DFS survival curves
for(marker in names(dfs_survival_plots)) {
  print(dfs_survival_plots[[marker]])
}

# --- 9. Build the summary statistics table ---
print("=== Build summary statistics table ===")

# Summary of OS analysis results
os_results <- data.frame(
  Marker = character(),
  Cutpoint = numeric(),
  HR = numeric(),
  CI_lower = numeric(),
  CI_upper = numeric(),
  P_value = numeric(),
  stringsAsFactors = FALSE
)

for(marker in markers) {
  group_var <- paste0(marker, "_group")
  
  tryCatch({
    # use a direct vector approach instead of a formula
    complete_data <- os_marker_groups[!is.na(os_marker_groups$os_months) & 
                                        !is.na(os_marker_groups$OS_event) & 
                                        !is.na(os_marker_groups[[group_var]]), ]
    
    surv_obj <- Surv(complete_data$os_months, complete_data$OS_event)
    group_vec <- complete_data[[group_var]]
    
    cox <- coxph(surv_obj ~ group_vec)
    log_rank <- survdiff(surv_obj ~ group_vec)
    
    if(length(coef(cox)) > 0) {
      hr <- exp(coef(cox))
      ci <- exp(confint(cox))
      p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
      
      os_results <- rbind(os_results, data.frame(
        Marker = marker,
        Cutpoint = round(os_cutpoints[[marker]], 3),
        HR = round(hr, 3),
        CI_lower = round(ci[1], 3),
        CI_upper = round(ci[2], 3),
        P_value = round(p_value, 4)
      ))
    }
  }, error = function(e) {
    print(paste("Error computing OS statistics for", marker, ":", e$message))
  })
}

print("=== Summary of OS analysis results ===")
print(os_results)

# Summary of DFS analysis results
dfs_results <- data.frame(
  Marker = character(),
  Cutpoint = numeric(),
  HR = numeric(),
  CI_lower = numeric(),
  CI_upper = numeric(),
  P_value = numeric(),
  stringsAsFactors = FALSE
)

for(marker in markers) {
  group_var <- paste0(marker, "_group")
  
  tryCatch({
    # use a direct vector approach instead of a formula
    complete_data <- dfs_marker_groups[!is.na(dfs_marker_groups$dfs_months) & 
                                         !is.na(dfs_marker_groups$dfs_state) & 
                                         !is.na(dfs_marker_groups[[group_var]]), ]
    
    surv_obj <- Surv(complete_data$dfs_months, complete_data$dfs_state)
    group_vec <- complete_data[[group_var]]
    
    cox <- coxph(surv_obj ~ group_vec)
    log_rank <- survdiff(surv_obj ~ group_vec)
    
    if(length(coef(cox)) > 0) {
      hr <- exp(coef(cox))
      ci <- exp(confint(cox))
      p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
      
      dfs_results <- rbind(dfs_results, data.frame(
        Marker = marker,
        Cutpoint = round(dfs_cutpoints[[marker]], 3),
        HR = round(hr, 3),
        CI_lower = round(ci[1], 3),
        CI_upper = round(ci[2], 3),
        P_value = round(p_value, 4)
      ))
    }
  }, error = function(e) {
    print(paste("Error computing DFS statistics for", marker, ":", e$message))
  })
}

print("=== Summary of DFS analysis results ===")
print(dfs_results)

# --- 10. Inspect sample distribution per group ---
print("=== Sample distribution by high/low density group for each marker in OS analysis ===")
for(marker in markers) {
  group_var <- paste0(marker, "_group")
  cat("\n", marker, ":\n")
  print(table(os_marker_groups[[group_var]]))
}

print("\n=== Sample distribution by high/low density group for each marker in DFS analysis ===")
for(marker in markers) {
  group_var <- paste0(marker, "_group")
  cat("\n", marker, ":\n")
  print(table(dfs_marker_groups[[group_var]]))
}

# --- 11. Save results ---
# Save the OS and DFS result tables
write.csv(os_results, "OS_optimal_cutpoint_results.csv", row.names = FALSE)
write.csv(dfs_results, "DFS_optimal_cutpoint_results.csv", row.names = FALSE)

# Save all survival curves as PDF
pdf("OS_survival_curves_optimal_cutpoint.pdf", width = 10, height = 8)
for(marker in names(os_survival_plots)) {
  print(os_survival_plots[[marker]])
}
dev.off()

pdf("DFS_survival_curves_optimal_cutpoint.pdf", width = 10, height = 8)
for(marker in names(dfs_survival_plots)) {
  print(dfs_survival_plots[[marker]])
}
dev.off()

# Save cutoff values
cutpoints_df <- data.frame(
  Marker = markers,
  OS_cutpoint = sapply(markers, function(m) os_cutpoints[[m]]),
  DFS_cutpoint = sapply(markers, function(m) dfs_cutpoints[[m]])
)
write.csv(cutpoints_df, "optimal_cutpoints.csv", row.names = FALSE)

# Print an analysis-complete message
print("=== Survival analysis based on the optimal cutoff complete ===")

############Determine the dominant factor from the transcription factor distribution#########
library(tidyverse)
library(pheatmap)
library(ComplexHeatmap)
library(RColorBrewer)
library(survival)
library(survminer)
library(circlize)
# Recompute the dominant transcription factors and subtypes
tf_data <- Result_IH %>%
  mutate(
    # compute the sum of the four transcription factors
    Total_Score = SMAD9_Score + HOXC10_Score + NeuroD1_Score + ASCL2_Score,
    
    # compute the share of each transcription factor
    SMAD9_Ratio = SMAD9_Score / Total_Score,
    HOXC10_Ratio = HOXC10_Score / Total_Score,
    NeuroD1_Ratio = NeuroD1_Score / Total_Score,
    ASCL2_Ratio = ASCL2_Score / Total_Score
  )

# Compute proportions and Z-score them
tf_data <- tf_data %>%
  mutate(
    # compute the total score
    Total_Score = SMAD9_Score + HOXC10_Score + NeuroD1_Score + ASCL2_Score,
    
    # compute proportions
    SMAD9_Ratio = SMAD9_Score / Total_Score,
    HOXC10_Ratio = HOXC10_Score / Total_Score,
    NeuroD1_Ratio = NeuroD1_Score / Total_Score,
    ASCL2_Ratio = ASCL2_Score / Total_Score,
    
    # z-score the proportions
    SMAD9_Z = scale(SMAD9_Ratio)[,1],
    HOXC10_Z = scale(HOXC10_Ratio)[,1],
    NeuroD1_Z = scale(NeuroD1_Ratio)[,1],
    ASCL2_Z = scale(ASCL2_Ratio)[,1]
  )

# Identify the dominant transcription factor from Z-scores
dominant_tfs_z <- character(nrow(tf_data))
for (i in 1:nrow(tf_data)) {
  z_scores <- c(
    tf_data$SMAD9_Z[i],
    tf_data$HOXC10_Z[i],
    tf_data$NeuroD1_Z[i],
    tf_data$ASCL2_Z[i]
  )
  tf_names <- c("SMAD9", "HOXC10", "NeuroD1", "ASCL2")
  dominant_tfs_z[i] <- tf_names[which.max(z_scores)]
}

# Add subtype information
tf_data$Dominant_TF_Z <- dominant_tfs_z
tf_data$TF_Subtype_Z <- paste0(dominant_tfs_z, "-dominant")

# Inspect the subtype distribution
table(tf_data$TF_Subtype_Z)

# 1. Redefine subtypes, adding a mixed type
# Set the z-score difference threshold; when the gap between the highest and the second-highest z-score is below it, call the sample mixed type
z_threshold <- 0.1  # this threshold can be adjusted to the data distribution

# Redefine subtypes
tf_data <- tf_data %>%
  rowwise() %>%
  mutate(
    # find the transcription factor with the highest Z-score
    max_z = max(c(SMAD9_Z, HOXC10_Z, NeuroD1_Z, ASCL2_Z)),
    
    # find the transcription factor with the second-highest Z-score
    second_max_z = sort(c(SMAD9_Z, HOXC10_Z, NeuroD1_Z, ASCL2_Z), decreasing = TRUE)[2],
    
    # difference between the highest and second-highest Z-scores
    z_diff = max_z - second_max_z,
    
    # identify the dominant transcription factor
    Dominant_TF_Z = case_when(
      z_diff < z_threshold ~ "Mixed",
      SMAD9_Z == max_z ~ "SMAD9",
      HOXC10_Z == max_z ~ "HOXC10",
      NeuroD1_Z == max_z ~ "NeuroD1",
      ASCL2_Z == max_z ~ "ASCL2"
    ),
    
    # define the subtypes
    TF_Subtype_Z = ifelse(Dominant_TF_Z == "Mixed", 
                          "Mixed-type", 
                          paste0(Dominant_TF_Z, "-dominant"))
  ) %>%
  ungroup()

# Inspect the new subtype distribution
print(table(tf_data$TF_Subtype_Z))

# 2. Refine the heatmap - use Z-score normalized proportion data
# Prepare heatmap data
heatmap_data <- tf_data %>%
  select(ID, SMAD9_Z, HOXC10_Z, NeuroD1_Z, ASCL2_Z, TF_Subtype_Z) %>%
  arrange(TF_Subtype_Z)  # sort by subtype

# Extract the Z-score matrix
z_matrix <- as.matrix(heatmap_data %>% select(SMAD9_Z, HOXC10_Z, NeuroD1_Z, ASCL2_Z))
rownames(z_matrix) <- heatmap_data$ID
colnames(z_matrix) <- c("SMAD9", "HOXC10", "NeuroD1", "ASCL2")


Clinical <- Clinical %>%
  mutate(
    TNM_stage = case_when(
      grepl("^I[AB]", `TNM_stage`) ~ "Stage I",
      grepl("^II[AB]", `TNM_stage`) ~ "Stage II",
      grepl("^III", `TNM_stage`) ~ "Stage III",
      grepl("^IV", `TNM_stage`) ~ "Stage IV",
      TRUE ~ NA_character_
    )
  )


# 3. Add clinical information such as TNM stage
# Merge clinical information
heatmap_data_clinical <- tf_data %>%
  select(ID, SMAD9_Z, HOXC10_Z, NeuroD1_Z, ASCL2_Z, TF_Subtype_Z) %>%
  left_join(Clinical %>% select(ID, `TNM_stage`), by = "ID") %>%
  arrange(TF_Subtype_Z)

# Extract the Z-score matrix
z_matrix_clinical <- as.matrix(heatmap_data_clinical %>% 
                                 select(SMAD9_Z, HOXC10_Z, NeuroD1_Z, ASCL2_Z))
rownames(z_matrix_clinical) <- heatmap_data_clinical$ID
colnames(z_matrix_clinical) <- c("SMAD9", "HOXC10", "NeuroD1", "ASCL2")

# Prepare annotation info
annotation_row <- data.frame(
  TF_Subtype = heatmap_data_clinical$TF_Subtype_Z,
  TNM_Stage = heatmap_data_clinical$`TNM_stage`
)
rownames(annotation_row) <- heatmap_data_clinical$ID

# Set colours and add one for the mixed type
subtype_colors <- c(
  "SMAD9-dominant" = "#E41A1C",    # red
  "HOXC10-dominant" = "#377EB8",   # blue
  "NeuroD1-dominant" = "#4DAF4A",  # green
  "ASCL2-dominant" = "#984EA3"    # purple

)
,    # purple
# "Mixed-type" = "#FF7F00"         # orange, for the mixed type
# Set the colours for TNM stage
tnm_stages <- unique(heatmap_data_clinical$`TNM_stage`[!is.na(heatmap_data_clinical$`TNM_stage`)])
tnm_colors <- setNames(
  colorRampPalette(brewer.pal(8, "YlOrRd"))(length(tnm_stages)),
  tnm_stages
)

ann_colors <- list(
  TF_Subtype = subtype_colors,
  TNM_Stage = tnm_colors
)

# 4. Draw a nicer heatmap with ComplexHeatmap
# Set the heatmap colours
col_fun = colorRamp2(
  c(min(z_matrix_clinical, na.rm = TRUE), 
    0, 
    max(z_matrix_clinical, na.rm = TRUE)), 
  c("navy", "white", "firebrick3")
)

# Create the annotation object
ha = rowAnnotation(
  TF_Subtype = annotation_row$TF_Subtype,
  TNM_Stage = annotation_row$TNM_Stage,
  col = list(
    TF_Subtype = subtype_colors,
    TNM_Stage = tnm_colors
  ),
  na_col = "grey",  # handle NA values
  annotation_legend_param = list(
    TF_Subtype = list(title = "Molecular subtype"),
    TNM_Stage = list(title = "TNM stage")
  )
)

# Plot the heatmap

Heatmap(
  z_matrix_clinical,
  name = "Z-score",
  col = col_fun,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = FALSE,
  column_names_rot = 45,
  right_annotation = ha,
  column_title = "Transcription factor expression proportion Z-score with molecular subtype and TNM stage",
  column_title_gp = gpar(fontsize = 14, fontface = "bold"),
  heatmap_legend_param = list(title = "Z-score"),
  use_raster = TRUE,  # use raster graphics for performance
  raster_quality = 2  # improve raster quality
)

# 5. Prognostic differences between subtypes
# Merge survival data (adjust to the column names you provided)
survival_data <- tf_data %>%
  select(ID, TF_Subtype_Z) %>%
  left_join(Clinical %>% select(ID, OS_event, os_months), by = "ID") %>%
  filter(!is.na(os_months) & !is.na(OS_event))  # remove missing values

# Kaplan-Meier survival analysis
fit <- survfit(Surv(os_months, OS_event) ~ TF_Subtype_Z, data = survival_data)

# Plot survival curves
ggsurvplot(
  fit,
  data = survival_data,
  pval = TRUE,           # show p-value
  pval.method = TRUE,    # show how the p-value was computed
  conf.int = TRUE,       # show confidence intervals
  risk.table = TRUE,     # show risk table
  risk.table.height = 0.25,  # risk table height
  palette = subtype_colors,  # use the same color scheme
  ggtheme = theme_bw(),
  title = "Overall survival analysis by molecular subtype",
  xlab = "Time (months)",
  ylab = "Survival probability",
  legend.title = "Molecular subtype",
  legend.labs = names(subtype_colors),
  surv.median.line = "hv",  # add median survival line
  tables.theme = theme_cleantable(),
  risk.table.y.text = FALSE  # hide the risk table y-axis text
)

# 6. Disease-free survival analysis
# Merge disease-free survival data
dfs_data <- tf_data %>%
  select(ID, TF_Subtype_Z) %>%
  left_join(Clinical %>% select(ID, dfs_state, dfs_months), by = "ID") %>%
  filter(!is.na(dfs_months) & !is.na(dfs_state))  # remove missing values

# Kaplan-Meier disease-free survival analysis
fit_dfs <- survfit(Surv(dfs_months, dfs_state) ~ TF_Subtype_Z, data = dfs_data)

# Plot disease-free survival curves
ggsurvplot(
  fit_dfs,
  data = dfs_data,
  pval = TRUE,
  pval.method = TRUE,
  conf.int = TRUE,
  risk.table = TRUE,
  risk.table.height = 0.25,
  palette = subtype_colors,
  ggtheme = theme_bw(),
  title = "Disease-free survival analysis by molecular subtype",
  xlab = "Time (months)",
  ylab = "Disease-free survival probability",
  legend.title = "Molecular subtype",
  legend.labs = names(subtype_colors),
  surv.median.line = "hv",
  tables.theme = theme_cleantable(),
  risk.table.y.text = FALSE
)


# 7. Cox regression analysis
cox_model <- coxph(Surv(os_months, OS_event) ~ TF_Subtype_Z, data = survival_data)
cox_summary <- summary(cox_model)
print(cox_summary)

# 8. Multivariate Cox regression including TNM stage
survival_data_with_tnm <- survival_data %>%
  left_join(Clinical %>% select(ID, `TNM_stage`), by = "ID") %>%
  filter(!is.na(`TNM_stage`))  # remove missing TNM stage values

cox_multi <- coxph(Surv(os_months, OS_event) ~ TF_Subtype_Z + `TNM_stage`, 
                   data = survival_data_with_tnm)
cox_multi_summary <- summary(cox_multi)
print(cox_multi_summary)

# 9. Forest plot of the Cox regression results
# Extract Cox regression results
cox_results <- as.data.frame(cox_summary$conf.int)
cox_results$variable <- rownames(cox_results)
cox_results$p.value <- cox_summary$coefficients[, "Pr(>|z|)"]
cox_results <- cox_results %>%
  select(variable, `exp(coef)`, `lower .95`, `upper .95`, p.value) %>%
  rename(
    Variable = variable,
    HR = `exp(coef)`,
    Lower_CI = `lower .95`,
    Upper_CI = `upper .95`,
    P_value = p.value
  )

# Plot the forest plot
ggplot(cox_results, aes(x = HR, y = Variable)) +
  geom_point(size = 3, color = "darkblue") +
  geom_errorbarh(aes(xmin = Lower_CI, xmax = Upper_CI), height = 0.2, color = "darkblue") +
  geom_vline(xintercept = 1, linetype = "dashed", color = "red") +
  scale_x_log10() +
  labs(
    title = "Cox regression analysis of molecular subtypes",
    x = "Hazard ratio (HR)",
    y = ""
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 14)
  ) +
  annotate(
    "text", 
    x = max(cox_results$Upper_CI) * 1.2, 
    y = 1:nrow(cox_results), 
    label = sprintf("p = %.3f", cox_results$P_value),
    hjust = 0
  )
dev.off()

# 10. Association between subtypes and TNM stage


# First merge TNM stage into tf_data
tf_data <- tf_data %>%
  left_join(Clinical %>% select(ID, `TNM_stage`), by = "ID")

# Then create a contingency table
tnm_table <- table(tf_data$TF_Subtype_Z, tf_data$`TNM_stage`, useNA = "ifany")
print(tnm_table)

# Chi-square test
chisq_result <- chisq.test(tnm_table, simulate.p.value = TRUE)
print(chisq_result)

# Visualize the association between subtype and TNM stage
tnm_data <- as.data.frame(table(tf_data$TF_Subtype_Z, tf_data$`TNM_stage`))
colnames(tnm_data) <- c("Subtype", "TNM_Stage", "Frequency")


ggplot(tnm_data, aes(x = TNM_Stage, y = Frequency, fill = Subtype)) +
  geom_bar(stat = "identity", position = "dodge") +
  scale_fill_manual(values = subtype_colors) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.title = element_text(face = "bold"),
    plot.title = element_text(hjust = 0.5, face = "bold")
  ) +
  labs(
    x = "TNM stage",
    y = "Number of samples",
    fill = "Molecular subtype",
    title = "Association between molecular subtype and TNM stage"
  )

# 11. Boxplot of subtype features
# Prepare boxplot data
boxplot_data <- tf_data %>%
  select(ID, SMAD9_Score, HOXC10_Score, NeuroD1_Score, ASCL2_Score, TF_Subtype_Z)

# Convert to long format
boxplot_data_long <- boxplot_data %>%
  pivot_longer(
    cols = c(SMAD9_Score, HOXC10_Score, NeuroD1_Score, ASCL2_Score),
    names_to = "TF",
    values_to = "Expression"
  ) %>%
  mutate(TF = gsub("_Score", "", TF))  # clean up transcription factor names

# Plot a boxplot
pdf("TF_subtype_expression_boxplot.pdf", width = 10, height = 8)
ggplot(boxplot_data_long, aes(x = TF_Subtype_Z, y = Expression, fill = TF_Subtype_Z)) +
  geom_boxplot(alpha = 0.7) +
  scale_fill_manual(values = subtype_colors) +
  facet_wrap(~ TF, scales = "free_y") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "right",
    strip.background = element_rect(fill = "lightgray"),
    strip.text = element_text(face = "bold")
  ) +
  labs(
    x = "Molecular subtype",
    y = "Expression level (H-score)",
    fill = "Molecular subtype",
    title = "Transcription factor expression across subtypes"
  )
dev.off()

# 12. Visualize the Z-score distribution to help pick a suitable threshold
pdf("Z_score_difference_distribution.pdf", width = 8, height = 6)
ggplot(tf_data, aes(x = z_diff)) +
  geom_histogram(bins = 30, fill = "steelblue", color = "black") +
  geom_vline(xintercept = z_threshold, color = "red", linetype = "dashed", size = 1) +
  annotate("text", x = z_threshold + 0.1, y = max(hist(tf_data$z_diff, plot = FALSE)$counts) * 0.9, 
           label = paste("Threshold =", z_threshold), color = "red", hjust = 0) +
  theme_bw() +
  labs(
    title = "Z-score difference distribution and mixed-type threshold",
    x = "Difference between highest and second-highest Z-score",
    y = "Number of samples"
  )
dev.off()

############Prognostic high/low expression - optimal cutoff###############
# ====== Prognostic analysis based on high/low marker expression ======

# --- 1. Load the required R packages ---
library(tidyverse)
library(survival)
library(survminer)
library(gridExtra)

# --- 2. Data preparation ---
# Rename the columns and merge clinical data
analysis_data <- Result_Percent %>%
  select(ID = 1, NeuroD1 = 2, ASCL2 = 3, SMAD9 = 4, HOXC10 = 5) %>%
  left_join(Clinical, by = "ID") %>%
  filter(!is.na(os_months) & !is.na(OS_event))


# Check data
print(paste("Number of samples used in OS analysis:", nrow(analysis_data)))

# If DFS data are available, prepare the DFS analysis data too
dfs_analysis_data <- Result_Percent %>%
  select(ID = 1, NeuroD1 = 2, ASCL2 = 3, SMAD9 = 4, HOXC10 = 5) %>%
  left_join(Clinical, by = "ID") %>%
  filter(!is.na(dfs_months) & !is.na(dfs_state))  # drop samples with missing DFS data

print(paste("Number of samples used in DFS analysis:", nrow(dfs_analysis_data)))

# --- 3. Split high/low expression groups by median ---
markers <- c("NeuroD1", "ASCL2", "SMAD9", "HOXC10")

# Create high/low groups for the OS data
os_marker_groups <- analysis_data %>%
  mutate(
    NeuroD1_group = ifelse(NeuroD1 >= median(NeuroD1, na.rm = TRUE), "High", "Low"),
    ASCL2_group = ifelse(ASCL2 >= median(ASCL2, na.rm = TRUE), "High", "Low"),
    SMAD9_group = ifelse(SMAD9 >= median(SMAD9, na.rm = TRUE), "High", "Low"),
    HOXC10_group = ifelse(HOXC10 >= median(HOXC10, na.rm = TRUE), "High", "Low")
  ) %>%
  mutate(across(ends_with("_group"), ~factor(., levels = c("Low", "High"))))

# Create high/low groups for the DFS data
dfs_marker_groups <- dfs_analysis_data %>%
  mutate(
    NeuroD1_group = ifelse(NeuroD1 >= median(NeuroD1, na.rm = TRUE), "High", "Low"),
    ASCL2_group = ifelse(ASCL2 >= median(ASCL2, na.rm = TRUE), "High", "Low"),
    SMAD9_group = ifelse(SMAD9 >= median(SMAD9, na.rm = TRUE), "High", "Low"),
    HOXC10_group = ifelse(HOXC10 >= median(HOXC10, na.rm = TRUE), "High", "Low")
  ) %>%
  mutate(across(ends_with("_group"), ~factor(., levels = c("Low", "High"))))

# Fully rewritten survival analysis function - avoids building the formula dynamically

# Rewrite the OS survival analysis function the same way

# Test one marker first to see whether it works
print("=== Test a single marker ===")
test_marker <- "NeuroD1"
print(paste("Testing", test_marker))

# Check data
print("Check the first rows of the DFS data:")
print(head(dfs_marker_groups[, c("dfs_months", "dfs_state", paste0(test_marker, "_group"))]))

print("Check the first rows of the OS data:")
print(head(os_marker_groups[, c("os_months", "OS_event", paste0(test_marker, "_group"))]))

# Test DFS
tryCatch({
  test_dfs_plot <- create_dfs_survival_plot(test_marker)
  print("DFS test passed!")
  print(test_dfs_plot)
}, error = function(e) {
  print(paste("DFS test failed:", e$message))
  print("Detailed error:")
  print(e)
})

# Test OS
tryCatch({
  test_os_plot <- create_os_survival_plot(test_marker)
  print("OS test passed!")
  print(test_os_plot)
}, error = function(e) {
  print(paste("OS test failed:", e$message))
  print("Detailed error:")
  print(e)
})

# --- 5. Create OS survival curves for each marker ---
print("=== Creating OS survival curves ===")
os_survival_plots <- list()

for(i in 1:length(markers)) {
  marker <- markers[i]
  print(paste("Processing", marker, "OS analysis..."))
  
  tryCatch({
    os_survival_plots[[marker]] <- create_os_survival_plot(marker)
    print(paste(marker, "OS analysis complete"))
  }, error = function(e) {
    print(paste("Error processing", marker, ":", e$message))
  })
}

# Show the OS survival curves
for(marker in names(os_survival_plots)) {
  print(os_survival_plots[[marker]])
}

# --- 6. Create DFS survival curves for each marker ---
print("=== Creating DFS survival curves ===")
dfs_survival_plots <- list()

for(i in 1:length(markers)) {
  marker <- markers[i]
  print(paste("Processing", marker, "DFS analysis..."))
  
  tryCatch({
    dfs_survival_plots[[marker]] <- create_dfs_survival_plot(marker)
    print(paste(marker, "DFS analysis complete"))
  }, error = function(e) {
    print(paste("Error processing", marker, ":", e$message))
  })
}

# Show the DFS survival curves
for(marker in names(dfs_survival_plots)) {
  print(dfs_survival_plots[[marker]])
}

# --- 7. Build the summary statistics table ---
print("=== Build summary statistics table ===")

# Summary of OS analysis results
os_results <- data.frame(
  Marker = character(),
  HR = numeric(),
  CI_lower = numeric(),
  CI_upper = numeric(),
  P_value = numeric(),
  stringsAsFactors = FALSE
)

for(marker in markers) {
  group_var <- paste0(marker, "_group")
  
  tryCatch({
    surv_formula <- as.formula(paste("Surv(os_months, OS_event) ~", group_var))
    cox <- coxph(surv_formula, data = os_marker_groups)
    log_rank <- survdiff(surv_formula, data = os_marker_groups)
    
    if(length(coef(cox)) > 0) {
      hr <- exp(coef(cox))
      ci <- exp(confint(cox))
      p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
      
      os_results <- rbind(os_results, data.frame(
        Marker = marker,
        HR = round(hr, 3),
        CI_lower = round(ci[1], 3),
        CI_upper = round(ci[2], 3),
        P_value = round(p_value, 3)
      ))
    }
  }, error = function(e) {
    print(paste("Error computing OS statistics for", marker, ":", e$message))
  })
}

print("=== Summary of OS analysis results ===")
print(os_results)

# Summary of DFS analysis results
dfs_results <- data.frame(
  Marker = character(),
  HR = numeric(),
  CI_lower = numeric(),
  CI_upper = numeric(),
  P_value = numeric(),
  stringsAsFactors = FALSE
)

for(marker in markers) {
  group_var <- paste0(marker, "_group")
  
  tryCatch({
    surv_formula <- as.formula(paste("Surv(dfs_months, dfs_state) ~", group_var))
    cox <- coxph(surv_formula, data = dfs_marker_groups)
    log_rank <- survdiff(surv_formula, data = dfs_marker_groups)
    
    if(length(coef(cox)) > 0) {
      hr <- exp(coef(cox))
      ci <- exp(confint(cox))
      p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
      
      dfs_results <- rbind(dfs_results, data.frame(
        Marker = marker,
        HR = round(hr, 3),
        CI_lower = round(ci[1], 3),
        CI_upper = round(ci[2], 3),
        P_value = round(p_value, 3)
      ))
    }
  }, error = function(e) {
    print(paste("Error computing DFS statistics for", marker, ":", e$message))
  })
}

print("=== Summary of DFS analysis results ===")
print(dfs_results)

# --- 8. Inspect sample distribution per group ---
print("=== Sample distribution by high/low expression group for each marker in OS analysis ===")
for(marker in markers) {
  group_var <- paste0(marker, "_group")
  cat("\n", marker, ":\n")
  print(table(os_marker_groups[[group_var]]))
}

print("\n=== Sample distribution by high/low expression group for each marker in DFS analysis ===")
for(marker in markers) {
  group_var <- paste0(marker, "_group")
  cat("\n", marker, ":\n")
  print(table(dfs_marker_groups[[group_var]]))
}

# ====== Prognostic analysis based on optimal marker cutoff ======

# --- 1. Load the required R packages ---
library(tidyverse)
library(survival)
library(survminer)
library(gridExtra)
library(maxstat)  # for the maximally selected statistic method

# --- 2. Data preparation ---
# Rename the columns and merge clinical data
analysis_data <- Result_Percent %>%
  select(ID = 1, NeuroD1 = 2, ASCL2 = 3, SMAD9 = 4, HOXC10 = 5) %>%
  left_join(Clinical, by = "ID") %>%
  filter(!is.na(os_months) & !is.na(OS_event))  # drop samples with missing OS data

# Check data
print(paste("Number of samples used in OS analysis:", nrow(analysis_data)))

# If DFS data are available, prepare the DFS analysis data too
dfs_analysis_data <- Result_Percent %>%
  select(ID = 1, NeuroD1 = 2, ASCL2 = 3, SMAD9 = 4, HOXC10 = 5) %>%
  left_join(Clinical, by = "ID") %>%
  filter(!is.na(dfs_months) & !is.na(dfs_state))  # drop samples with missing DFS data

print(paste("Number of samples used in DFS analysis:", nrow(dfs_analysis_data)))

# --- 3. Define the marker list ---
markers <- c("NeuroD1", "ASCL2", "SMAD9", "HOXC10")

# --- 4. Group by optimal cutoff ---
# 4.1 Optimal cutoff for OS data
print("=== Computing the optimal cutoff for OS data ===")
os_cutpoints <- list()
os_marker_groups <- analysis_data

for(i in 1:length(markers)) {
  marker <- markers[i]
  
  tryCatch({
    # use surv_cutpoint to determine the optimal cutoff
    res.cut <- surv_cutpoint(
      data = analysis_data,
      time = "os_months",
      event = "OS_event",
      variables = marker,
      minprop = 0.1,  # at least 10% of the samples per group
      progressbar = FALSE
    )
    
    # extract the cutoff
    cutpoint <- res.cut$cutpoint[1, "cutpoint"]
    os_cutpoints[[marker]] <- cutpoint
    
    # group by the cutoff
    group_var <- paste0(marker, "_group")
    os_marker_groups[[group_var]] <- ifelse(
      os_marker_groups[[marker]] >= cutpoint, 
      "High", "Low"
    )
    os_marker_groups[[group_var]] <- factor(
      os_marker_groups[[group_var]], 
      levels = c("Low", "High")
    )
    
    print(paste(marker, "optimal OS cutpoint:", round(cutpoint, 2)))
    
  }, error = function(e) {
    print(paste("Error computing OS optimal cutpoint for", marker, ":", e$message))
    
    # fall back to the median on error
    cutpoint <- median(analysis_data[[marker]], na.rm = TRUE)
    os_cutpoints[[marker]] <- cutpoint
    
    # split at the median
    group_var <- paste0(marker, "_group")
    os_marker_groups[[group_var]] <- ifelse(
      os_marker_groups[[marker]] >= cutpoint, 
      "High", "Low"
    )
    os_marker_groups[[group_var]] <- factor(
      os_marker_groups[[group_var]], 
      levels = c("Low", "High")
    )
    
    print(paste(marker, "using median as cutpoint:", round(cutpoint, 2), "(due to error)"))
  })
}

# 4.2 Optimal cutoff for DFS data
print("=== Computing the optimal cutoff for DFS data ===")
dfs_cutpoints <- list()
dfs_marker_groups <- dfs_analysis_data

for(i in 1:length(markers)) {
  marker <- markers[i]
  
  tryCatch({
    # use surv_cutpoint to determine the optimal cutoff
    res.cut <- surv_cutpoint(
      data = dfs_analysis_data,
      time = "dfs_months",
      event = "dfs_state",
      variables = marker,
      minprop = 0.1,  # at least 10% of the samples per group
      progressbar = FALSE
    )
    
    # extract the cutoff
    cutpoint <- res.cut$cutpoint[1, "cutpoint"]
    dfs_cutpoints[[marker]] <- cutpoint
    
    # group by the cutoff
    group_var <- paste0(marker, "_group")
    dfs_marker_groups[[group_var]] <- ifelse(
      dfs_marker_groups[[marker]] >= cutpoint, 
      "High", "Low"
    )
    dfs_marker_groups[[group_var]] <- factor(
      dfs_marker_groups[[group_var]], 
      levels = c("Low", "High")
    )
    
    print(paste(marker, "optimal DFS cutpoint:", round(cutpoint, 2)))
    
  }, error = function(e) {
    print(paste("Error computing DFS optimal cutpoint for", marker, ":", e$message))
    
    # fall back to the median on error
    cutpoint <- median(dfs_analysis_data[[marker]], na.rm = TRUE)
    dfs_cutpoints[[marker]] <- cutpoint
    
    # split at the median
    group_var <- paste0(marker, "_group")
    dfs_marker_groups[[group_var]] <- ifelse(
      dfs_marker_groups[[marker]] >= cutpoint, 
      "High", "Low"
    )
    dfs_marker_groups[[group_var]] <- factor(
      dfs_marker_groups[[group_var]], 
      levels = c("Low", "High")
    )
    
    print(paste(marker, "using median as cutpoint:", round(cutpoint, 2), "(due to error)"))
  })
}

# --- 5. Create the survival analysis function ---
# DFS survival analysis function

# OS survival analysis function

# --- 6. Test individual markers ---
print("=== Test a single marker ===")
test_marker <- "NeuroD1"
print(paste("Testing", test_marker))

# Check data
print("Check the first rows of the DFS data:")
print(head(dfs_marker_groups[, c("dfs_months", "dfs_state", paste0(test_marker, "_group"))]))

print("Check the first rows of the OS data:")
print(head(os_marker_groups[, c("os_months", "OS_event", paste0(test_marker, "_group"))]))

# Test DFS
tryCatch({
  test_dfs_plot <- create_dfs_survival_plot(test_marker)
  print("DFS test passed!")
  print(test_dfs_plot)
}, error = function(e) {
  print(paste("DFS test failed:", e$message))
  print("Detailed error:")
  print(e)
})

# Test OS
tryCatch({
  test_os_plot <- create_os_survival_plot(test_marker)
  print("OS test passed!")
  print(test_os_plot)
}, error = function(e) {
  print(paste("OS test failed:", e$message))
  print("Detailed error:")
  print(e)
})

# --- 7. Create OS survival curves for each marker ---
print("=== Creating OS survival curves ===")
os_survival_plots <- list()

for(i in 1:length(markers)) {
  marker <- markers[i]
  print(paste("Processing", marker, "OS analysis..."))
  
  tryCatch({
    os_survival_plots[[marker]] <- create_os_survival_plot(marker)
    print(paste(marker, "OS analysis complete"))
  }, error = function(e) {
    print(paste("Error processing", marker, ":", e$message))
  })
}

# Show the OS survival curves
for(marker in names(os_survival_plots)) {
  print(os_survival_plots[[marker]])
}

# --- 8. Create DFS survival curves for each marker ---
print("=== Creating DFS survival curves ===")
dfs_survival_plots <- list()

for(i in 1:length(markers)) {
  marker <- markers[i]
  print(paste("Processing", marker, "DFS analysis..."))
  
  tryCatch({
    dfs_survival_plots[[marker]] <- create_dfs_survival_plot(marker)
    print(paste(marker, "DFS analysis complete"))
  }, error = function(e) {
    print(paste("Error processing", marker, ":", e$message))
  })
}

# Show the DFS survival curves
for(marker in names(dfs_survival_plots)) {
  print(dfs_survival_plots[[marker]])
}

# --- 9. Build the summary statistics table ---
print("=== Build summary statistics table ===")

# Summary of OS analysis results
os_results <- data.frame(
  Marker = character(),
  Cutpoint = numeric(),
  HR = numeric(),
  CI_lower = numeric(),
  CI_upper = numeric(),
  P_value = numeric(),
  stringsAsFactors = FALSE
)

for(marker in markers) {
  group_var <- paste0(marker, "_group")
  
  tryCatch({
    # use a direct vector approach instead of a formula
    complete_data <- os_marker_groups[!is.na(os_marker_groups$os_months) & 
                                        !is.na(os_marker_groups$OS_event) & 
                                        !is.na(os_marker_groups[[group_var]]), ]
    
    surv_obj <- Surv(complete_data$os_months, complete_data$OS_event)
    group_vec <- complete_data[[group_var]]
    
    cox <- coxph(surv_obj ~ group_vec)
    log_rank <- survdiff(surv_obj ~ group_vec)
    
    if(length(coef(cox)) > 0) {
      hr <- exp(coef(cox))
      ci <- exp(confint(cox))
      p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
      
      os_results <- rbind(os_results, data.frame(
        Marker = marker,
        Cutpoint = round(os_cutpoints[[marker]], 3),
        HR = round(hr, 3),
        CI_lower = round(ci[1], 3),
        CI_upper = round(ci[2], 3),
        P_value = round(p_value, 4)
      ))
    }
  }, error = function(e) {
    print(paste("Error computing OS statistics for", marker, ":", e$message))
  })
}

print("=== Summary of OS analysis results ===")
print(os_results)

# Summary of DFS analysis results
dfs_results <- data.frame(
  Marker = character(),
  Cutpoint = numeric(),
  HR = numeric(),
  CI_lower = numeric(),
  CI_upper = numeric(),
  P_value = numeric(),
  stringsAsFactors = FALSE
)

for(marker in markers) {
  group_var <- paste0(marker, "_group")
  
  tryCatch({
    # use a direct vector approach instead of a formula
    complete_data <- dfs_marker_groups[!is.na(dfs_marker_groups$dfs_months) & 
                                         !is.na(dfs_marker_groups$dfs_state) & 
                                         !is.na(dfs_marker_groups[[group_var]]), ]
    
    surv_obj <- Surv(complete_data$dfs_months, complete_data$dfs_state)
    group_vec <- complete_data[[group_var]]
    
    cox <- coxph(surv_obj ~ group_vec)
    log_rank <- survdiff(surv_obj ~ group_vec)
    
    if(length(coef(cox)) > 0) {
      hr <- exp(coef(cox))
      ci <- exp(confint(cox))
      p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
      
      dfs_results <- rbind(dfs_results, data.frame(
        Marker = marker,
        Cutpoint = round(dfs_cutpoints[[marker]], 3),
        HR = round(hr, 3),
        CI_lower = round(ci[1], 3),
        CI_upper = round(ci[2], 3),
        P_value = round(p_value, 4)
      ))
    }
  }, error = function(e) {
    print(paste("Error computing DFS statistics for", marker, ":", e$message))
  })
}

print("=== Summary of DFS analysis results ===")
print(dfs_results)

# --- 10. Inspect sample distribution per group ---
print("=== Sample distribution by high/low expression group for each marker in OS analysis ===")
for(marker in markers) {
  group_var <- paste0(marker, "_group")
  cat("\n", marker, ":\n")
  print(table(os_marker_groups[[group_var]]))
}

print("\n=== Sample distribution by high/low expression group for each marker in DFS analysis ===")
for(marker in markers) {
  group_var <- paste0(marker, "_group")
  cat("\n", marker, ":\n")
  print(table(dfs_marker_groups[[group_var]]))
}

# --- 11. Save results ---
# Save the OS and DFS result tables
write.csv(os_results, "OS_optimal_cutpoint_results.csv", row.names = FALSE)
write.csv(dfs_results, "DFS_optimal_cutpoint_results.csv", row.names = FALSE)

# Save all survival curves as PDF
pdf("OS_survival_curves_optimal_cutpoint.pdf", width = 10, height = 8)
for(marker in names(os_survival_plots)) {
  print(os_survival_plots[[marker]])
}
dev.off()

pdf("DFS_survival_curves_optimal_cutpoint.pdf", width = 10, height = 8)
for(marker in names(dfs_survival_plots)) {
  print(dfs_survival_plots[[marker]])
}
dev.off()

# Save cutoff values
cutpoints_df <- data.frame(
  Marker = markers,
  OS_cutpoint = sapply(markers, function(m) os_cutpoints[[m]]),
  DFS_cutpoint = sapply(markers, function(m) dfs_cutpoints[[m]])
)
write.csv(cutpoints_df, "optimal_cutpoints.csv", row.names = FALSE)

# Print an analysis-complete message
print("=== Survival analysis based on the optimal cutoff complete ===")
###High/low grouping based on H-score##################
# --- 1. Load the required R packages ---
library(tidyverse)
library(survival)
library(survminer)
library(gridExtra)

# --- 2. Data preparation ---
# Rename the columns and merge clinical data
analysis_data <- Result_IH %>%
  select(ID = 1, SMAD9 = SMAD9_Score, HOXC10 = HOXC10_Score, 
         NeuroD1 = NeuroD1_Score, ASCL2 = ASCL2_Score) %>%
  left_join(Clinical, by = "ID") %>%
  filter(!is.na(os_months) & !is.na(OS_event))  # drop samples with missing OS data

# Check data
print(paste("Number of samples used in OS analysis:", nrow(analysis_data)))

# If DFS data are available, prepare the DFS analysis data too
dfs_analysis_data <- Result_IH %>%
  select(ID = 1, SMAD9 = SMAD9_Score, HOXC10 = HOXC10_Score, 
         NeuroD1 = NeuroD1_Score, ASCL2 = ASCL2_Score) %>%
  left_join(Clinical, by = "ID") %>%
  filter(!is.na(dfs_months) & !is.na(dfs_state))  # drop samples with missing DFS data

print(paste("Number of samples used in DFS analysis:", nrow(dfs_analysis_data)))

# --- 3. Split high/low expression groups by median ---
markers <- c("NeuroD1", "ASCL2", "SMAD9", "HOXC10")

# Create high/low groups for the OS data
os_marker_groups <- analysis_data %>%
  mutate(
    NeuroD1_group = ifelse(NeuroD1 >= median(NeuroD1, na.rm = TRUE), "High", "Low"),
    ASCL2_group = ifelse(ASCL2 >= median(ASCL2, na.rm = TRUE), "High", "Low"),
    SMAD9_group = ifelse(SMAD9 >= median(SMAD9, na.rm = TRUE), "High", "Low"),
    HOXC10_group = ifelse(HOXC10 >= median(HOXC10, na.rm = TRUE), "High", "Low")
  ) %>%
  mutate(across(ends_with("_group"), ~factor(., levels = c("Low", "High"))))

# Create high/low groups for the DFS data
dfs_marker_groups <- dfs_analysis_data %>%
  mutate(
    NeuroD1_group = ifelse(NeuroD1 >= median(NeuroD1, na.rm = TRUE), "High", "Low"),
    ASCL2_group = ifelse(ASCL2 >= median(ASCL2, na.rm = TRUE), "High", "Low"),
    SMAD9_group = ifelse(SMAD9 >= median(SMAD9, na.rm = TRUE), "High", "Low"),
    HOXC10_group = ifelse(HOXC10 >= median(HOXC10, na.rm = TRUE), "High", "Low")
  ) %>%
  mutate(across(ends_with("_group"), ~factor(., levels = c("Low", "High"))))

# Fully rewritten survival analysis function - avoids building the formula dynamically

# Rewrite the OS survival analysis function the same way

# Test one marker first to see whether it works
print("=== Test a single marker ===")
test_marker <- "NeuroD1"
print(paste("Testing", test_marker))

# Check data
print("Check the first rows of the DFS data:")
print(head(dfs_marker_groups[, c("dfs_months", "dfs_state", paste0(test_marker, "_group"))]))

print("Check the first rows of the OS data:")
print(head(os_marker_groups[, c("os_months", "OS_event", paste0(test_marker, "_group"))]))

# Test DFS
tryCatch({
  test_dfs_plot <- create_dfs_survival_plot(test_marker)
  print("DFS test passed!")
  print(test_dfs_plot)
}, error = function(e) {
  print(paste("DFS test failed:", e$message))
  print("Detailed error:")
  print(e)
})

# Test OS
tryCatch({
  test_os_plot <- create_os_survival_plot(test_marker)
  print("OS test passed!")
  print(test_os_plot)
}, error = function(e) {
  print(paste("OS test failed:", e$message))
  print("Detailed error:")
  print(e)
})

# --- 5. Create OS survival curves for each marker ---
print("=== Creating OS survival curves ===")
os_survival_plots <- list()

for(i in 1:length(markers)) {
  marker <- markers[i]
  print(paste("Processing", marker, "OS analysis..."))
  
  tryCatch({
    os_survival_plots[[marker]] <- create_os_survival_plot(marker)
    print(paste(marker, "OS analysis complete"))
  }, error = function(e) {
    print(paste("Error processing", marker, ":", e$message))
  })
}

# Show the OS survival curves
for(marker in names(os_survival_plots)) {
  print(os_survival_plots[[marker]])
}

# --- 6. Create DFS survival curves for each marker ---
print("=== Creating DFS survival curves ===")
dfs_survival_plots <- list()

for(i in 1:length(markers)) {
  marker <- markers[i]
  print(paste("Processing", marker, "DFS analysis..."))
  
  tryCatch({
    dfs_survival_plots[[marker]] <- create_dfs_survival_plot(marker)
    print(paste(marker, "DFS analysis complete"))
  }, error = function(e) {
    print(paste("Error processing", marker, ":", e$message))
  })
}

# Show the DFS survival curves
for(marker in names(dfs_survival_plots)) {
  print(dfs_survival_plots[[marker]])
}

# --- 7. Build the summary statistics table ---
print("=== Build summary statistics table ===")

# Summary of OS analysis results
os_results <- data.frame(
  Marker = character(),
  HR = numeric(),
  CI_lower = numeric(),
  CI_upper = numeric(),
  P_value = numeric(),
  stringsAsFactors = FALSE
)

for(marker in markers) {
  group_var <- paste0(marker, "_group")
  
  tryCatch({
    # use a direct vector approach instead of a formula
    complete_data <- os_marker_groups[!is.na(os_marker_groups$os_months) & 
                                        !is.na(os_marker_groups$OS_event) & 
                                        !is.na(os_marker_groups[[group_var]]), ]
    
    surv_obj <- Surv(complete_data$os_months, complete_data$OS_event)
    group_vec <- complete_data[[group_var]]
    
    cox <- coxph(surv_obj ~ group_vec)
    log_rank <- survdiff(surv_obj ~ group_vec)
    
    if(length(coef(cox)) > 0) {
      hr <- exp(coef(cox))
      ci <- exp(confint(cox))
      p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
      
      os_results <- rbind(os_results, data.frame(
        Marker = marker,
        HR = round(hr, 3),
        CI_lower = round(ci[1], 3),
        CI_upper = round(ci[2], 3),
        P_value = round(p_value, 3)
      ))
    }
  }, error = function(e) {
    print(paste("Error computing OS statistics for", marker, ":", e$message))
  })
}

print("=== Summary of OS analysis results ===")
print(os_results)

# Summary of DFS analysis results
dfs_results <- data.frame(
  Marker = character(),
  HR = numeric(),
  CI_lower = numeric(),
  CI_upper = numeric(),
  P_value = numeric(),
  stringsAsFactors = FALSE
)

for(marker in markers) {
  group_var <- paste0(marker, "_group")
  
  tryCatch({
    # use a direct vector approach instead of a formula
    complete_data <- dfs_marker_groups[!is.na(dfs_marker_groups$dfs_months) & 
                                         !is.na(dfs_marker_groups$dfs_state) & 
                                         !is.na(dfs_marker_groups[[group_var]]), ]
    
    surv_obj <- Surv(complete_data$dfs_months, complete_data$dfs_state)
    group_vec <- complete_data[[group_var]]
    
    cox <- coxph(surv_obj ~ group_vec)
    log_rank <- survdiff(surv_obj ~ group_vec)
    
    if(length(coef(cox)) > 0) {
      hr <- exp(coef(cox))
      ci <- exp(confint(cox))
      p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
      
      dfs_results <- rbind(dfs_results, data.frame(
        Marker = marker,
        HR = round(hr, 3),
        CI_lower = round(ci[1], 3),
        CI_upper = round(ci[2], 3),
        P_value = round(p_value, 3)
      ))
    }
  }, error = function(e) {
    print(paste("Error computing DFS statistics for", marker, ":", e$message))
  })
}

print("=== Summary of DFS analysis results ===")
print(dfs_results)

# --- 8. Inspect sample distribution per group ---
print("=== Sample distribution by high/low expression group for each marker in OS analysis ===")
for(marker in markers) {
  group_var <- paste0(marker, "_group")
  cat("\n", marker, ":\n")
  print(table(os_marker_groups[[group_var]]))
}

print("\n=== Sample distribution by high/low expression group for each marker in DFS analysis ===")
for(marker in markers) {
  group_var <- paste0(marker, "_group")
  cat("\n", marker, ":\n")
  print(table(dfs_marker_groups[[group_var]]))
}

# --- 9. Save results ---
# Save the OS and DFS result tables
write.csv(os_results, "OS_score_results_summary.csv", row.names = FALSE)
write.csv(dfs_results, "DFS_score_results_summary.csv", row.names = FALSE)

# Save all survival curves as PDF
pdf("OS_survival_curves_scores.pdf", width = 10, height = 8)
for(marker in names(os_survival_plots)) {
  print(os_survival_plots[[marker]])
}
dev.off()

pdf("DFS_survival_curves_scores.pdf", width = 10, height = 8)
for(marker in names(dfs_survival_plots)) {
  print(dfs_survival_plots[[marker]])
}
dev.off()

# Print an analysis-complete message
print("=== Survival analysis based on score complete ===")

###Optimal cutoff grouping based on H-score##################
# --- 1. Load the required R packages ---
library(tidyverse)
library(survival)
library(survminer)
library(gridExtra)
library(maxstat)  # for the maximally selected statistic method

# --- 2. Data preparation ---
# Rename the columns and merge clinical data
analysis_data <- Result_IH %>%
  select(ID = 1, SMAD9 = SMAD9_Score, HOXC10 = HOXC10_Score, 
         NeuroD1 = NeuroD1_Score, ASCL2 = ASCL2_Score) %>%
  left_join(Clinical, by = "ID") %>%
  filter(!is.na(os_months) & !is.na(OS_event))  # drop samples with missing OS data

# Check data
print(paste("Number of samples used in OS analysis:", nrow(analysis_data)))

# If DFS data are available, prepare the DFS analysis data too
dfs_analysis_data <- Result_IH %>%
  select(ID = 1, SMAD9 = SMAD9_Score, HOXC10 = HOXC10_Score, 
         NeuroD1 = NeuroD1_Score, ASCL2 = ASCL2_Score) %>%
  left_join(Clinical, by = "ID") %>%
  filter(!is.na(dfs_months) & !is.na(dfs_state))  # drop samples with missing DFS data

print(paste("Number of samples used in DFS analysis:", nrow(dfs_analysis_data)))

# --- 3. Define the marker list ---
markers <- c("NeuroD1", "ASCL2", "SMAD9", "HOXC10")

# --- 4. Group by optimal cutoff ---
# 4.1 Optimal cutoff for OS data
print("=== Computing the optimal cutoff for OS data ===")
os_cutpoints <- list()
os_marker_groups <- analysis_data

for(i in 1:length(markers)) {
  marker <- markers[i]
  
  tryCatch({
    # use surv_cutpoint to determine the optimal cutoff
    res.cut <- surv_cutpoint(
      data = analysis_data,
      time = "os_months",
      event = "OS_event",
      variables = marker,
      minprop = 0.1,  # at least 10% of the samples per group
      progressbar = FALSE
    )
    
    # extract the cutoff
    cutpoint <- res.cut$cutpoint[1, "cutpoint"]
    os_cutpoints[[marker]] <- cutpoint
    
    # group by the cutoff
    group_var <- paste0(marker, "_group")
    os_marker_groups[[group_var]] <- ifelse(
      os_marker_groups[[marker]] >= cutpoint, 
      "High", "Low"
    )
    os_marker_groups[[group_var]] <- factor(
      os_marker_groups[[group_var]], 
      levels = c("Low", "High")
    )
    
    print(paste(marker, "optimal OS cutpoint:", round(cutpoint, 2)))
    
  }, error = function(e) {
    print(paste("Error computing OS optimal cutpoint for", marker, ":", e$message))
    
    # fall back to the median on error
    cutpoint <- median(analysis_data[[marker]], na.rm = TRUE)
    os_cutpoints[[marker]] <- cutpoint
    
    # split at the median
    group_var <- paste0(marker, "_group")
    os_marker_groups[[group_var]] <- ifelse(
      os_marker_groups[[marker]] >= cutpoint, 
      "High", "Low"
    )
    os_marker_groups[[group_var]] <- factor(
      os_marker_groups[[group_var]], 
      levels = c("Low", "High")
    )
    
    print(paste(marker, "using median as cutpoint:", round(cutpoint, 2), "(due to error)"))
  })
}

# 4.2 Optimal cutoff for DFS data
print("=== Computing the optimal cutoff for DFS data ===")
dfs_cutpoints <- list()
dfs_marker_groups <- dfs_analysis_data

for(i in 1:length(markers)) {
  marker <- markers[i]
  
  tryCatch({
    # use surv_cutpoint to determine the optimal cutoff
    res.cut <- surv_cutpoint(
      data = dfs_analysis_data,
      time = "dfs_months",
      event = "dfs_state",
      variables = marker,
      minprop = 0.1,  # at least 10% of the samples per group
      progressbar = FALSE
    )
    
    # extract the cutoff
    cutpoint <- res.cut$cutpoint[1, "cutpoint"]
    dfs_cutpoints[[marker]] <- cutpoint
    
    # group by the cutoff
    group_var <- paste0(marker, "_group")
    dfs_marker_groups[[group_var]] <- ifelse(
      dfs_marker_groups[[marker]] >= cutpoint, 
      "High", "Low"
    )
    dfs_marker_groups[[group_var]] <- factor(
      dfs_marker_groups[[group_var]], 
      levels = c("Low", "High")
    )
    
    print(paste(marker, "optimal DFS cutpoint:", round(cutpoint, 2)))
    
  }, error = function(e) {
    print(paste("Error computing DFS optimal cutpoint for", marker, ":", e$message))
    
    # fall back to the median on error
    cutpoint <- median(dfs_analysis_data[[marker]], na.rm = TRUE)
    dfs_cutpoints[[marker]] <- cutpoint
    
    # split at the median
    group_var <- paste0(marker, "_group")
    dfs_marker_groups[[group_var]] <- ifelse(
      dfs_marker_groups[[marker]] >= cutpoint, 
      "High", "Low"
    )
    dfs_marker_groups[[group_var]] <- factor(
      dfs_marker_groups[[group_var]], 
      levels = c("Low", "High")
    )
    
    print(paste(marker, "using median as cutpoint:", round(cutpoint, 2), "(due to error)"))
  })
}

# --- 5. Create the survival analysis function ---
# DFS survival analysis function

# OS survival analysis function

# --- 6. Test individual markers ---
print("=== Test a single marker ===")
test_marker <- "NeuroD1"
print(paste("Testing", test_marker))

# Check data
print("Check the first rows of the DFS data:")
print(head(dfs_marker_groups[, c("dfs_months", "dfs_state", paste0(test_marker, "_group"))]))

print("Check the first rows of the OS data:")
print(head(os_marker_groups[, c("os_months", "OS_event", paste0(test_marker, "_group"))]))

# Test DFS
tryCatch({
  test_dfs_plot <- create_dfs_survival_plot(test_marker)
  print("DFS test passed!")
  print(test_dfs_plot)
}, error = function(e) {
  print(paste("DFS test failed:", e$message))
  print("Detailed error:")
  print(e)
})

# Test OS
tryCatch({
  test_os_plot <- create_os_survival_plot(test_marker)
  print("OS test passed!")
  print(test_os_plot)
}, error = function(e) {
  print(paste("OS test failed:", e$message))
  print("Detailed error:")
  print(e)
})

# --- 7. Create OS survival curves for each marker ---
print("=== Creating OS survival curves ===")
os_survival_plots <- list()

for(i in 1:length(markers)) {
  marker <- markers[i]
  print(paste("Processing", marker, "OS analysis..."))
  
  tryCatch({
    os_survival_plots[[marker]] <- create_os_survival_plot(marker)
    print(paste(marker, "OS analysis complete"))
  }, error = function(e) {
    print(paste("Error processing", marker, ":", e$message))
  })
}

# Show the OS survival curves
for(marker in names(os_survival_plots)) {
  print(os_survival_plots[[marker]])
}

# --- 8. Create DFS survival curves for each marker ---
print("=== Creating DFS survival curves ===")
dfs_survival_plots <- list()

for(i in 1:length(markers)) {
  marker <- markers[i]
  print(paste("Processing", marker, "DFS analysis..."))
  
  tryCatch({
    dfs_survival_plots[[marker]] <- create_dfs_survival_plot(marker)
    print(paste(marker, "DFS analysis complete"))
  }, error = function(e) {
    print(paste("Error processing", marker, ":", e$message))
  })
}

# Show the DFS survival curves
for(marker in names(dfs_survival_plots)) {
  print(dfs_survival_plots[[marker]])
}

# --- 9. Build the summary statistics table ---
print("=== Build summary statistics table ===")

# Summary of OS analysis results
os_results <- data.frame(
  Marker = character(),
  Cutpoint = numeric(),
  HR = numeric(),
  CI_lower = numeric(),
  CI_upper = numeric(),
  P_value = numeric(),
  stringsAsFactors = FALSE
)

for(marker in markers) {
  group_var <- paste0(marker, "_group")
  
  tryCatch({
    # use a direct vector approach instead of a formula
    complete_data <- os_marker_groups[!is.na(os_marker_groups$os_months) & 
                                        !is.na(os_marker_groups$OS_event) & 
                                        !is.na(os_marker_groups[[group_var]]), ]
    
    surv_obj <- Surv(complete_data$os_months, complete_data$OS_event)
    group_vec <- complete_data[[group_var]]
    
    cox <- coxph(surv_obj ~ group_vec)
    log_rank <- survdiff(surv_obj ~ group_vec)
    
    if(length(coef(cox)) > 0) {
      hr <- exp(coef(cox))
      ci <- exp(confint(cox))
      p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
      
      os_results <- rbind(os_results, data.frame(
        Marker = marker,
        Cutpoint = round(os_cutpoints[[marker]], 3),
        HR = round(hr, 3),
        CI_lower = round(ci[1], 3),
        CI_upper = round(ci[2], 3),
        P_value = round(p_value, 4)
      ))
    }
  }, error = function(e) {
    print(paste("Error computing OS statistics for", marker, ":", e$message))
  })
}

print("=== Summary of OS analysis results ===")
print(os_results)

# Summary of DFS analysis results
dfs_results <- data.frame(
  Marker = character(),
  Cutpoint = numeric(),
  HR = numeric(),
  CI_lower = numeric(),
  CI_upper = numeric(),
  P_value = numeric(),
  stringsAsFactors = FALSE
)

for(marker in markers) {
  group_var <- paste0(marker, "_group")
  
  tryCatch({
    # use a direct vector approach instead of a formula
    complete_data <- dfs_marker_groups[!is.na(dfs_marker_groups$dfs_months) & 
                                         !is.na(dfs_marker_groups$dfs_state) & 
                                         !is.na(dfs_marker_groups[[group_var]]), ]
    
    surv_obj <- Surv(complete_data$dfs_months, complete_data$dfs_state)
    group_vec <- complete_data[[group_var]]
    
    cox <- coxph(surv_obj ~ group_vec)
    log_rank <- survdiff(surv_obj ~ group_vec)
    
    if(length(coef(cox)) > 0) {
      hr <- exp(coef(cox))
      ci <- exp(confint(cox))
      p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
      
      dfs_results <- rbind(dfs_results, data.frame(
        Marker = marker,
        Cutpoint = round(dfs_cutpoints[[marker]], 3),
        HR = round(hr, 3),
        CI_lower = round(ci[1], 3),
        CI_upper = round(ci[2], 3),
        P_value = round(p_value, 4)
      ))
    }
  }, error = function(e) {
    print(paste("Error computing DFS statistics for", marker, ":", e$message))
  })
}

print("=== Summary of DFS analysis results ===")
print(dfs_results)

# --- 10. Inspect sample distribution per group ---
print("=== Sample distribution by high/low expression group for each marker in OS analysis ===")
for(marker in markers) {
  group_var <- paste0(marker, "_group")
  cat("\n", marker, ":\n")
  print(table(os_marker_groups[[group_var]]))
}

print("\n=== Sample distribution by high/low expression group for each marker in DFS analysis ===")
for(marker in markers) {
  group_var <- paste0(marker, "_group")
  cat("\n", marker, ":\n")
  print(table(dfs_marker_groups[[group_var]]))
}

# --- 11. Save results ---
# Save the OS and DFS result tables
write.csv(os_results, "OS_score_optimal_cutpoint_results.csv", row.names = FALSE)
write.csv(dfs_results, "DFS_score_optimal_cutpoint_results.csv", row.names = FALSE)

# Save all survival curves as PDF
pdf("OS_survival_curves_score_optimal_cutpoint.pdf", width = 10, height = 8)
for(marker in names(os_survival_plots)) {
  print(os_survival_plots[[marker]])
}
dev.off()

pdf("DFS_survival_curves_score_optimal_cutpoint.pdf", width = 10, height = 8)
for(marker in names(dfs_survival_plots)) {
  print(dfs_survival_plots[[marker]])
}
dev.off()

# Save cutoff values
cutpoints_df <- data.frame(
  Marker = markers,
  OS_cutpoint = sapply(markers, function(m) os_cutpoints[[m]]),
  DFS_cutpoint = sapply(markers, function(m) dfs_cutpoints[[m]])
)
write.csv(cutpoints_df, "score_optimal_cutpoints.csv", row.names = FALSE)

# Print an analysis-complete message
print("=== Survival analysis based on the optimal H-score cutoff complete ===")
###Compute from density#######################
# --- 1. Load the required R packages ---
library(tidyverse)
library(survival)
library(survminer)
library(gridExtra)
# Convert square micrometres to square millimetres (1 mm² = 1,000,000 μm²)
Result_processed <- Result_MJ %>%
  mutate(
    # convert area units: μm² → mm²
    Area_1_mm2 = Area_1 / 1000000,
    Area_2_mm2 = Area_2 / 1000000,
    
    # compute cell density (cells/mm²)
    NeuroD1_Density = NeuroD1_Cells / Area_1_mm2,
    ASCL2_Density = ASCL2_Cells / Area_1_mm2,
    SMAD9_Density = SMAD9_Cells / Area_2_mm2,
    HOXC10_Density = HOXC10_Cells / Area_2_mm2
  ) %>%
  # Select columns for analysis
  select(ID, NeuroD1_Density, ASCL2_Density, SMAD9_Density, HOXC10_Density)

# --- 2. Data preparation ---
# Use the density data computed earlier
density_data <- Result_processed  # previously computed density data

# Check density data
print("Structure of the density data:")
str(density_data)
print("First rows of the density data:")
head(density_data)

# Merge density data and clinical data
analysis_data <- density_data %>%
  left_join(Clinical, by = "ID") %>%
  filter(!is.na(os_months) & !is.na(OS_event))  # drop samples with missing OS data

# Check data
print(paste("Number of samples used in OS analysis:", nrow(analysis_data)))

# If DFS data are available, prepare the DFS analysis data too
dfs_analysis_data <- density_data %>%
  left_join(Clinical, by = "ID") %>%
  filter(!is.na(dfs_months) & !is.na(dfs_state))  # drop samples with missing DFS data

print(paste("Number of samples used in DFS analysis:", nrow(dfs_analysis_data)))

# --- 3. Split high/low density groups by median ---
markers <- c("NeuroD1", "ASCL2", "SMAD9", "HOXC10")

# Create high/low groups for the OS data
os_marker_groups <- analysis_data %>%
  mutate(
    NeuroD1_group = ifelse(NeuroD1_Density >= median(NeuroD1_Density, na.rm = TRUE), "High", "Low"),
    ASCL2_group = ifelse(ASCL2_Density >= median(ASCL2_Density, na.rm = TRUE), "High", "Low"),
    SMAD9_group = ifelse(SMAD9_Density >= median(SMAD9_Density, na.rm = TRUE), "High", "Low"),
    HOXC10_group = ifelse(HOXC10_Density >= median(HOXC10_Density, na.rm = TRUE), "High", "Low")
  ) %>%
  mutate(across(ends_with("_group"), ~factor(., levels = c("Low", "High"))))

# Create high/low groups for the DFS data
dfs_marker_groups <- dfs_analysis_data %>%
  mutate(
    NeuroD1_group = ifelse(NeuroD1_Density >= median(NeuroD1_Density, na.rm = TRUE), "High", "Low"),
    ASCL2_group = ifelse(ASCL2_Density >= median(ASCL2_Density, na.rm = TRUE), "High", "Low"),
    SMAD9_group = ifelse(SMAD9_Density >= median(SMAD9_Density, na.rm = TRUE), "High", "Low"),
    HOXC10_group = ifelse(HOXC10_Density >= median(HOXC10_Density, na.rm = TRUE), "High", "Low")
  ) %>%
  mutate(across(ends_with("_group"), ~factor(., levels = c("Low", "High"))))

# --- 4. Create the survival analysis function ---
# DFS survival analysis function

# OS survival analysis function

# --- 5. Test individual markers ---
print("=== Test a single marker ===")
test_marker <- "NeuroD1"
print(paste("Testing", test_marker))

# Check data
print("Check the first rows of the DFS data:")
print(head(dfs_marker_groups[, c("dfs_months", "dfs_state", paste0(test_marker, "_group"))]))

print("Check the first rows of the OS data:")
print(head(os_marker_groups[, c("os_months", "OS_event", paste0(test_marker, "_group"))]))

# Test DFS
tryCatch({
  test_dfs_plot <- create_dfs_survival_plot(test_marker)
  print("DFS test passed!")
  print(test_dfs_plot)
}, error = function(e) {
  print(paste("DFS test failed:", e$message))
  print("Detailed error:")
  print(e)
})

# Test OS
tryCatch({
  test_os_plot <- create_os_survival_plot(test_marker)
  print("OS test passed!")
  print(test_os_plot)
}, error = function(e) {
  print(paste("OS test failed:", e$message))
  print("Detailed error:")
  print(e)
})

# --- 6. Create OS survival curves for each marker ---
print("=== Creating OS survival curves ===")
os_survival_plots <- list()

for(i in 1:length(markers)) {
  marker <- markers[i]
  print(paste("Processing", marker, "OS analysis..."))
  
  tryCatch({
    os_survival_plots[[marker]] <- create_os_survival_plot(marker)
    print(paste(marker, "OS analysis complete"))
  }, error = function(e) {
    print(paste("Error processing", marker, ":", e$message))
  })
}

# Show the OS survival curves
for(marker in names(os_survival_plots)) {
  print(os_survival_plots[[marker]])
}

# --- 7. Create DFS survival curves for each marker ---
print("=== Creating DFS survival curves ===")
dfs_survival_plots <- list()

for(i in 1:length(markers)) {
  marker <- markers[i]
  print(paste("Processing", marker, "DFS analysis..."))
  
  tryCatch({
    dfs_survival_plots[[marker]] <- create_dfs_survival_plot(marker)
    print(paste(marker, "DFS analysis complete"))
  }, error = function(e) {
    print(paste("Error processing", marker, ":", e$message))
  })
}

# Show the DFS survival curves
for(marker in names(dfs_survival_plots)) {
  print(dfs_survival_plots[[marker]])
}

# --- 8. Build the summary statistics table ---
print("=== Build summary statistics table ===")

# Summary of OS analysis results
os_results <- data.frame(
  Marker = character(),
  HR = numeric(),
  CI_lower = numeric(),
  CI_upper = numeric(),
  P_value = numeric(),
  stringsAsFactors = FALSE
)

for(marker in markers) {
  group_var <- paste0(marker, "_group")
  
  tryCatch({
    # use a direct vector approach instead of a formula
    complete_data <- os_marker_groups[!is.na(os_marker_groups$os_months) & 
                                        !is.na(os_marker_groups$OS_event) & 
                                        !is.na(os_marker_groups[[group_var]]), ]
    
    surv_obj <- Surv(complete_data$os_months, complete_data$OS_event)
    group_vec <- complete_data[[group_var]]
    
    cox <- coxph(surv_obj ~ group_vec)
    log_rank <- survdiff(surv_obj ~ group_vec)
    
    if(length(coef(cox)) > 0) {
      hr <- exp(coef(cox))
      ci <- exp(confint(cox))
      p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
      
      os_results <- rbind(os_results, data.frame(
        Marker = marker,
        HR = round(hr, 3),
        CI_lower = round(ci[1], 3),
        CI_upper = round(ci[2], 3),
        P_value = round(p_value, 3)
      ))
    }
  }, error = function(e) {
    print(paste("Error computing OS statistics for", marker, ":", e$message))
  })
}

print("=== Summary of OS analysis results ===")
print(os_results)

# Summary of DFS analysis results
dfs_results <- data.frame(
  Marker = character(),
  HR = numeric(),
  CI_lower = numeric(),
  CI_upper = numeric(),
  P_value = numeric(),
  stringsAsFactors = FALSE
)

for(marker in markers) {
  group_var <- paste0(marker, "_group")
  
  tryCatch({
    # use a direct vector approach instead of a formula
    complete_data <- dfs_marker_groups[!is.na(dfs_marker_groups$dfs_months) & 
                                         !is.na(dfs_marker_groups$dfs_state) & 
                                         !is.na(dfs_marker_groups[[group_var]]), ]
    
    surv_obj <- Surv(complete_data$dfs_months, complete_data$dfs_state)
    group_vec <- complete_data[[group_var]]
    
    cox <- coxph(surv_obj ~ group_vec)
    log_rank <- survdiff(surv_obj ~ group_vec)
    
    if(length(coef(cox)) > 0) {
      hr <- exp(coef(cox))
      ci <- exp(confint(cox))
      p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
      
      dfs_results <- rbind(dfs_results, data.frame(
        Marker = marker,
        HR = round(hr, 3),
        CI_lower = round(ci[1], 3),
        CI_upper = round(ci[2], 3),
        P_value = round(p_value, 3)
      ))
    }
  }, error = function(e) {
    print(paste("Error computing DFS statistics for", marker, ":", e$message))
  })
}

print("=== Summary of DFS analysis results ===")
print(dfs_results)

# --- 9. Inspect sample distribution per group ---
print("=== Sample distribution by high/low density group for each marker in OS analysis ===")
for(marker in markers) {
  group_var <- paste0(marker, "_group")
  cat("\n", marker, ":\n")
  print(table(os_marker_groups[[group_var]]))
}

print("\n=== Sample distribution by high/low density group for each marker in DFS analysis ===")
for(marker in markers) {
  group_var <- paste0(marker, "_group")
  cat("\n", marker, ":\n")
  print(table(dfs_marker_groups[[group_var]]))
}

# --- 10. Save results ---
# Save the OS and DFS result tables
write.csv(os_results, "OS_density_results_summary.csv", row.names = FALSE)
write.csv(dfs_results, "DFS_density_results_summary.csv", row.names = FALSE)

# Save all survival curves as PDF
pdf("OS_survival_curves_density.pdf", width = 10, height = 8)
for(marker in names(os_survival_plots)) {
  print(os_survival_plots[[marker]])
}
dev.off()

pdf("DFS_survival_curves_density.pdf", width = 10, height = 8)
for(marker in names(dfs_survival_plots)) {
  print(dfs_survival_plots[[marker]])
}
dev.off()

# Print an analysis-complete message
print("=== Survival analysis based on cell density complete ===")
###Cell density_optimal cutoff###############
# --- 1. Load the required R packages ---
library(tidyverse)
library(survival)
library(survminer)
library(gridExtra)
library(maxstat)  # for the maximally selected statistic method

# --- 2. Data preparation ---
# Use the density data computed earlier
density_data <- Result_processed  # previously computed density data

# Check density data
print("Structure of the density data:")
str(density_data)
print("First rows of the density data:")
head(density_data)

# Merge density data and clinical data
analysis_data <- density_data %>%
  left_join(Clinical, by = "ID") %>%
  filter(!is.na(os_months) & !is.na(OS_event))  # drop samples with missing OS data

# Check data
print(paste("Number of samples used in OS analysis:", nrow(analysis_data)))

# If DFS data are available, prepare the DFS analysis data too
dfs_analysis_data <- density_data %>%
  left_join(Clinical, by = "ID") %>%
  filter(!is.na(dfs_months) & !is.na(dfs_state))  # drop samples with missing DFS data

print(paste("Number of samples used in DFS analysis:", nrow(dfs_analysis_data)))

# --- 3. Define the marker list ---
markers <- c("NeuroD1", "ASCL2", "SMAD9", "HOXC10")
density_cols <- paste0(markers, "_Density")

# --- 4. Group by optimal cutoff ---
# 4.1 Optimal cutoff for OS data
print("=== Computing the optimal cutoff for OS data ===")
os_cutpoints <- list()
os_marker_groups <- analysis_data

for(i in 1:length(markers)) {
  marker <- markers[i]
  density_col <- paste0(marker, "_Density")
  
  tryCatch({
    # use surv_cutpoint to determine the optimal cutoff
    res.cut <- surv_cutpoint(
      data = analysis_data,
      time = "os_months",
      event = "OS_event",
      variables = density_col,
      minprop = 0.1,  # at least 10% of the samples per group
      progressbar = FALSE
    )
    
    # extract the cutoff
    cutpoint <- res.cut$cutpoint[1, "cutpoint"]
    os_cutpoints[[marker]] <- cutpoint
    
    # group by the cutoff
    group_var <- paste0(marker, "_group")
    os_marker_groups[[group_var]] <- ifelse(
      os_marker_groups[[density_col]] >= cutpoint, 
      "High", "Low"
    )
    os_marker_groups[[group_var]] <- factor(
      os_marker_groups[[group_var]], 
      levels = c("Low", "High")
    )
    
    print(paste(marker, "optimal OS cutpoint:", round(cutpoint, 2)))
    
  }, error = function(e) {
    print(paste("Error computing OS optimal cutpoint for", marker, ":", e$message))
    
    # fall back to the median on error
    cutpoint <- median(analysis_data[[density_col]], na.rm = TRUE)
    os_cutpoints[[marker]] <- cutpoint
    
    # split at the median
    group_var <- paste0(marker, "_group")
    os_marker_groups[[group_var]] <- ifelse(
      os_marker_groups[[density_col]] >= cutpoint, 
      "High", "Low"
    )
    os_marker_groups[[group_var]] <- factor(
      os_marker_groups[[group_var]], 
      levels = c("Low", "High")
    )
    
    print(paste(marker, "using median as cutpoint:", round(cutpoint, 2), "(due to error)"))
  })
}

# 4.2 Optimal cutoff for DFS data
print("=== Computing the optimal cutoff for DFS data ===")
dfs_cutpoints <- list()
dfs_marker_groups <- dfs_analysis_data

for(i in 1:length(markers)) {
  marker <- markers[i]
  density_col <- paste0(marker, "_Density")
  
  tryCatch({
    # use surv_cutpoint to determine the optimal cutoff
    res.cut <- surv_cutpoint(
      data = dfs_analysis_data,
      time = "dfs_months",
      event = "dfs_state",
      variables = density_col,
      minprop = 0.1,  # at least 10% of the samples per group
      progressbar = FALSE
    )
    
    # extract the cutoff
    cutpoint <- res.cut$cutpoint[1, "cutpoint"]
    dfs_cutpoints[[marker]] <- cutpoint
    
    # group by the cutoff
    group_var <- paste0(marker, "_group")
    dfs_marker_groups[[group_var]] <- ifelse(
      dfs_marker_groups[[density_col]] >= cutpoint, 
      "High", "Low"
    )
    dfs_marker_groups[[group_var]] <- factor(
      dfs_marker_groups[[group_var]], 
      levels = c("Low", "High")
    )
    
    print(paste(marker, "optimal DFS cutpoint:", round(cutpoint, 2)))
    
  }, error = function(e) {
    print(paste("Error computing DFS optimal cutpoint for", marker, ":", e$message))
    
    # fall back to the median on error
    cutpoint <- median(dfs_analysis_data[[density_col]], na.rm = TRUE)
    dfs_cutpoints[[marker]] <- cutpoint
    
    # split at the median
    group_var <- paste0(marker, "_group")
    dfs_marker_groups[[group_var]] <- ifelse(
      dfs_marker_groups[[density_col]] >= cutpoint, 
      "High", "Low"
    )
    dfs_marker_groups[[group_var]] <- factor(
      dfs_marker_groups[[group_var]], 
      levels = c("Low", "High")
    )
    
    print(paste(marker, "using median as cutpoint:", round(cutpoint, 2), "(due to error)"))
  })
}

# --- 5. Create the survival analysis function ---
# DFS survival analysis function

# OS survival analysis function

# --- 6. Test individual markers ---
print("=== Test a single marker ===")
test_marker <- "NeuroD1"
print(paste("Testing", test_marker))

# Check data
print("Check the first rows of the DFS data:")
print(head(dfs_marker_groups[, c("dfs_months", "dfs_state", paste0(test_marker, "_group"))]))

print("Check the first rows of the OS data:")
print(head(os_marker_groups[, c("os_months", "OS_event", paste0(test_marker, "_group"))]))

# Test DFS
tryCatch({
  test_dfs_plot <- create_dfs_survival_plot(test_marker)
  print("DFS test passed!")
  print(test_dfs_plot)
}, error = function(e) {
  print(paste("DFS test failed:", e$message))
  print("Detailed error:")
  print(e)
})

# Test OS
tryCatch({
  test_os_plot <- create_os_survival_plot(test_marker)
  print("OS test passed!")
  print(test_os_plot)
}, error = function(e) {
  print(paste("OS test failed:", e$message))
  print("Detailed error:")
  print(e)
})

# --- 7. Create OS survival curves for each marker ---
print("=== Creating OS survival curves ===")
os_survival_plots <- list()

for(i in 1:length(markers)) {
  marker <- markers[i]
  print(paste("Processing", marker, "OS analysis..."))
  
  tryCatch({
    os_survival_plots[[marker]] <- create_os_survival_plot(marker)
    print(paste(marker, "OS analysis complete"))
  }, error = function(e) {
    print(paste("Error processing", marker, ":", e$message))
  })
}

# Show the OS survival curves
for(marker in names(os_survival_plots)) {
  print(os_survival_plots[[marker]])
}

# --- 8. Create DFS survival curves for each marker ---
print("=== Creating DFS survival curves ===")
dfs_survival_plots <- list()

for(i in 1:length(markers)) {
  marker <- markers[i]
  print(paste("Processing", marker, "DFS analysis..."))
  
  tryCatch({
    dfs_survival_plots[[marker]] <- create_dfs_survival_plot(marker)
    print(paste(marker, "DFS analysis complete"))
  }, error = function(e) {
    print(paste("Error processing", marker, ":", e$message))
  })
}

# Show the DFS survival curves
for(marker in names(dfs_survival_plots)) {
  print(dfs_survival_plots[[marker]])
}

# --- 9. Build the summary statistics table ---
print("=== Build summary statistics table ===")

# Summary of OS analysis results
os_results <- data.frame(
  Marker = character(),
  Cutpoint = numeric(),
  HR = numeric(),
  CI_lower = numeric(),
  CI_upper = numeric(),
  P_value = numeric(),
  stringsAsFactors = FALSE
)

for(marker in markers) {
  group_var <- paste0(marker, "_group")
  
  tryCatch({
    # use a direct vector approach instead of a formula
    complete_data <- os_marker_groups[!is.na(os_marker_groups$os_months) & 
                                        !is.na(os_marker_groups$OS_event) & 
                                        !is.na(os_marker_groups[[group_var]]), ]
    
    surv_obj <- Surv(complete_data$os_months, complete_data$OS_event)
    group_vec <- complete_data[[group_var]]
    
    cox <- coxph(surv_obj ~ group_vec)
    log_rank <- survdiff(surv_obj ~ group_vec)
    
    if(length(coef(cox)) > 0) {
      hr <- exp(coef(cox))
      ci <- exp(confint(cox))
      p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
      
      os_results <- rbind(os_results, data.frame(
        Marker = marker,
        Cutpoint = round(os_cutpoints[[marker]], 3),
        HR = round(hr, 3),
        CI_lower = round(ci[1], 3),
        CI_upper = round(ci[2], 3),
        P_value = round(p_value, 4)
      ))
    }
  }, error = function(e) {
    print(paste("Error computing OS statistics for", marker, ":", e$message))
  })
}

print("=== Summary of OS analysis results ===")
print(os_results)

# Summary of DFS analysis results
dfs_results <- data.frame(
  Marker = character(),
  Cutpoint = numeric(),
  HR = numeric(),
  CI_lower = numeric(),
  CI_upper = numeric(),
  P_value = numeric(),
  stringsAsFactors = FALSE
)

for(marker in markers) {
  group_var <- paste0(marker, "_group")
  
  tryCatch({
    # use a direct vector approach instead of a formula
    complete_data <- dfs_marker_groups[!is.na(dfs_marker_groups$dfs_months) & 
                                         !is.na(dfs_marker_groups$dfs_state) & 
                                         !is.na(dfs_marker_groups[[group_var]]), ]
    
    surv_obj <- Surv(complete_data$dfs_months, complete_data$dfs_state)
    group_vec <- complete_data[[group_var]]
    
    cox <- coxph(surv_obj ~ group_vec)
    log_rank <- survdiff(surv_obj ~ group_vec)
    
    if(length(coef(cox)) > 0) {
      hr <- exp(coef(cox))
      ci <- exp(confint(cox))
      p_value <- 1 - pchisq(log_rank$chisq, df = length(log_rank$n) - 1)
      
      dfs_results <- rbind(dfs_results, data.frame(
        Marker = marker,
        Cutpoint = round(dfs_cutpoints[[marker]], 3),
        HR = round(hr, 3),
        CI_lower = round(ci[1], 3),
        CI_upper = round(ci[2], 3),
        P_value = round(p_value, 4)
      ))
    }
  }, error = function(e) {
    print(paste("Error computing DFS statistics for", marker, ":", e$message))
  })
}

print("=== Summary of DFS analysis results ===")
print(dfs_results)

# --- 10. Inspect sample distribution per group ---
print("=== Sample distribution by high/low density group for each marker in OS analysis ===")
for(marker in markers) {
  group_var <- paste0(marker, "_group")
  cat("\n", marker, ":\n")
  print(table(os_marker_groups[[group_var]]))
}

print("\n=== Sample distribution by high/low density group for each marker in DFS analysis ===")
for(marker in markers) {
  group_var <- paste0(marker, "_group")
  cat("\n", marker, ":\n")
  print(table(dfs_marker_groups[[group_var]]))
}

# --- 11. Save results ---
# Save the OS and DFS result tables
write.csv(os_results, "OS_optimal_cutpoint_results.csv", row.names = FALSE)
write.csv(dfs_results, "DFS_optimal_cutpoint_results.csv", row.names = FALSE)

# Save all survival curves as PDF
pdf("OS_survival_curves_optimal_cutpoint.pdf", width = 10, height = 8)
for(marker in names(os_survival_plots)) {
  print(os_survival_plots[[marker]])
}
dev.off()

pdf("DFS_survival_curves_optimal_cutpoint.pdf", width = 10, height = 8)
for(marker in names(dfs_survival_plots)) {
  print(dfs_survival_plots[[marker]])
}
dev.off()

# Save cutoff values
cutpoints_df <- data.frame(
  Marker = markers,
  OS_cutpoint = sapply(markers, function(m) os_cutpoints[[m]]),
  DFS_cutpoint = sapply(markers, function(m) dfs_cutpoints[[m]])
)
write.csv(cutpoints_df, "optimal_cutpoints.csv", row.names = FALSE)

# Print an analysis-complete message
print("=== Survival analysis based on the optimal cutoff complete ===")