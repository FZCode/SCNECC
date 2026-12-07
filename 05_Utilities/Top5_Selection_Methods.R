# ============================================================
# Comparison of filtering methods for the top 5 communication pairs
# ============================================================
# This script shows 4 different top-5 selection strategies; choose as needed

library(dplyr)

# Assume the all_niche_comm data frame already exists
# Columns: niche, niche_name, sender, receiver, pair_name, comm_score

# ============================================================
# Method A: filter by mean communication score (recommended - most robust)
# ============================================================
# Logic: average communication score of each ligand-receptor pair across all niches
# Advantage: unaffected by extreme values in a single niche, reflects overall strength
# Use when: you want "consistently strong" communication pairs

top5_by_mean <- all_niche_comm %>%
  filter(sender == "Mac", receiver == "Tumor") %>%  # Mac→Tumor as an example
  group_by(pair_name, ligand, receptor) %>%
  summarise(
    mean_comm_score = mean(comm_score),           # mean score
    n_niches = n(),                                # number of niches it appears in
    total_comm_score = sum(comm_score),            # total score
    max_comm_score = max(comm_score),              # maximum score
    .groups = "drop"
  ) %>%
  arrange(desc(mean_comm_score)) %>%
  slice_head(n = 5)

# ============================================================
# Method B: filter by total communication score
# ============================================================
# Logic: sum the total score of each ligand-receptor pair across all niches
# Advantage: emphasises overall contribution
# Drawback: may favour ligand-receptor pairs that occur often
# Use when: you want communication pairs with a "large overall contribution"

top5_by_sum <- all_niche_comm %>%
  filter(sender == "Mac", receiver == "Tumor") %>%
  group_by(pair_name, ligand, receptor) %>%
  summarise(
    total_comm_score = sum(comm_score),
    mean_comm_score = mean(comm_score),
    n_niches = n(),
    .groups = "drop"
  ) %>%
  arrange(desc(total_comm_score)) %>%
  slice_head(n = 5)

# ============================================================
# Method C: filter by maximum communication score
# ============================================================
# Logic: take the maximum of each ligand-receptor pair across niches
# Advantage: finds the "strongest peak" communication
# Drawback: may be strong in only 1 niche and weak in the others
# Use when: you want communication pairs that are "extremely strong in one particular niche"

top5_by_max <- all_niche_comm %>%
  filter(sender == "Mac", receiver == "Tumor") %>%
  group_by(pair_name, ligand, receptor) %>%
  summarise(
    max_comm_score = max(comm_score),
    max_niche = niche_name[which.max(comm_score)],  # which niche is strongest
    mean_comm_score = mean(comm_score),
    n_niches = n(),
    .groups = "drop"
  ) %>%
  arrange(desc(max_comm_score)) %>%
  slice_head(n = 5)

# ============================================================
# Method D: weighted score (breadth x strength) - most comprehensive
# ============================================================
# Logic: weigh both how many niches it appears in and the average strength
# Formula: weighted_score = mean_comm_score * sqrt(n_niches / total_niches)
# Advantage: balances "prevalence" and "strength"
# Use when: you want communication pairs that are both "broad and strong"

total_niches <- length(unique(all_niche_comm$niche))

top5_by_weighted <- all_niche_comm %>%
  filter(sender == "Mac", receiver == "Tumor") %>%
  group_by(pair_name, ligand, receptor) %>%
  summarise(
    mean_comm_score = mean(comm_score),
    n_niches = n(),
    prevalence_ratio = n_niches / total_niches,   # prevalence
    .groups = "drop"
  ) %>%
  mutate(
    # weighted score: mean intensity × sqrt(occurrence rate)
    weighted_score = mean_comm_score * sqrt(prevalence_ratio)
  ) %>%
  arrange(desc(weighted_score)) %>%
  slice_head(n = 5)

# ============================================================
# Compare the results of the four methods
# ============================================================

print("Method A - by mean score:")
print(top5_by_mean)

print("\nMethod B - by total score:")
print(top5_by_sum)

print("\nMethod C - by maximum score:")
print(top5_by_max)

print("\nMethod D - by weighted score:")
print(top5_by_weighted)

# ============================================================
# Recommended method (depending on the study aim)
# ============================================================

# [Recommended] Method A: to find the "strong overall" communication
# Code example (replaces the existing top 5 filtering logic)

top5_mac_to_tumor_global <- all_niche_comm %>%
  filter(sender == "Mac", receiver == "Tumor") %>%
  group_by(pair_name, ligand, receptor) %>%
  summarise(
    mean_comm_score = mean(comm_score),
    n_niches = n(),
    .groups = "drop"
  ) %>%
  arrange(desc(mean_comm_score)) %>%
  slice_head(n = 5) %>%
  # Map the results back to the data of all niches
  inner_join(
    all_niche_comm %>% filter(sender == "Mac", receiver == "Tumor"),
    by = c("pair_name", "ligand", "receptor")
  )

# ============================================================
# Diagnosis: check why a niche has fewer than 5 communication pairs
# ============================================================

# Count ligand-receptor pairs per niche and communication direction
niche_comm_counts <- all_niche_comm %>%
  group_by(niche, niche_name, sender, receiver) %>%
  summarise(n_pairs = n(), .groups = "drop") %>%
  pivot_wider(
    names_from = c(sender, receiver),
    values_from = n_pairs,
    values_fill = 0,
    names_sep = " -> "
  )

print("\nNumber of communication pairs per niche:")
print(niche_comm_counts)

# Check which cell types are missing from each niche
niche_celltype_summary <- meta %>%
  group_by(niche, celltype) %>%
  summarise(n_cells = n(), .groups = "drop") %>%
  pivot_wider(
    names_from = celltype,
    values_from = n_cells,
    values_fill = 0
  )

print("\nCell-type distribution per niche:")
print(niche_celltype_summary)
