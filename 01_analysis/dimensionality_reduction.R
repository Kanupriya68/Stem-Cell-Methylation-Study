# Script for running dimensionality reduction on the ChAMP data,
# including PCA and UMAP.

library(tidyverse)
library(viridis)
library(ChAMP)
library(readxl)
library(ggpubr)
library(factoextra)
library(umap)


source(here::here("src", "globals.R"))

# Perform principal component analysis
champ_norm <- readRDS(file.path(data_dir, "champ_norm.rds"))
sample_df <- readRDS(file.path(data_dir, "sample_df.rds"))
pca_res <- prcomp(champ_norm %>% t(), scale=T, center=T)

pca_df <- pca_res$x %>%
  as.data.frame() %>%
  rownames_to_column(var="Sample_Name") %>%
  left_join(champ_load$pd)

var_percent <- get_eigenvalue(pca_res) %>% pull(variance.percent) %>% round(digits = 2)

# Plot the PCA for the samples - generally quite low proportion of explained variance
# Plot by diff process and cell line
pca_samples <- pca_df %>%
  ggplot(aes(x = PC1, y = PC2)) +
  geom_point(aes(colour = diff_process, shape=cell_line), size=2) +
  theme_classic() +
  xlab(paste0("PC1 (", var_percent[1], "%)")) +
  ylab(paste0("PC2 (", var_percent[2], "%)")) +
  # scale_colour_viridis("Day",
  # option = "plasma", end=0.9) +
  scale_colour_brewer("Diff process", type="qual", palette=2) +
  scale_shape_discrete("Cell line")

pdf(file.path(figure_dir, "epic_cira_pca_cell_line.pdf"), 8, 5)
print(pca_samples)
dev.off()
# Plot by day and diff process
pca_samples <- pca_df %>%
  ggplot(aes(x = PC1, y = PC2)) +
  geom_point(aes(colour = day, shape=diff_process), size=2) +
  theme_classic() +
  xlab(paste0("PC1 (", var_percent[1], "%)")) +
  ylab(paste0("PC2 (", var_percent[2], "%)")) +
  scale_colour_viridis("Day") +
  # option = "plasma", end=0.9) +
  # scale_colour_brewer("Diff process", type="qual", palette=2) +
  scale_shape_discrete("Diff process")


pdf(file.path(figure_dir, "epic_cira_pca_day.pdf"), 8, 5)
print(pca_samples)
dev.off()

# Same thing, but a UMAP
umap_df <- champ_norm %>% t() %>% as.data.frame() %>%
  rownames_to_column("Sample_Name") %>%
  left_join(champ_load$pd) %>% head()
matrix_df <- champ_norm
select(sample_reference,
       sample_name,
       gene_name,
       normalised_geometric_mean) %>%
  distinct() %>%
  pivot_wider(
    id_cols = c(sample_reference, sample_name),
    names_from = gene_name,
    values_from = normalised_geometric_mean
  ) %>%
  ungroup() %>%
  mutate_all( ~ replace(., is.na(.), 0)) %>%
  mutate(
    sample_name = ifelse(sample_name == "0", sample_reference, sample_name),
    `NA` = NA
  ) %>%
  select(-`NA`) %>% unnest() %>%
  drop_na()
pluri_map_df <- run_umap(pluri_df, housekeeping_genes = housekeeping_genes)
pluri_map_df %>% ggplot(aes(x=UMAP1, y=UMAP2, colour=cell_line)) +
  geom_point() +
  scale_colour_brewer("Cell line", type="qual", palette=2) +
  theme_classic()
