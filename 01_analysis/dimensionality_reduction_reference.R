library(tidyverse)
library(viridis)
library(ChAMP)
library(readxl)
library(ggpubr)
library(factoextra)
library(umap)


source(here::here("src", "globals.R"))

# Perform principal component analysis
champ_norm <- readRDS(file.path(data_dir, "champ_norm_reference.rds"))
sample_df <- readRDS(file.path(data_dir, "sample_df_reference.rds"))

# Perform principal component analysis

pca_res <- prcomp(champ_norm %>% t(), scale =T, center = T)
pca_df <- pca_res$x %>%
  as.data.frame() %>%
  rownames_to_column(var="Sample_Name") %>%
  left_join(sample_df)

var_percent <- get_eigenvalue(pca_res) %>% pull(variance.percent) %>%
  round(digits = 2)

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

pdf(file.path(fig_dir, "epic_cira_pca_cell_line_reference.pdf"), 8, 5)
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


pdf(file.path(fig_dir, "epic_cira_pca_day_reference.pdf"), 8, 5)
print(pca_samples)
dev.off()



# Same thing, but a UMAP
m <-
  as.matrix(pca_df %>% select(
    -c(
      Sample_Well,
      Sample_Plate,
      Sample_Group,
      Pool_ID,
      Slide,
      Array,
      sample_reference,
      run,
      day,
      cell_line,
      diff_process,
      Sample_Name,
      Sample_ID
    )
  ))
rownames(m) <- pca_df$Sample_Name
u <- umap(m)
u_layout <-
  u$layout %>% data.frame() %>% rownames_to_column("sample_name_unique")
names(u_layout) <- c("Sample_Name", "UMAP1", "UMAP2")
u_df <- u_layout %>% left_join(sample_df)
u_df %>% ggplot(aes(x=UMAP1, y=UMAP2, colour=cell_line)) +
  geom_point() +
  scale_colour_brewer("Cell line", type="qual", palette=2) +
  theme_void() +
  theme(panel.border = element_rect(fill=NA,color="black", size=0.5,
                                    linetype="solid"),
        plot.margin=margin(t = 1, r = 1, b = 1, l = 1, unit="cm"),
        aspect.ratio=1.0) -> p_cell_line

u_df %>% ggplot(aes(x=UMAP1, y=UMAP2, colour=diff_process)) +
  geom_point() +
  scale_colour_brewer("Diff process", type="qual", palette=3) +
  theme_void() +
  theme(panel.border = element_rect(fill=NA,color="black", size=0.5,
                                    linetype="solid"),
        plot.margin=margin(t = 1, r = 1, b = 1, l = 1, unit="cm"),
        aspect.ratio=1.0) -> p_diff_process

u_df %>% ggplot(aes(x=UMAP1, y=UMAP2, colour=day)) +
  geom_point() +
  scale_colour_viridis("Day", option="plasma") +
  theme_void() +
  theme(panel.border = element_rect(fill=NA,color="black", size=0.5,
                                    linetype="solid"),
        plot.margin=margin(t = 1, r = 1, b = 1, l = 1, unit="cm"),
        aspect.ratio=1.0) -> p_day

pdf(file.path(fig_dir, "epic_umaps_reference.pdf"), 10, 8)
ggarrange(p_cell_line, p_diff_process, p_day, labels=c("a) Cell line", "b) Diff process", "c) Day"),
          hjust=0,
          align="hv")
dev.off()




# Perform principal component analysis
dmr_probes <- read_csv(file.path(data_dir, "reference", "dmr_probes.csv"))
pca_mat <- champ_norm[row.names(champ_norm) %in% (dmr_probes %>% filter(value == "RDMR") %>% pull(IlmnID)),]
pca_res <- prcomp(pca_mat %>% t(), scale =T, center = T)
pca_df <- pca_res$x %>%
  as.data.frame() %>%
  rownames_to_column(var="Sample_Name") %>%
  left_join(sample_df)

var_percent <- get_eigenvalue(pca_res) %>% pull(variance.percent) %>%
  round(digits = 2)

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

pdf(file.path(fig_dir, "epic_cira_pca_cell_line_reference_rdmr.pdf"), 8, 5)
print(pca_samples)
dev.off()
# Plot by day and diff process
pca_samples <- pca_df %>%
  ggplot(aes(x = PC1, y = PC2)) +
  geom_point(aes(colour = diff_process, shape=cell_line), size=2) +
  theme_classic() +
  xlab(paste0("PC1 (", var_percent[1], "%)")) +
  ylab(paste0("PC2 (", var_percent[2], "%)")) +
  # scale_colour_viridis("Day") +
  # option = "plasma", end=0.9) +
  scale_colour_brewer("Diff process", type="qual", palette=2) +
  scale_shape_discrete("Cell line")


pdf(file.path(fig_dir, "epic_cira_pca_day_rdmr.pdf"), 8, 5)
print(pca_samples)
dev.off()



# Same thing, but a UMAP
m <-
  as.matrix(pca_df %>% select(
    -c(
      Sample_Well,
      Sample_Plate,
      Sample_Group,
      Pool_ID,
      Slide,
      Array,
      sample_reference,
      run,
      day,
      cell_line,
      diff_process,
      Sample_Name,
      Sample_ID
    )
  ))
rownames(m) <- pca_df$Sample_Name
u <- umap(m)
u_layout <-
  u$layout %>% data.frame() %>% rownames_to_column("sample_name_unique")
names(u_layout) <- c("Sample_Name", "UMAP1", "UMAP2")
u_df <- u_layout %>% left_join(sample_df)
u_df %>% ggplot(aes(x=UMAP1, y=UMAP2, colour=cell_line)) +
  geom_point() +
  scale_colour_brewer("Cell line", type="qual", palette=2) +
  theme_void() +
  theme(panel.border = element_rect(fill=NA,color="black", size=0.5,
                                    linetype="solid"),
        plot.margin=margin(t = 1, r = 1, b = 1, l = 1, unit="cm"),
        aspect.ratio=1.0) -> p_cell_line

u_df %>% ggplot(aes(x=UMAP1, y=UMAP2, colour=diff_process)) +
  geom_point() +
  scale_colour_brewer("Diff process", type="qual", palette=3) +
  theme_void() +
  theme(panel.border = element_rect(fill=NA,color="black", size=0.5,
                                    linetype="solid"),
        plot.margin=margin(t = 1, r = 1, b = 1, l = 1, unit="cm"),
        aspect.ratio=1.0) -> p_diff_process

u_df %>% ggplot(aes(x=UMAP1, y=UMAP2, colour=day)) +
  geom_point() +
  scale_colour_viridis("Day", option="plasma") +
  theme_void() +
  theme(panel.border = element_rect(fill=NA,color="black", size=0.5,
                                    linetype="solid"),
        plot.margin=margin(t = 1, r = 1, b = 1, l = 1, unit="cm"),
        aspect.ratio=1.0) -> p_day

pdf(file.path(fig_dir, "epic_umaps_rdmr_reference.pdf"), 10, 8)
ggarrange(p_cell_line, p_diff_process, p_day, labels=c("a) Cell line", "b) Diff process", "c) Day"),
          hjust=0,
          align="hv")
dev.off()



########
## Repeat the analysis, but use the Phantom5 probes


# Perform principal component analysis
phantom5_probes <- read_csv(file.path(data_dir, "reference", "phantom5_enhancer_probes.csv"))
pca_mat <- champ_norm[row.names(champ_norm) %in% (phantom5_probes %>% pull(IlmnID)),]
pca_res <- prcomp(pca_mat %>% t(), scale =T, center = T)
pca_df <- pca_res$x %>%
  as.data.frame() %>%
  rownames_to_column(var="Sample_Name") %>%
  left_join(sample_df)

var_percent <- get_eigenvalue(pca_res) %>% pull(variance.percent) %>%
  round(digits = 2)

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

pdf(file.path(fig_dir, "epic_cira_pca_cell_line_phantom5_reference.pdf"), 8, 5)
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


pdf(file.path(fig_dir, "epic_cira_pca_day_phantom5_reference.pdf"), 8, 5)
print(pca_samples)
dev.off()



# Same thing, but a UMAP
m <-
  as.matrix(pca_df %>% select(
    -c(
      Sample_Well,
      Sample_Plate,
      Sample_Group,
      Pool_ID,
      Slide,
      Array,
      sample_reference,
      run,
      day,
      cell_line,
      diff_process,
      Sample_Name,
      Sample_ID
    )
  ))
rownames(m) <- pca_df$Sample_Name
u <- umap(m)
u_layout <-
  u$layout %>% data.frame() %>% rownames_to_column("sample_name_unique")
names(u_layout) <- c("Sample_Name", "UMAP1", "UMAP2")
u_df <- u_layout %>% left_join(sample_df)
u_df %>% ggplot(aes(x=UMAP1, y=UMAP2, colour=cell_line)) +ci
  geom_point() +
  scale_colour_brewer("Cell line", type="qual", palette=2) +
  theme_void() +
  theme(panel.border = element_rect(fill=NA,color="black", size=0.5,
                                    linetype="solid"),
        plot.margin=margin(t = 1, r = 1, b = 1, l = 1, unit="cm"),
        aspect.ratio=1.0) -> p_cell_line

u_df %>% ggplot(aes(x=UMAP1, y=UMAP2, colour=diff_process)) +
  geom_point() +
  scale_colour_brewer("Diff process", type="qual", palette=3) +
  theme_void() +
  theme(panel.border = element_rect(fill=NA,color="black", size=0.5,
                                    linetype="solid"),
        plot.margin=margin(t = 1, r = 1, b = 1, l = 1, unit="cm"),
        aspect.ratio=1.0) -> p_diff_process

u_df %>% ggplot(aes(x=UMAP1, y=UMAP2, colour=day)) +
  geom_point() +
  scale_colour_viridis("Day", option="plasma") +
  theme_void() +
  theme(panel.border = element_rect(fill=NA,color="black", size=0.5,
                                    linetype="solid"),
        plot.margin=margin(t = 1, r = 1, b = 1, l = 1, unit="cm"),
        aspect.ratio=1.0) -> p_day

pdf(file.path(fig_dir, "epic_umaps_phantom5_reference.pdf"), 10, 8)
ggarrange(p_cell_line, p_diff_process, p_day, labels=c("a) Cell line", "b) Diff process", "c) Day"),
          hjust=0,
          align="hv")
dev.off()

