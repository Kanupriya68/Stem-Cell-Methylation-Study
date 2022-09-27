# Compares between repeat samples to ensure reproduceability

library(tidyverse)
library(viridis)
library(ChAMP)
library(readxl)
library(ggpubr)
library(factoextra)
library(umap)
library(GGally)
library(ggdendro)


source(here::here("src", "globals.R"))

# Perform principal component analysis
champ_norm <- readRDS(file.path(data_dir, "champ_norm.rds"))
sample_df <- readRDS(file.path(data_dir, "sample_df.rds"))

# Find duplicated samples
repeated_samples <- sample_df %>% group_by(sample_reference) %>%
  mutate(total_samples = n()) %>%
  ungroup() %>%
  filter(total_samples == 2) %>%
  pull(Sample_Name)

filtered_champ_norm <- champ_norm %>% select(repeated_samples)
# p <- ggpairs(filtered_champ_norm, aes(alpha = 0.1)) + theme_classic()
# p

ggcorr(champ_norm)


# Hierarchical clustering

dist_mat <- dist(filtered_champ_norm %>% t(), method = 'euclidean')
ggdendrogram(hclust(dist_mat), rotate=T)
## Hierarchical clustering on all samples
# takes some time
dist_mat <- dist(champ_norm %>% t(), method = 'euclidean')

hclust_avg <- hclust(dist_mat)

dd.row <- as.dendrogram(hclust_avg)
ddata_x <- dendro_data(dd.row)

p2 <- ggplot(segment(ddata_x)) +
  geom_segment(aes(x=x, y=y, xend=xend, yend=yend))
p2
labs <- label(ddata_x) %>%
  rename(label="sample_reference") %>%
  left_join(sample_df) %>%
  mutate(sample_id = paste0(cell_line," ", diff_process, " run", run, " D", day))

p2 + geom_text(data=labs,
               aes(label=sample_id, x=x, y=0, colour=cell_line), size=1) +
  theme_void() +
  coord_flip()
