library(tidyverse)
library(RColorBrewer)
library(pathfindR)
library(viridis)

data_dir <- file.path("data")
champ_result_dir <- file.path(data_dir, "ChAMP_output")
champ_dmp_file <- file.path(champ_result_dir, "champ_dmp.rds")
all_dmp <- readRDS(champ_dmp_file)
pathfindr_dir <- file.path(data_dir, "pathfindR_results")
if (!dir.exists(pathfindr_dir)) {
  dir.create(pathfindr_dir)
}
# "GO-All", "KEGG"
combined_path_df <- NULL
for (gene_set in c("Reactome", "GO-BP", "cell_markers")) {
  for (c in all_dmp %>% distinct(comparison) %>% pull()) {
    pathfindr_df <- all_dmp %>%
      filter(comparison == c, !is.null(gene)) %>%
      select(gene,
             logFC,
             adj.P.Val) %>%
      as.data.frame()
    output_dir <-
      file.path(pathfindr_dir, paste(c, gene_set, sep = "_"))
    rds_out_file <- file.path(data_dir, paste0(c, "_", gene_set, ".rds"))
    if (!file.exists(rds_out_file)) {
      if(dir.exists(output_dir)){
        unlink(output_dir, recursive = T)
      }
      pathfindR_result <-
        run_pathfindR(
          output_dir = output_dir,
          input = pathfindr_df,
          gene_sets = gene_set,
          plot_enrichment_chart = F,
          visualize_enriched_terms = F
        )
      saveRDS(pathfindR_result, file = rds_out_file)
    }else{
      pathfindR_result <- readRDS(file=rds_out_file)
    }
    res <- pathfindR_result %>%
      mutate(gene_set=gene_set,
             comparison=c)
    if(is.null(combined_path_df)){
      combined_path_df <- res
    }else{
      combined_path_df <- combined_path_df %>%
        bind_rows(res)
    }
  }
}

selected_pathways <- combined_path_df %>%
  filter(gene_set == "cell_markers") %>%
  distinct(Term_Description) %>%
  ungroup() %>%
  mutate(n=row_number() %% 3)

plot_pathway_heatmap <- function(df){
  return(df %>%
           ggplot() +
    geom_tile(aes(x=Term_Description, y=comparison, fill=Fold_Enrichment)) +
    theme_classic() + coord_flip() +
    scale_x_discrete("Pathway") +
    scale_y_discrete("Comparison", guide = guide_axis(angle=45)) +
    scale_fill_viridis("Fold enrichment"))
}
combined_path_df %>% filter(gene_set == "cell_markers") %>%
  right_join(selected_pathways %>% filter(n == 0)) %>%
  plot_pathway_heatmap()-> p1

combined_path_df %>% filter(gene_set == "cell_markers") %>%
  right_join(selected_pathways %>% filter(n == 1)) %>%
  plot_pathway_heatmap()-> p2

combined_path_df %>% filter(gene_set == "cell_markers") %>%
  right_join(selected_pathways %>% filter(n == 2)) %>%
  plot_pathway_heatmap()-> p3

pdf(file.path(fig_dir, "heatmap_pathways_cell_markers.pdf"), 8, 6)
print(p1)
print(p2)
print(p3)
dev.off()
