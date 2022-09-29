library(tidyverse)
library(RColorBrewer)
library(pathfindR)
library(viridis)

source(here::here("src", "globals.R"))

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
all_gene_sets <- c("Reactome", "GO-BP", "cell_markers")
for (gene_set in all_gene_sets) {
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
          visualize_enriched_terms = F,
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


plot_pathway_heatmap_multipage <-
  function(g_set,
           output_pdf_file,
           number_per_page = 30) {
    gene_set_df <- combined_path_df %>%
      filter(gene_set == g_set)
    total_pathways <-
      gene_set_df %>% distinct(Term_Description) %>% pull() %>%
      length()
    number_of_pages <- ceiling(total_pathways / number_per_page)
    number_of_comparisons <- gene_set_df %>% distinct(comparison) %>% pull() %>% length()
    selected_pathways <- gene_set_df %>%
      group_by(Term_Description) %>%
      mutate(mean_fe = sum(Fold_Enrichment)/number_of_comparisons) %>%
      ungroup() %>%
      arrange(desc(Fold_Enrichment)) %>%
      distinct(Term_Description) %>%
      mutate(n = (row_number() %% number_of_pages) + 1)
    plot_min <- 0
    plot_max <- max(gene_set_df$Fold_Enrichment)
    plot_pathway_heatmap <- function(df, page_number) {
      return(
        df %>%
          filter(n == page_number) %>%
          mutate(Term_Description=str_trunc(Term_Description, width=60, side="right")) %>%
          ggplot() +
          geom_tile(
            aes(x = Term_Description, y = comparison, fill = Fold_Enrichment)
          ) +
          theme_classic() + coord_flip() +
          scale_x_discrete("Pathway") +
          scale_y_discrete("Comparison", guide = guide_axis(angle = 45)) +
          scale_fill_viridis("Fold enrichment", limits=c(plot_min, plot_max), option = "magma")
      )
    }
    myplots <-
      lapply(
        seq(number_of_pages),
        plot_pathway_heatmap,
        df = gene_set_df %>%
          right_join(selected_pathways)
      )
    pdf(output_pdf_file, 8, 6)
    lapply(myplots, print)
    dev.off()
  }

for(gene_set in all_gene_sets){
  plot_pathway_heatmap_multipage(
    g_set = gene_set,
    output_pdf_file = file.path(fig_dir, paste0("heatmap_pathways_", gene_set, ".pdf")),
    number_per_page = 30
  )
}
