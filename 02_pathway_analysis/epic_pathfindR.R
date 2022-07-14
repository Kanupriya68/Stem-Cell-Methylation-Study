library(tidyverse)
library(RColorBrewer)
library(pathfindR)
data_dir <- file.path("data", "RE_EPIC_DataSend_20220530")
champ_result_dir <- file.path(data_dir, "ChAMP_results")
champ_dmp_file <- file.path(champ_result_dir, "champ_dmp.Rdata")
load(champ_dmp_file)
pathfindr_dir <- file.path(data_dir, "pathfindR_results")
if (!dir.exists(pathfindr_dir)) {
  dir.create(pathfindr_dir)
}
# "GO-All", "KEGG"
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
    if (!dir.exists(output_dir)) {
      pathfindR_result <-
        run_pathfindR(
          output_dir = output_dir,
          input = pathfindr_df,
          gene_sets = gene_set,
          plot_enrichment_chart = F,
          visualize_enriched_terms = F
        )
      saveRDS(pathfindR_result, file = file.path(data_dir, paste0(c, "_", gene_set, ".rds")))
    }
  }
}
