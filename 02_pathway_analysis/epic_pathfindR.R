library(tidyverse)
library(RColorBrewer)
library(pathfindR)
library(DESeq2)
library(tidyverse)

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
    }else{
      pathfindR_result_file <- readRDS(file.path(data_dir, "CL01_to_L01_Reactome.rds"))}
  }
}

genes_pathfinder <- pathfindR_result_file %>%
  pivot_longer(cols = c(Up_regulated, Down_regulated), names_to = "regulation", values_to = "genes") %>%
  mutate(genes = str_split(genes, ", ")) %>%
  unnest(cols = genes) %>%
  filter(genes != "", !is.na(genes), !is.null(genes)) %>%
  group_by(ID) %>%
  mutate(matched_size = n()) %>%
  ungroup()
write.csv(genes_pathfinder, file=file.path(data_dir, "pathfinder_genes.csv"))

#TODO : Takes DEseq input
if (!file.exists(pathfindR_epicgenes_rds)) {
  genes_pathfinder <- run_pathfindR(significant_degs_df %>%
                                 filter(comparison != "virus") %>%
                                 select(hgnc_symbol, log2FoldChange, padj) %>%
                                 filter(!is.na(padj), !is.na(log2FoldChange)) %>%
                                 dplyr::rename(
                                   Gene.symbol = hgnc_symbol,
                                   logFC = log2FoldChange,
                                   adj.P.val = padj
                                 ) %>% data.frame(),
                               gene_sets = "Reactome",
                               output_dir = pathfindR_output_plasmid,
                               plot_enrichment_chart = FALSE,
                               visualize_enriched_terms = FALSE,
                               n_processes = 2,
                               min_gset_size = 10,
  )
  saveRDS(object = res_plasmid, file = pathfindR_plasmid_rds)
} else {
  res_plasmid <- readRDS(pathfindR_plasmid_rds)
}
