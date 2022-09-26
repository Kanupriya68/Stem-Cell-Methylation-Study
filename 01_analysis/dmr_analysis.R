
library(tidyverse)
library(viridis)
library(ChAMP)
library(readxl)
library(ggpubr)
library(ggplot2)
library(factoextra)
library(umap)
library(doParallel)


source(here::here("src", "globals.R"))

if (!file.exists(champ_result_file)) {
  champ_load <- champ.load(directory = champ_dir, arraytype = "EPIC")
  saveRDS(champ_load, champ_result_file)
} else{
  champ_load <- readRDS(champ_result_file)
}

reference_df <- read_excel(file.path(data_dir, "samples_for_DNA_methylation_21MAR2022.xlsx")) %>%
  rename(`Description 1`="sample_name",
         `Sample_ID`="sample_reference") %>%
  select(sample_name, sample_reference) %>%
  mutate(
    sample_reference = str_extract(sample_reference, regex("SCED[0-9]+")),
    run = parse_number(str_extract(sample_name, regex("Run [0-9]*"))),
    day=parse_number(str_extract(sample_name, regex("D[0-9]"))),
    cell_line = case_when(
      str_detect(tolower(sample_name), "rcib10") ~ "RCiB10",
      str_detect(tolower(sample_name), "qh01") ~ "QH01",
      str_detect(tolower(sample_name), "cl01") ~ "CL01",
      str_detect(tolower(sample_name), "l01") ~ "L01",
      str_detect(tolower(sample_name), "h20") ~ "Water blank",
      str_detect(tolower(sample_name), "water") ~ "Water blank"
    ),
    diff_process = case_when(
      str_detect(tolower(sample_name), "endo") ~ "Endo",
      str_detect(tolower(sample_name), "meso") ~ "Meso",
      str_detect(tolower(sample_name), "ecto") ~ "Ecto",
      TRUE ~ "Pluri"
    )
  ) %>% distinct()

champ_load$pd <- champ_load$pd %>%
  mutate(sample_reference = str_extract(Sample_Name, regex("SCED[0-9]+"))) %>%
  left_join(reference_df %>% select(sample_reference, run, day, cell_line, diff_process))

champ_norm_cell_line <- champ_load$pd %>%
  filter(cell_line == "QH01" | cell_line == "RCiB10")%>%
  pull(Sample_Name)

champ_load_filtered <- champ_load$pd %>%
  filter(cell_line == "QH01" | cell_line == "RCiB10")


champ_norm <- champ.norm(
  beta = champ_load$beta,
  cores = 1,
  resultsDir = champ_result_dir,
  arraytype = "EPIC"
) %>% as.data.frame()

# Determine differentially methylated probes
champ_dmr_file <- file.path(champ_result_dir, "champ_dmp.rds")
if (!file.exists(champ_dmr_file)) {
  all_dmr <- NULL
  for(deg_type in c("cell_line", "diff_process")){
    if(deg_type == "cell_line"){
      selected_samples <-
        champ_load$pd %>% filter((cell_line == "QH01" | cell_line == "RCiB10")
        ) %>% pull(Sample_Name)
    }else{
      selected_samples <- colnames(champ_norm)
    }
    champ_dmr <- champ.DMR(beta = champ_norm[,champ_norm_cell_line] %>% as.matrix(),
                           pheno = champ_load_filtered$cell_line,
                           method = "Bumphunter")
    for (n in names(champ_dmr)) {
      tmp <- champ_dmr[[n]] %>%
        mutate(comparison = n, deg_type=deg_type)
      if (is.null(all_dmr)) {
        all_dmr <- tmp
      } else{
        all_dmr <- all_dmr %>% bind_rows(tmp)
      }
    }
  }
  saveRDS(all_dmr, file=champ_dmr_file)
}else{
  all_dmr <- readRDS(champ_dmr_file)
}


# DMR for cell line QH01 and RCiB10
cell_line_dmr <- champ.DMR(beta = champ_norm[,champ_norm_cell_line] %>% as.matrix(),
                       pheno = champ_load_filtered$cell_line,
                       method = "Bumphunter",
                       arraytype = "EPIC")

head(cell_line_dmr$BumphunterDMR)



# DMR.GUI(DMR=cell_line_dmr,
#         beta = champ_norm[,champ_norm_cell_line],
#         pheno = champ_load_filtered$cell_line)

cell_line_dmp <- champ.DMP(
  beta = champ_norm[,champ_norm_cell_line],
  pheno = champ_load_filtered$cell_line,
  arraytype = "EPIC",
  adjPVal = 0.05
)

myGSEA <- champ.GSEA(beta=champ_norm[,champ_norm_cell_line],
                     DMP=cell_line_dmp[[1]],
                     DMR=cell_line_dmr,
                     arraytype="EPIC",
                     adjPval=0.05,
                     method="fisher",
                     pheno = champ_load_filtered$cell_line)

myGSEA$DMR %>%
  write.csv(file.path(data_dir, "epic_gsea_champDMR.csv"))

myGSEA$DMP %>%
  write.csv(file.path(data_dir, "epic_gsea_champDMP.csv"))

############################################################
library(missMethyl)
library(IlluminaHumanMethylationEPICanno.ilm10b2.hg19)
library(limma)
library(minfi)
library(minfiData)

#CpG level analysis
#Get annotation
ann <- getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b2.hg19)



all_dmp_sig <- all_dmp %>% filter(adj.P.Val < 0.05)
sigcpgs <- sample(rownames(all_dmp_sig),1000,replace=FALSE)

#Extract all Cpgs
allcpgs <- rownames(all_dmp)

#KEGG testing
gst <- gometh(sig.cpg = sigcpgs,
                        all.cpg = allcpgs,
       collection = "KEGG",
       array.type = "EPIC",
       sig.genes = TRUE,
       plot.bias = TRUE,
       prior.prob = TRUE,
       anno = ann)

top_keggs <- topGSA(gst, n=20, sort = TRUE)


#Get EntrezIDs
# entrezIDs <- getMappedEntrezIDs(sig.cpg = sigcpgs,
#                    all.cpg = allcpgs,
#                    array.type = "EPIC")




