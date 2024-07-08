#Load libraries
library(tidyverse)
library(viridis)
library(ChAMP)
library(readxl)
library(ggpubr)
library(ggplot2)
library(factoextra)
library(umap)
library(doParallel)
library(dplyr)
library(GenomicRanges)
library(marge)
library(Biostrings)
library(GenomeInfoDb)
library(IRanges)
library(stringr)

setwd("C:/Users/kpandey/OneDrive - Cell and Gene Therapy Catapult/Documents/demethylation/cira_methylation_analysis")

champ_norm <- readRDS("C:/Users/kpandey/OneDrive - Cell and Gene Therapy Catapult/Documents/demethylation/cira_methylation_analysis/data/champ_norm.rds")

#Day 0 data analysis
champ_norm_day0 <- champ_load$pd %>%
  filter(day == "0")%>%
  pull(Sample_Name)

champ_load_filtered <- champ_load$pd %>%
  filter(day == "0")
champ_load_filtered$Sample_Group <- champ_load_filtered$cell_line%>%
  as.factor()

champ_load_filtered$cell_line <- champ_load_filtered$cell_line%>%
  as.factor()

myDMR_day0_cell_line <- champ.DMR(beta=champ_norm[,champ_norm_day0] %>% as.matrix(),
                                  pheno=champ_load_filtered$cell_line,
                                  method="Bumphunter")

head(myDMR_day0_cell_line$BumphunterDMR)

bed_data_day0_F <- myDMR_day0_cell_line$BumphunterDMR %>%
  select(seqnames,start,end,strand)%>%
  mutate(name = rownames(myDMR_day0_cell_line$BumphunterDMR))%>%
  mutate(strand = 0)

bed_data_day0_R <- myDMR_day0_cell_line$BumphunterDMR %>%
  select(seqnames,start,end,strand)%>%
  mutate(name = rownames(myDMR_day0_cell_line$BumphunterDMR))%>%
  mutate(strand = 1)

bed_data_day0 <- rbind(bed_data_day0_F, bed_data_day0_R)

bed_data_day0$chr <- bed_data_day0$seqnames
bed_data_day0$chr <- sub("^", "chr", bed_data_day0$chr )

bed_data_day0 <- bed_data_day0 %>%
  mutate(score = 0)%>%
  select(chr,start,end,name,score,strand)

write.table(bed_data_day0, file = "dmr_day0.bed", quote = FALSE, sep = "\t", row.names = FALSE, col.names = TRUE)


myNorm <- champ_norm
myLoad <- champ_load

DMR.GUI(DMR=myDMR_day0_cell_line,
        beta = myNorm,
        pheno = myLoad$pd$cell_line,
        compare.group = NULL,
        runDMP = FALSE)

#Day 7 data analysis
champ_norm_day7 <- champ_load$pd %>%
  filter(day == "7")%>%
  pull(Sample_Name)

champ_load_filtered_day7 <- champ_load$pd %>%
  filter(day == "7")
champ_load_filtered_day7$Sample_Group <- champ_load_filtered_day7$cell_line%>%
  as.factor()

champ_load_filtered_day7$cell_line <- champ_load_filtered_day7$cell_line%>%
  as.factor()

myDMR_day7_cell_line <- champ.DMR(beta=champ_norm[,champ_norm_day7] %>% as.matrix(),
                                  pheno=champ_load_filtered_day7$cell_line,
                                  method="Bumphunter")

head(myDMR_day7_cell_line$BumphunterDMR)

bed_data_day7_F <- myDMR_day7_cell_line$BumphunterDMR %>%
  select(seqnames,start,end,strand)%>%
  mutate(name = rownames(myDMR_day7_cell_line$BumphunterDMR))%>%
  mutate(strand = 0)

bed_data_day7_R <- myDMR_day7_cell_line$BumphunterDMR %>%
  select(seqnames,start,end,strand)%>%
  mutate(name = rownames(myDMR_day7_cell_line$BumphunterDMR))%>%
  mutate(strand = 1)

bed_data_day7 <- rbind(bed_data_day7_F, bed_data_day7_R)

bed_data_day0$chr <- bed_data_day0$seqnames
bed_data_day0$chr <- sub("^", "chr", bed_data_day0$chr )

bed_data_day0 <- bed_data_day0 %>%
  mutate(score = 0)%>%
  select(chr,start,end,name,score,strand)

write.table(bed_data_day7, file = "dmr_day7.bed", quote = FALSE, sep = "\t", row.names = FALSE, col.names = TRUE)


myNorm <- champ_norm
myLoad <- champ_load

DMR.GUI(DMR=myDMR_day7_cell_line,
        compare.group = NULL,
        runDMP = FALSE)
