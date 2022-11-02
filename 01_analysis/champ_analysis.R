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

# Modify the sample groups
# champ_load$pd <- champ_load$pd %>%
#   mutate(
#     Cell_ID = ifelse(
#       str_detect(Sample_Name, "HEK"),
#       "HEK293Fs",
#       str_replace(Sample_Name, regex("Sample [0-9] R[0-9] "), "")
#     ),
#     Sample_Group_Precise = ifelse(
#       str_detect(Sample_Name, "HEK"),
#       "HEK293Fs",
#       str_extract(Sample_Name, regex("LSA[0-9]*"))
#     ),
#     Sample_Group = ifelse(
#       Sample_Group_Precise == "HEK293Fs",
#       "HEK293Fs",
#       ifelse(Sample_Group_Precise %in% c("LSA255", "LSA258"),
#              "LSA1",
#              "LSA2")
#     ),
#     Slide = as.character(Slide)
#   )
qc_diff_dir <- file.path(fig_dir, "QC_diff_process")
qc_cell_line_dir <- file.path(fig_dir, "QC_cell_line")
for(each in c(qc_diff_dir, qc_cell_line_dir)){
  if(!dir.exists(each)){
    dir.create(each)
  }
}
if (!file.exists(file.path(qc_diff_dir, "raw_densityPlot.pdf"))) {
  champ.QC(
    resultsDir = qc_diff_dir,
    beta = champ_load$beta,
    pheno = champ_load$pd$diff_process,
    Feature.sel = "SVD"
  )
}
if (!file.exists(file.path(fig_dir, "QC_cell_line", "raw_densityPlot.pdf"))) {
  champ.QC(
    resultsDir = qc_cell_line_dir,
    beta = champ_load$beta,
    pheno = champ_load$pd$cell_line,
    Feature.sel = "SVD"
  )
}
# QC.GUI(beta=champ_load$beta, pheno=champ_load$pd, arraytype="EPIC")


champ_norm <- champ.norm(
  beta = champ_load$beta,
  cores = 1,
  resultsDir = champ_result_dir,
  arraytype = "EPIC"
) %>% as.data.frame()

# Run Singular Value Decomposition
svd_res <- champ.SVD(
  beta = champ_norm,
  pd = champ_load$pd,
  resultsDir = paste0(fig_dir, "/"))

metadata_cell_line_df <- champ_load$pd %>%
  group_by(Slide, cell_line) %>%
  summarise(total_samples=n()) %>%
  ungroup()
missing_options <-  metadata_cell_line_df %>%
  tidyr::expand(Slide, cell_line) %>%
  anti_join(metadata_cell_line_df) %>%
  mutate(total_samples=0)

metadata_cell_line_df <- metadata_cell_line_df %>%
  bind_rows(missing_options)
metadata_cell_line_df %>% ggplot() +
  geom_tile(aes(x=as.character(Slide), y=cell_line, fill=total_samples)) +
  scale_fill_viridis("Number of samples", option="magma") +
  scale_x_discrete("Slide", guide=guide_axis(angle = 45)) +
  ylab("Cell line") +
  theme_classic() +
  theme(aspect.ratio=1.0) -> p1

metadata_diff_process_df <- champ_load$pd %>%
  group_by(Slide, diff_process) %>%
  summarise(total_samples=n()) %>%
  ungroup()
missing_options <-  metadata_diff_process_df %>%
  tidyr::expand(Slide, diff_process) %>%
  anti_join(metadata_diff_process_df) %>%
  mutate(total_samples=0)

metadata_diff_process_df <- metadata_diff_process_df %>%
  bind_rows(missing_options)
metadata_diff_process_df %>% ggplot() +
  geom_tile(aes(x=as.character(Slide), y=diff_process, fill=total_samples)) +
  scale_fill_viridis("Number of samples", option="magma") +
  scale_x_discrete("Slide", guide=guide_axis(angle = 45)) +
  ylab("Diff process") +
  theme_classic() +
  theme(aspect.ratio=1.0)-> p2

# Plot distribution of samples
pdf(file.path(fig_dir, "sample_slide_distribution.pdf"), 10, 4.5)
print(ggarrange(p1, p2, labels=c("a) Cell line", "b) Diff process")))
dev.off()


# Plot the SVD custom
svd_df <- svd_res %>% as.data.frame() %>%
    rownames_to_column("PC") %>%
    mutate(PC=paste0("PC", PC)) %>%
    rename_with(.fn=function(x) {str_replace_all(x, "_", " ") %>% tools::toTitleCase()}, .cols=everything()) %>%
    pivot_longer(cols=-one_of("PC"), values_to = "P value")

svd_df %>% ggplot() +
  geom_tile(aes(x=PC, y=name, fill=`P value`)) +
  theme_classic() +
  ylab("Variable") +
  scale_fill_viridis(trans="log10", direction = -1, option="inferno") +
  theme(aspect.ratio=1.0)-> p1
pdf(file.path(fig_dir, "svd_pc_p_values.pdf"), 6, 4.5)
print(p1)
dev.off()


# Compute correlation matrix between all variables

svd_res %>% cor() %>%
  as.data.frame() %>%
  rownames_to_column("y") %>%
  rename_with(.fn=function(x) {str_replace_all(x, "_", " ") %>% tools::toTitleCase()}, .cols=everything()) %>%
  pivot_longer(cols=-one_of("y"), values_to="Correlation", names_to = "x") %>%
  mutate(y=str_replace_all(y, "_", " ") %>% tools::toTitleCase(),
         cor_str =formatC(Correlation, digits =2, format = "f")) %>%
  ggplot() +
  geom_tile(aes(x=x, y=y, fill=Correlation)) +
  geom_text(aes(x=x, y=y, label=cor_str)) +
  scale_fill_viridis(option="inferno") +
  xlab(NULL) + ylab(NULL)+
  scale_x_discrete(NULL, guide = guide_axis(angle = 45)) +
  theme_classic() + theme(aspect.ratio=1.0) -> p1
pdf(file.path(fig_dir, "variable_pca_correlation.pdf"), 6, 4.5)
print(p1)
dev.off()

#
# Due to the high correlation between differentiation process, cell line and
# the slide number, we DON'T want to remove batch effects as that might regress
# out the signal we're trying to observe.

champ_norm %>% saveRDS(file.path(data_dir, "champ_norm.rds"))
champ_load$pd %>% saveRDS(file.path(data_dir, "sample_df.rds"))

# Determine differentially methylated probes for diff processes
champ_dmp_file <- file.path(champ_result_dir, "champ_dmp.rds")
if (!file.exists(champ_dmp_file)) {
  all_dmp <- NULL
  for(deg_type in c("cell_line", "diff_process")){
    if(deg_type == "diff_process"){
      selected_samples <-
        champ_load$pd %>% filter((day == 7 &
                                    diff_process == "Ecto") |
                                   (day == 0 &
                                      diff_process == "Pluri") |
                                   (day == 4 & diff_process %in% c("Meso", "Endo"))
        ) %>% pull(Sample_Name)
    }else{
      selected_samples <- colnames(champ_norm)
    }
    champ_dmp <- champ.DMP(
      beta = champ_norm[selected_samples],
      pheno = (
        champ_load$pd %>% filter(Sample_Name %in% selected_samples)
      )[[deg_type]],
      arraytype = "EPIC"
    )
    for (n in names(champ_dmp)) {
      tmp <- champ_dmp[[n]] %>%
        mutate(comparison = n, deg_type=deg_type)
      if (is.null(all_dmp)) {
        all_dmp <- tmp
      } else{
        all_dmp <- all_dmp %>% bind_rows(tmp)
      }
    }
  }
  saveRDS(all_dmp, file=champ_dmp_file)
}else{
  all_dmp <- readRDS(champ_dmp_file)
}

# Determine differentially methylated probes for cell lines
champ_dmp_file1 <- file.path(champ_result_dir, "champ_dmp_cell.line.rds")

if (!file.exists(champ_dmp_file1)) {
  all_dmp_cell_line <- NULL
  for(deg_type in c("cell_line", "diff_process")){
    if(deg_type == "cell_line"){
      selected_sampless <-
        champ_load$pd %>% filter((cell_line == "CL01" |
                                    cell_line == "L01" |
                                    cell_line == "RCiB10"|
                                    cell_line == "QH01")
        ) %>% pull(Sample_Name)
    }else{
      selected_sampless <- colnames(champ_norm)
    }
    champ_dmp_cell_line <- champ.DMP(
      beta = champ_norm[selected_sampless],
      pheno = (
        champ_load$pd %>% filter(Sample_Name %in% selected_sampless)
      )[[deg_type]],
      arraytype = "EPIC"
    )
    for (n in names(champ_dmp_cell_line)) {
      tmp1 <- champ_dmp_cell_line[[n]] %>%
        mutate(comparison = n, deg_type=deg_type)
      if (is.null(all_dmp_cell_line)) {
        all_dmp_cell_line <- tmp1
      } else{
        all_dmp_cell_line <- all_dmp_cell_line %>% bind_rows(tmp1)
      }
    }
  }
  saveRDS(all_dmp_cell_line, file=champ_dmp_file1)
}else{
  all_dmp_cell_line <- readRDS(champ_dmp_file1)
}
# DMP.GUI(DMP = champ_dmp[[2]],
#         beta = champ_norm,
#         pheno = champ_load$pd$cell_line)

# champ_dmr <- champ.DMR(beta = champ_norm,
#                        pheno = champ_load$pd$cell_line,
#                        method = "Bumphunter")

gsea_gmr_output <- NULL
for(comparison in names(champ_dmp)){
  champ_gsea <- champ.GSEA(
    beta = champ_norm,
    DMP = champ_dmp[[comparison]],
    DMR = champ_dmr,
    arraytype = "EPIC",
    adjPval = 0.05,
    method = "fisher",
    pheno = champ_load$pd$Sample_Group
  )
  tmp_gsea_gmr_output <- champ_gsea[["DMP"]] %>% data.frame() %>%
    mutate(comparison=comparison)
  if(!is.null(gsea_gmr_output)){
    gsea_gmr_output <- gsea_gmr_output %>%
      bind_rows(tmp_gsea_gmr_output)
  }else{
    gsea_gmr_output <- tmp_gsea_gmr_output
  }
}

gsea_gmr_output %>%
  write.csv(file.path(data_dir, "epic_gsea_champ.csv"))
