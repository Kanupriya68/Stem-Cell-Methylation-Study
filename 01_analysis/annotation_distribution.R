# Determines the distribution of annotations across the different probe types

library(tidyverse)
library(viridis)
library(ChAMP)
library(readxl)
library(ggpubr)
library(factoextra)
library(umap)
library(ENmix)

# Load data
source(here::here("src", "globals.R"))

# Perform principal component analysis
champ_norm <- readRDS(file.path(data_dir, "champ_norm.rds"))
sample_df <- readRDS(file.path(data_dir, "sample_df.rds"))
manifest_df <- read_csv(file.path(data_dir,
                                        "RE_EPIC_DataSend_20220530",
                                        "Genomestudio_manifest_and_egt",
                                        "infinium-methylationepic-v-1-0-b5-manifest-file.csv"),
                                                    skip = 7)
pivot_cols <- c(
  "UCSC_RefGene_Name",
  "Phantom4_Enhancers",
  "Phantom5_Enhancers",
  "450k_Enhancer",
  "DNase_Hypersensitivity_NAME",
  "OpenChromatin_NAME",
  "DMR"
)
number_of_probes <- nrow(manifest_df)
long_manifest_df <- manifest_df %>% select(IlmnID, Name, pivot_cols) %>%
  mutate(across(everything(), as.character)) %>%
  pivot_longer(cols = pivot_cols, names_to = "probe_type", values_to = "value") %>%
  filter(!is.na(value))
summary_manifest_df <- long_manifest_df %>% group_by(probe_type) %>%
  summarise(total_probes=n()) %>%
  filter(probe_type != "DMR")
dmr_probes <- long_manifest_df %>% filter(probe_type == "DMR")
summary_dmr_df <- dmr_probes %>%
  group_by(value) %>%
  summarise(total_probes=n()) %>%
  rename(value="probe_type")

summary_manifest_df <- summary_manifest_df %>%
  bind_rows(summary_dmr_df) %>%
  mutate(prop_probes=total_probes/number_of_probes)


dmr_probes %>% write_csv(file.path(data_dir, "reference", "dmr_probes.csv"))
phantom5_enhancer_probes <- long_manifest_df %>% filter(probe_type == "Phantom5_Enhancers")
phantom5_enhancer_probes %>% write_csv(file.path(data_dir, "reference", "phantom5_enhancer_probes.csv"))


summary_manifest_df %>%
  mutate(probe_name = str_replace(probe_type, "_NAME", "") %>% str_replace_all("_", " "),
         prop_str = scales::label_percent()(prop_probes),
         probe_name = reorder(probe_name, -prop_probes)) %>%
  ggplot(aes(x=probe_name, y=prop_probes * 100)) +
    geom_bar(stat="identity") +
  geom_text(aes(label=prop_str, y=prop_probes * 100 + 2)) +
    theme_classic() +
    scale_x_discrete("Probe type", guide =  guide_axis(angle = 45)) +
    ylab("Percentage of total probes (%)") +
  theme() -> p
pdf(file.path(fig_dir, "annotation_distribution_epic.pdf"), 7, 6)
print(p)
dev.off()
