library(tidyverse)

data_dir <- file.path("data", "RE_EPIC_DataSend_20220530")
champ_result_dir <- file.path(data_dir, "Data")
champ_result_file <- file.path(champ_result_dir, "champ_load.rds")
champ_dir <- file.path(data_dir, "ChAMP_input/")
