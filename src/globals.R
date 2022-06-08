library(tidyverse)

data_dir <- here::here("data")
champ_dir <- file.path(data_dir, "ChAMP_input")
champ_result_dir <- file.path(data_dir, "ChAMP_output")
champ_result_file <- file.path(champ_result_dir, "champ_load.rds")

