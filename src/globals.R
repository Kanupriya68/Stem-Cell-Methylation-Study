library(tidyverse)

data_dir <- here::here("data")
champ_dir <- file.path(data_dir, "ChAMP_input")
champ_result_dir <- file.path(data_dir, "ChAMP_output")
if(!dir.exists(champ_result_dir)){
  dir.create(champ_result_dir)
}
champ_result_file <- file.path(champ_result_dir, "champ_load.rds")
fig_dir <- file.path(here::here("figures"))
if(!dir.exists(fig_dir)){
  dir.create(fig_dir)
}
