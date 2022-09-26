# Analysis of the differentially-methylated probes

library(tidyverse)
champ_dmp_file <- file.path(champ_result_dir, "champ_dmp.rds")
all_dmp <- readRDS(champ_dmp_file)


dmp_summary_df <- all_dmp %>%
  group_by(deg_type, comparison) %>%
  summarise(total_signif = sum(adj.P.Val < 0.05))

dmp_summary_df %>% filter(deg_type == "cell_line") %>%
  mutate(comparison = str_replace_all(comparison, "_", " ")) %>%
  # separate(comparison, into=c("cell_line_a", NA, "cell_line_b"), sep="_") %>%
  ggplot() +
  geom_bar(aes(x = reorder(comparison,-total_signif), y = total_signif), stat =
             "identity") +
  theme_classic() +
  ylab("Number of DMPs with P < 0.05") +
  scale_x_discrete("Comparison", guide=guide_axis(angle=45)) -> p
pdf(file.path(fig_dir, "champ_cell_line_dmp_count.pdf"), 6, 4)
print(p)
dev.off()

dmp_summary_df %>% filter(deg_type != "cell_line") %>%
  mutate(comparison = str_replace_all(comparison, "_", " ")) %>%
  ggplot() +
  geom_bar(aes(x = reorder(comparison,-total_signif), y = total_signif), stat =
             "identity") +
  theme_classic() +
  ylab("Number of DMPs with P < 0.05") +
  xlab("Comparison") -> p

pdf(file.path(fig_dir, "champ_diff_process_dmp_count.pdf"), 6, 4)
print(p)
dev.off()

