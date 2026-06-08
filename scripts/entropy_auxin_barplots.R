#entopy analysis boxplots
library(tidyr)
library(ggplot2)
source("scripts/theme_pg.R")

entropy_data <- readxl::read_xlsx("data/entropy_sheet.xlsx") 
ctcf_data <- entropy_data[,1:2]
colnames(ctcf_data) <- c("DMSO", "Auxin")

ctcf_plot <- ctcf_data |>
  pivot_longer(
    cols = everything(),
    names_to = "condition",
    values_to = "entropy"
  ) |>
  drop_na()

ctcf_plot$condition <- factor(ctcf_plot$condition, levels = c("DMSO", "Auxin"))

ctcf_entropy_bar <- ggplot(ctcf_plot, aes(x = condition, y = entropy, fill = condition)) +
  geom_boxplot(outlier.shape = NA) +
  theme_pg +
  theme(
    legend.position = "NONE",
    axis.ticks.length = unit(-.1, "cm"))

wilcox.test(entropy_data$CTCF_auxin_entropy, entropy_data$CTCF_entropy)

saveRDS(ctcf_entropy_bar, "data/ctcf_entropy_bar.rds")

rad21_data <- entropy_data[,3:4]
colnames(rad21_data) <- c("DMSO", "Auxin")

rad21_plot <- rad21_data |>
  pivot_longer(
    cols = everything(),
    names_to = "condition",
    values_to = "entropy"
  ) |>
  drop_na()

rad21_plot$condition <- factor(rad21_plot$condition, levels = c("DMSO", "Auxin"))

rad21_entropy_bar <- ggplot(rad21_plot, aes(x = condition, y = entropy, fill = condition)) +
  geom_boxplot(outlier.shape = NA) +
  theme_pg +
  theme(
    legend.position = "NONE",
    axis.ticks.length = unit(-.1, "cm"))

wilcox.test(entropy_data$RAD21_auxin_entropy, entropy_data$RAD21_entropy)

saveRDS(rad21_entropy_bar, "data/rad21_entropy_bar.rds")