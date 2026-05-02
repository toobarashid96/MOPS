#custom MA plot for nha9_vs_parental deseq analysis 

# load libraries ----
library(dplyr)
library(ggplot2)
library(InteractionSet)
source("scripts/theme_pg.R")

#load nha9_vs_parental deseq results 
res <- readRDS("data/nha9_vs_parental_diffHiC_loopCounts.rds") |>
  interactions()

# manipulate dataset for custom MA plot ----
res_df <- res |>
  as.data.frame() |>
  dplyr::select(baseMean, log2FoldChange, padj) |> 
  mutate(isDE = case_when(
    log2FoldChange > 0 & padj < 0.1 ~ "TRUE - upreg",
    log2FoldChange < 0 & padj < 0.1 ~ "TRUE - downreg",
    padj > 0.1  ~ "FALSE",
    is.character("NA") ~ "FALSE"
  )) |> 
  arrange(isDE)


# custom MA plot ----

res_gg <- res_df |> 
  ggplot(aes(x = baseMean, y = log2FoldChange, color = isDE)) +
  geom_point(alpha = 1, size = .5) +
  geom_hline(yintercept = 0,
             linetype = 2,
             color = "grey40") +
  scale_color_manual(values = c("TRUE - upreg" = "#F8766D",
                                "TRUE - downreg" = "#619CFF",
                                "FALSE" = "grey80")) +
  ylim(c(-2.5,2.5)) +
  labs(y = "Hi-C Contact log2FC (nha9/parental)",
       x = "mean of normalized counts") +
  theme_pg +
  theme(
    legend.position = "NONE",
    axis.ticks.length = unit(-.1, "cm")
  ) 

#save for figure plot
saveRDS(res_gg, "data/nha9_vs_parental_maPlot.RDS")