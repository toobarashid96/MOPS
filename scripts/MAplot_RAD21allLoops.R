#generate MA plot of all loops with RAD21 degron
#annotate nha9, ctcf, and (restricted nha9 loops?)
library(dplyr)
library(ggplot2)
library(InteractionSet)
source("scripts/theme_pg.R")

#load nha9_vs_parental deseq results 
res <- readRDS("data/RAD21_degron_all_loops.rds") |>
  interactions()

#annotate loops 
#CTCF LOOP =/= OVERLAPs of all loops 

nha9_loops <- readRDS("data/nha9_loops.rds")

nha9_ov <- findOverlaps(res, nha9_loops) 


ctcf_loops <- readRDS("data/ctcf_loops.rds")

ctcf_ov <- findOverlaps(res, ctcf_loops)

res$looptype <- "other"
res$looptype[queryHits(nha9_ov)] <- "nha9"
res$looptype[queryHits(ctcf_ov)] <- "ctcf"


# manipulate dataset for custom MA plot -----------------------------------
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


# custom MA plot ----------------------------------------------------------

res_df_plot_ctcf <- as.data.frame(res) |>
  filter(looptype == "ctcf")
res_df_plot_nha9 <- as.data.frame(res) |>
  filter(looptype == "nha9")
res_df_plot_oth <- as.data.frame(res) |>
  filter(looptype == "other")


res_gg <- ggplot() +
  geom_point(data = res_df_plot_oth, aes(x = baseMean, y = log2FoldChange, color = looptype), alpha = 1) +
  geom_point(data = res_df_plot_ctcf, aes(x = baseMean, y = log2FoldChange, color = looptype), alpha = 1) +
  geom_point(data = res_df_plot_nha9, aes(x = baseMean, y = log2FoldChange, color = looptype), alpha = 1) +
  geom_hline(yintercept = 0,
             linetype = 2,
             color = "grey40") +
  scale_color_manual(values = c("other" = "grey80", 
                                "nha9" = "#F8766D",
                                "ctcf" = "#619CFF"
  )) +
  scale_x_continuous(trans = 'log10') +
  #ylim(c(-3.5,2.5)) +
  labs(y = "Hi-C Contact log2(auxin/dmso)",
       x = "mean of normalized counts") +
  theme_classic() +
  #theme_pg +
  theme(
    legend.position = "NONE",
    axis.ticks.length = unit(-.1, "cm")
  ) 
saveRDS(res_gg, "data/allLooprad21Degron_maPlot.rds")
