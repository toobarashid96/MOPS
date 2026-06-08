#enrichment density plots for NHA9 loops

# load libraries ----
library(bamsignals)
library(ggplot2)
library(InteractionSet)
library(plyranges)
source("scripts/theme_pg.R")

#enrichment for nha9 loops vs ctcf loops-----
#load data 
##loops lists
nha9_loops <- readRDS("data/nha9_loops.rds")
ctcf_loops <- readRDS("data/ctcf_loops.rds")

##bam files
h3k27ac_bam <- "/users/t/o/tooba/from_work/MOPS/data/processed/20231031_cnr/output/mergeAlign/MOPS_HCT116_CTCF_DMSO_3hr_H3K27ac_nodups_sorted.bam"
nha9_bam <- "/users/t/o/tooba/from_work/MOPS/data/processed/20231031_cnr/output/mergeAlign/MOPS_HCT116_CTCF_DMSO_3hr_NHA9_nodups_sorted.bam"

#generate anchors for nha9 and ctcf 
nha9_anchors <- anchors(nha9_loops, type = "both") 
nha9_anchors <- unlist(as(nha9_anchors, "GRangesList"))
ctcf_anchors <- anchors(ctcf_loops, type = "both")
ctcf_anchors <- unlist(as(ctcf_anchors, "GRangesList"))

#generate metadata columns for protein signal 
mcols(nha9_anchors)$h3k27c <- "NA"
mcols(nha9_anchors)$nha9 <- "NA"
mcols(ctcf_anchors)$h3k27c <- "NA"
mcols(ctcf_anchors)$nha9 <- "NA"


#extract h3k27ac reads at anchors for each loop type----
nha9_h3k27ac_density <- bamCount(h3k27ac_bam, nha9_anchors) 
ctcf_h3k27ac_density <- bamCount(h3k27ac_bam, ctcf_anchors) 

plot1 <- rbind(data.frame(h3k27ac = ctcf_h3k27ac_density,
                          looptype = "ctcf"), data.frame(h3k27ac = nha9_h3k27ac_density,
                                                         looptype = "nha9"))

median <- plot1 |> 
  group_by(looptype) |> 
  summarize(median=median(h3k27ac)) 

h3k_dens_plot <- ggplot(plot1, aes(x = h3k27ac, fill = looptype)) +
  geom_density(alpha = .5) + 
  scale_x_log10() +
  geom_vline(data = median, aes(xintercept = median, color = looptype), linetype = 2) +
  theme_pg +
  theme(legend.position = "none", 
        axis.ticks.length = unit(-.1, "cm"))

#save plot for figure script 
saveRDS(h3k_dens_plot, "data/h3k27ac_enrich_nha9_vs_ctcf_anchors.RDS")


#extract nha9 reads at anchors for each loops type----
nha9_nha9_density <- bamCount(nha9_bam, nha9_anchors) 
ctcf_nha9_density <- bamCount(nha9_bam, ctcf_anchors) 

plot2 <- rbind(data.frame(nha9 = ctcf_nha9_density,
                          looptype = "ctcf"), data.frame(nha9 = nha9_nha9_density,
                                                         looptype = "nha9"))
median <- plot2 |> 
  group_by(looptype) |> 
  summarize(median=median(nha9)) 

nha9_dens_plot <- ggplot(plot2, aes(x = nha9, fill = looptype)) +
  geom_density(alpha = .5) + 
  scale_x_log10() +
  geom_vline(data = median, aes(xintercept = median, color = looptype), linetype = 2) +
  theme_pg +
  theme(legend.position = "none", 
        axis.ticks.length = unit(-.1, "cm"))

#save plot for figure script 
saveRDS(nha9_dens_plot, "data/nha9_enrich_nha9_vs_ctcf_anchors.RDS")

#wilcox test for sig
h3k_wilcox <- wilcox.test(ctcf_h3k27ac_density, nha9_h3k27ac_density)
h3k_wilcox$p.value
saveRDS(h3k_wilcox, "data/wilcox_h3k27ac_enrich_nha9_vs_ctcf_anchors.RDS")
                                                                                                             
nha9_wilcox <- wilcox.test(ctcf_nha9_density, nha9_nha9_density)
nha9_wilcox$p.value
saveRDS(nha9_wilcox, "data/wilcox_nha9_enrich_nha9_vs_ctcf_anchors.RDS")

#percent overlap of H3K27ac with loop anchors 
h3k27ac_peaks <- read_narrowpeaks("data/processed/20231031_cnr/output/peaks/MOPS_HCT116_CTCF_DMSO_3hr_H3K27ac_peaks.narrowPeak")

nha9_ov <- findOverlaps(nha9_anchors, h3k27ac_peaks)
ctcf_ov <- findOverlaps(ctcf_anchors, h3k27ac_peaks)

length(unique(queryHits(nha9_ov)))/length(nha9_anchors)

length(unique(queryHits(ctcf_ov)))/length(ctcf_anchors) 


