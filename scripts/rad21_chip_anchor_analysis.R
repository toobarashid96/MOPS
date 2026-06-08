#this script checks for enrichment of rad21 at nha9 loops vs ctcf loops 

# load libraries ----
library(GenomicRanges)
library(plyranges)
library(InteractionSet)
library(bamsignals)
source("scripts/theme_pg.R")

#load rad21 peaks
rad21_peaks <- read_narrowpeaks("data/processed/chip/rad21/output/peaks/MOPS_HCT116_RAD21-degron_NHA9_RAD21_peaks.narrowPeak")

#load nha9 loops, split into anchors 
nha9_loops <- readRDS("data/nha9_loops.rds") 
nha9_anchors <- c(anchors(nha9_loops, type = "first"), anchors(nha9_loops, type = "second"))

#load ctcf peaks, split into anchors 
ctcf_loops <- readRDS("data/ctcf_loops.rds")
ctcf_anchors <- c(anchors(ctcf_loops, type = "first"), anchors(ctcf_loops, type = "second"))

#bar plot, percent anchors with RAD21 chip peak. ctcf v nha9 -----

#find overlaps between anchors and rad21 peaks 
out <- findOverlaps(nha9_anchors, rad21_peaks, maxgap = 0)
length(unique(queryHits(out)))

out_ctcf <- findOverlaps(ctcf_anchors, rad21_peaks, maxgap = 0)
length(unique(queryHits(out_ctcf)))

#calculate total 
length(unique(queryHits(out)))/length(nha9_anchors)
length(unique(queryHits(out_ctcf)))/length(ctcf_anchors)

#create dataframe
plot <- data.frame(loop_type = c("CTCF", "NHA9"),
           rad21_occ = c(length(unique(queryHits(out_ctcf)))/length(ctcf_anchors),
                         length(unique(queryHits(out)))/length(nha9_anchors)))
#plot 
library(ggplot2)
barplot_anchor <- ggplot(plot, aes(x = loop_type, y = rad21_occ, fill = loop_type)) +
  geom_col() +
  scale_fill_manual(values = c("#779ABB", "#372554"), guide = "none") +
  theme_pg +
  theme(legend.position = "NONE",
        axis.ticks.length = unit(-.1, "cm")) 

#save for figure script
saveRDS(barplot_anchor, "data/RAD21_chip_barplot.rds")


#density plot, RAD21 signal at anchors nha9 vs ctcf ----

#load rad21 bam
rad21_bam <- "data/processed/chip/rad21/output/mergeAlign/MOPS_HCT116_RAD21-degron_NHA9_RAD21_nodups_sorted.bam"

#extract rad21 signal at each anchor type
nha9_bamcount <- bamCount(rad21_bam, nha9_anchors)
ctcf_bamcount <- bamCount(rad21_bam, ctcf_anchors)

plot2 <- rbind(data.frame(rad21 = nha9_bamcount,
                          looptype = "NHA9"), data.frame(rad21 = ctcf_bamcount,
                                                         looptype = "CTCF"))

rad21_dens_plot <- ggplot(plot2, aes(x = rad21, fill = looptype)) +
  geom_density(alpha = .5) + 
  scale_fill_manual(values = c("#779ABB", "#372554")) +
  scale_x_log10() +
  theme_pg +
  theme(legend.position = "NONE",
        axis.ticks.length = unit(-.1, "cm")) 

#save for figure script
saveRDS(rad21_dens_plot, "data/RAD21_chip_densplot.rds")
