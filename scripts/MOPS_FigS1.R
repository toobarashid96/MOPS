# Supplemental Figures 
library(plotgardener)

pdf("plots/MOPS_SFig1.pdf", width = 5, height = 4.5)
pageCreate(showGuides = FALSE, width = 5, height = 4.5)

#nha9 putative loops
plotText("A", x= .1, y = .1, fontface = "bold")
parental <- readRDS("data/APA_potentialNha9loop_parental.rds")
nha9 <- readRDS("data/APA_potentialNha9loop_nha9.rds")

scale <- c(min(parental,nha9), max(parental,nha9))

parental_apa <- plotMatrix(parental, height = 1, width = 1, x = 1, y = .1, zrange = scale)
plotMatrix(nha9, height = 1, width = 1, x = 1, y = 1.2, zrange = scale)
annoHeatmapLegend(parental_apa, orientation = "h", height = .1, width = 1, 
                  x = 1, y = 2.35)
plotText("Parental", x = .5, y = .6)
plotText("NHA9", x = .5, y = 1.7)



#panel B- RNA example----
#HCT116-RAD21 degron +/- nha9 cell line used 

parental <- "data/hic/condition/output/MOPS_HCT_RAD21parental_Control_0h/MOPS_HCT_RAD21parental_Control_0h_inter_30.hic"
nha9 <- "data/hic/condition/output/MOPS_HCT_RAD21NHA9_Control_0h/MOPS_HCT_RAD21NHA9_Control_0h_inter_30.hic"

nha9_signal <- "data/processed/20231031_cnr/output/mergeSignal/MOPS_HCT116_CTCF_DMSO_3hr_NHA9.bw"
ctcf_signal <- "data/encode/ENCFF469NQU.bigWig"
h3k27ac_signal <- "data/processed/20231031_cnr/output/mergeSignal/MOPS_HCT116_CTCF_DMSO_3hr_H3K27ac.bw"

parental_rna_signal <- "data/processed/rnaseq/rhel8/parental_rnaseq/output/mergeSignal/stranded/MOPS_HCT116_RAD21_Degron_Parental_DMSO_rev.bw"
nha9_rna_signal <- "data/processed/rnaseq/rhel8/parental_rnaseq/output/mergeSignal/stranded/MOPS_HCT116_RAD21_Degron_NHA9_DMSO_rev.bw"

loop <- readRDS("data/nha9_loops.rds")[1] 

plotText("B", x= 2.25, y = 0.1, fontface = "bold")

# plot --------------------------------------------------------------------

p <- pgParams(assembly = "hg38",
              
              ## Region of loop
              chrom = "chr13",
              chromstart = 29764371 - 50e3,
              chromend = 29850684 + 75e3,
              
              ## Hi-C parameters
              resolution = 10e3,
              norm = "KR",
              
              ## Default position
              x = 2.5,
              y = 0.1,
              width = 2,
              height = 1,
              space = 0.1)


dat <- readHic(file = parental, params = p)
Z = quantile(dat$counts[dat$counts > 0], .90)

parental_hic <- plotHicRectangle(
  params = p,
  zrange = c(0, Z),
  data = parental
)


dat <- readHic(file = nha9, params = p)
Z = quantile(dat$counts[dat$counts > 0], .90)

nha9_hic <- plotHicRectangle(
  params = p,
  y = p$y + p$height + .05,
  zrange = c(0, Z),
  data = nha9
)



annoHeatmapLegend(
  plot = parental_hic,
  x = p$x + p$width + .1,
  y = p$y,
  width = p$space,
  height = p$height * 0.75,
  fontcolor = "black")

annoHeatmapLegend(
  plot = nha9_hic,
  x = p$x + p$width + .1,
  y = nha9_hic$y,
  width = p$space,
  height = p$height * 0.75,
  fontcolor = "black")

nha9_track <- plotSignal(params = p, 
                         y = ".1b",
                         data = nha9_signal,
                         height = .25, 
                         linecolor = "darkblue",
                         fill = "darkblue",
                         label = "NHA9 (HCT116 + NHA9)", 
                         range = c(3,175),
                         fontsize = 6)

h3k_track <- plotSignal(params = p, 
                        y = ".1b",
                        data = h3k27ac_signal, 
                        height = .25, 
                        linecolor = "darkblue",
                        fill = "darkblue",
                        label = "H3K27ac (HCT116 + NHA9)",
                        range = c(4,103),
                        fontsize = 6)

parental_rna_track <- plotSignal(params = p, 
                                 y = ".1b",
                                 data = parental_rna_signal, 
                                 height = .25, 
                                 linecolor = "darkblue",
                                 fill = "darkblue",
                                 label = "HCT116 RNA",
                                 range = c(0,1377),
                                 fontsize = 6)
nha9_rna_track <- plotSignal(params = p, 
                             y = ".1b",
                             data = nha9_rna_signal, 
                             height = .25, 
                             linecolor = "darkblue",
                             fill = "darkblue",
                             label = "HCT116 + NHA9 RNA",
                             range = c(0,1377),
                             fontsize = 6)


plotText(paste0(max(readBigwig(nha9_signal, params = p)$score), "-"),  
         x = as.numeric(nha9_track$x) + as.numeric(nha9_track$width) - .1,
         y = as.numeric(nha9_track$y),
         fontsize = 4)

plotText(paste0(max(readBigwig(h3k27ac_signal, params = p)$score), "-"), 
         x = as.numeric(h3k_track$x) + as.numeric(h3k_track$width) - .1,
         y = as.numeric(h3k_track$y),
         fontsize = 4)

plotText(paste0(max(readBigwig(nha9_rna_signal, params = p)$score), "-"), 
         x = as.numeric(parental_rna_track$x) + as.numeric(parental_rna_track$width) - .1,
         y = as.numeric(parental_rna_track$y),
         fontsize = 4)
plotText(paste0(max(readBigwig(nha9_rna_signal, params = p)$score), "-"), 
         x = as.numeric(nha9_rna_track$x) + as.numeric(nha9_rna_track$width) - .1,
         y = as.numeric(nha9_rna_track$y),
         fontsize = 4)


plotGenes(
  params = p,
  height = 0.3,
  geneOrder = "PBX3",
  y = "0.1b",
  fontsize = 6
)

plotGenomeLabel(
  params = p,
  length = p$width,
  y = "0.1b",
  scale = "bp",
  fontsize = 8
)

plotText("HCT116",
         x = parental_hic$x,
         y = parental_hic$y, 
         just = c("top","left"),
         fontsize = 10)

plotText("HCT116 + NHA9",
         x = nha9_hic$x,
         y = nha9_hic$y, 
         just = c("top","left"),
         fontsize = 10)



dev.off()
