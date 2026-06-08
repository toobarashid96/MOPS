# MOPS figure two
library(plotgardener)
source("scripts/theme_pg.R")

pdf("plots/MOPS_Fig2.pdf", width = 8, height = 6.5)
pageCreate(showGuides = FALSE, width = 7.75, height = 6)

#scatter plot of cell type specific loops-----
#plot A-C--------
plotText("A", x= 0.1, y = 0.1, fontface = "bold")
plotText("B", x= 2.9, y = 0.1, fontface = "bold")
plotText("C", x= 5.4, y = 0.1, fontface = "bold")
# hic example of just HEK nha9 loop----

nha9_loops <- readRDS("data/HEK_HCT_nha9loops.rds")

HCT <- "data/hic/condition/output/MOPS_HCT_CTCFNHA9_Control_0h/MOPS_HCT_CTCFNHA9_Control_0h_inter_30.hic"
nha9_hct <- "data/processed/20231031_cnr/output/mergeSignal/MOPS_HCT116_CTCF_DMSO_3hr_NHA9.bw"
WT <- "data/nature_ahn/hic/dietjuicer/output/NHA9_HEK_WT/NHA9_HEK_WT_inter_30.hic"
nha9 <- "data/nature_ahn/chip/bagPipes/output/signal/NHA9_HEK_HA_1.bw"

p <- pgParams(assembly = "hg38",
              
              ## Region
              chrom = seqnames1(nha9_loops)[37],
              chromstart = start1(nha9_loops)[37] - 100e3,
              chromend = end2(nha9_loops)[37] + 100e3,
              
              ## Hi-C parameters
              resolution = 10e3,
              #zrange = c(0, 300),
              norm = "SCALE",
              
              ## Default position
              x = 0.5,
              y = 0,
              width = 2,
              height = 1,
              space = 0.1)


hek_hic <- plotHicRectangle(
  params = p,
  zrange = c(0, 200),
  data = WT
)

HEK_bw <- readBigwig(
  nha9,
  chrom = p$chrom,
  chromstart = p$chromstart,
  chromend = p$chromend
)

median(HEK_bw$score)
max(HEK_bw$score)

HCT_bw <- readBigwig(
  nha9_hct,
  chrom = p$chrom,
  chromstart = p$chromstart,
  chromend = p$chromend
)

median(HCT_bw$score)
max(HCT_bw$score)

hek_track <- plotSignal(params = p, 
           y = ".05b",
           data = nha9,
           height = .1, 
           linecolor = "darkblue",
           fill = "darkblue",
           label = "NHA9", 
           range = c(0,250),
           fontsize = 6)
plotText(paste0(250, "-"),  
         x = as.numeric(hek_track$x) + as.numeric(hek_track$width) - .1,
         y = as.numeric(hek_track$y),
         fontsize = 4)


hct_hic <- plotHicRectangle(
  params = p,
  zrange = c(0, 100),
  y = p$y + p$height + .2,
  data = HCT
)
hct_track <- plotSignal(params = p, 
           y = ".05b",
           data = nha9_hct, 
           height = .1, 
           linecolor = "darkblue",
           fill = "darkblue",
           label = "NHA9",
           range = c(0,250),
           fontsize = 6)
plotText(paste0(250, "-"),  
         x = as.numeric(hct_track$x) + as.numeric(hct_track$width) - .1,
         y = as.numeric(hct_track$y),
         fontsize = 4)

plotGenes(
  params = p,
  height = 0.3,
  fontsize = 4,
  y = "0.01b"
)

plotGenomeLabel(
  params = p,
  length = p$width,
  y = "0.01b",
  scale = "bp",
  fontsize = 4
)
annoHeatmapLegend(
  plot = hek_hic,
  x = p$x + p$width + .05,
  y = p$y,
  width = p$space,
  height = p$height * 0.75,
  fontcolor = "black",
  fontsize = 4)

annoHeatmapLegend(
  plot = hct_hic,
  x = p$x + p$width + .05,
  y = hct_hic$y,
  width = p$space,
  height = p$height * 0.75,
  fontcolor = "black",
  fontsize = 4)


plotText("HEK",
         x = hek_hic$x,
         y = hek_hic$y, 
         just = c("top","left"),
         fontsize = 8)

plotText("HCT",
         x = hct_hic$x,
         y = hct_hic$y, 
         just = c("top","left"),
         fontsize = 8)

annoPixels(hek_hic, nha9_loops[37], type = "arrow")
annoPixels(hct_hic, nha9_loops[37], type = "arrow")

# hic example of just HCT nha9 loop ----
p <- pgParams(assembly = "hg38",
              
              ## Region
              chrom = seqnames1(nha9_loops)[168],
              chromstart = start1(nha9_loops)[168] - 100e3,
              chromend = end2(nha9_loops)[168] + 100e3,
              
              ## Hi-C parameters
              resolution = 10e3,
              #zrange = c(0, 300),
              norm = "SCALE",
              
              ## Default position
              x = 3,
              y = 0,
              width = 2,
              height = 1,
              space = 0.1)


hek_hic <- plotHicRectangle(
  params = p,
  zrange = c(0, 200),
  data = WT
)

HEK_bw <- readBigwig(
  nha9,
  chrom = p$chrom,
  chromstart = p$chromstart,
  chromend = p$chromend
)

median(HEK_bw$score)
max(HEK_bw$score)

HCT_bw <- readBigwig(
  nha9_hct,
  chrom = p$chrom,
  chromstart = p$chromstart,
  chromend = p$chromend
)

median(HCT_bw$score)
max(HCT_bw$score)

hek_track <- plotSignal(params = p, 
           y = ".05b",
           data = nha9,
           height = .1, 
           linecolor = "darkblue",
           fill = "darkblue",
           label = "NHA9", 
           range = c(0,130),
           fontsize = 6)

plotText(paste0(130, "-"),  
         x = as.numeric(hek_track$x) + as.numeric(hek_track$width) - .1,
         y = as.numeric(hek_track$y),
         fontsize = 4)

hct_hic <- plotHicRectangle(
  params = p,
  zrange = c(0, 100),
  y = p$y + p$height + .2,
  data = HCT
)
hct_track <- plotSignal(params = p, 
           y = ".05b",
           data = nha9_hct, 
           height = .1, 
           linecolor = "darkblue",
           fill = "darkblue",
           label = "NHA9",
           range = c(0,130),
           fontsize = 6)

plotText(paste0(130, "-"),  
         x = as.numeric(hct_track$x) + as.numeric(hct_track$width) - .1,
         y = as.numeric(hct_track$y),
         fontsize = 4)

plotGenes(
  params = p,
  height = 0.3,
  fontsize = 4,
  y = "0.01b"
)

plotGenomeLabel(
  params = p,
  length = p$width,
  y = "0.01b",
  scale = "bp",
  fontsize = 4
)
annoHeatmapLegend(
  plot = hek_hic,
  x = p$x + p$width + .05,
  y = p$y,
  width = p$space,
  height = p$height * 0.75,
  fontcolor = "black",
  fontsize = 4)

annoHeatmapLegend(
  plot = hct_hic,
  x = p$x + p$width + .05,
  y = hct_hic$y,
  width = p$space,
  height = p$height * 0.75,
  fontcolor = "black",
  fontsize = 4)


plotText("HEK",
         x = hek_hic$x,
         y = hek_hic$y, 
         just = c("top","left"),
         fontsize = 8)

plotText("HCT",
         x = hct_hic$x,
         y = hct_hic$y, 
         just = c("top","left"),
         fontsize = 8)

annoPixels(hek_hic, nha9_loops[168], type = "arrow")
annoPixels(hct_hic, nha9_loops[168], type = "arrow")

# hic example of shared; ----
p <- pgParams(assembly = "hg38",
              
              ## Region
              chrom = seqnames1(nha9_loops)[186],
              chromstart = start1(nha9_loops)[186] - 100e3,
              chromend = end2(nha9_loops)[186] + 100e3,
              
              ## Hi-C parameters
              resolution = 10e3,
              #zrange = c(0, 300),
              norm = "SCALE",
              
              ## Default position
              x = 5.5,
              y = 0,
              width = 2,
              height = 1,
              space = 0.1)


hek_hic <- plotHicRectangle(
  params = p,
  zrange = c(0, 200),
  data = WT
)

HEK_bw <- readBigwig(
  nha9,
  chrom = p$chrom,
  chromstart = p$chromstart,
  chromend = p$chromend
)

median(HEK_bw$score)
max(HEK_bw$score)

HCT_bw <- readBigwig(
  nha9_hct,
  chrom = p$chrom,
  chromstart = p$chromstart,
  chromend = p$chromend
)

median(HCT_bw$score)
max(HCT_bw$score)

hek_track <- plotSignal(params = p, 
           y = ".05b",
           data = nha9,
           height = .1, 
           linecolor = "darkblue",
           fill = "darkblue",
           label = "NHA9", 
           range = c(0,900),
           fontsize = 6)

plotText(paste0(900, "-"),  
         x = as.numeric(hek_track$x) + as.numeric(hek_track$width) - .1,
         y = as.numeric(hek_track$y),
         fontsize = 4)


hct_hic <- plotHicRectangle(
  params = p,
  zrange = c(0, 100),
  y = p$y + p$height + .2,
  data = HCT
)
hct_track<- plotSignal(params = p, 
           y = ".05b",
           data = nha9_hct, 
           height = .1, 
           linecolor = "darkblue",
           fill = "darkblue",
           label = "NHA9",
           range = c(0,300),
           fontsize = 6)

plotText(paste0(300, "-"),  
         x = as.numeric(hct_track$x) + as.numeric(hct_track$width) - .1,
         y = as.numeric(hct_track$y),
         fontsize = 4)

plotGenes(
  params = p,
  height = 0.3,
  fontsize = 4,
  y = "0.01b"
)

plotGenomeLabel(
  params = p,
  length = p$width,
  y = "0.01b",
  scale = "bp",
  fontsize = 4
)
annoHeatmapLegend(
  plot = hek_hic,
  x = p$x + p$width + .05,
  y = p$y,
  width = p$space,
  height = p$height * 0.75,
  fontcolor = "black",
  fontsize = 4)

annoHeatmapLegend(
  plot = hct_hic,
  x = p$x + p$width + .05,
  y = hct_hic$y,
  width = p$space,
  height = p$height * 0.75,
  fontcolor = "black",
  fontsize = 4)


plotText("HEK",
         x = hek_hic$x,
         y = hek_hic$y, 
         just = c("top","left"),
         fontsize = 8)

plotText("HCT",
         x = hct_hic$x,
         y = hct_hic$y, 
         just = c("top","left"),
         fontsize = 8)

annoPixels(hek_hic, nha9_loops[186], type = "arrow")
annoPixels(hct_hic, nha9_loops[186], type = "arrow")


#plot D ----
plotText("D", x= .1, y = 3, fontface = "bold")
ctcf_scatter <- readRDS("data/scatter_HEK_vs_HCT_loopEnrichment.RDS") 

plotGG(ctcf_scatter, x = .5, y = 3, height = 2, width = 2, just = c("left", "top"))
plotGG(
  plot = addXaxis(ctcf_scatter),
  x = .5, y = 3.15,
  width = 2, height = 2, just = c("left", "top")
)
plotGG(
  plot = addYaxis(ctcf_scatter, "scatter"),
  x = .40, y = 3, 
  width = 2, height = 2, just = c("left", "top")
)

plotText("Loop Strength in HCTs", x = .3, y= 4, rot = 90, fontsize = 8)
plotText("Loop Strength in HEKs", x = 1.5, y= 5.2, fontsize = 8)

plotText("A", x = 1.7, y = 4.75, fontsize = 6, fontface = "bold", fontcolor = "red")
plotText("B", x = .85, y = 3.45, fontsize = 6, fontface = "bold", fontcolor = "red")
plotText("C", x = 2.5, y = 3.6, fontsize = 6, fontface = "bold", fontcolor = "red")

#plot E----
box_anchors <- readRDS("data/nha9Enrichment_HEK_vs_HCT.rds")

plotText("E", x= 2.75, y = 3, fontface = "bold")

plotGG(box_anchors, x = 3, y = 3, height = 2, width = 2, just = c("left", "top"))
plotGG(
  plot = addXaxis(box_anchors),
  x = 3, y = 3.15,
  width = 2, height = 2, just = c("left", "top")
)
plotGG(
  plot = addYaxis(box_anchors, "density"),
  x = 2.8, y = 3, 
  width = 2, height = 2, just = c("left", "top")
)
plotText("NHA9 counts, log2(HCT/HEK)", x = 4 , y =5.2, just = "center", fontsize = 6)
plotText("Density", x = 2.7 , y =4, rot = 90, fontsize = 8)
plotText("NHA9 Loop anchors in:", x= 4, y = 3, fontsize = 8)
plotText("HEK", x= 3.7, y = 3.2, fontsize = 6, fontcolor = "#619CFF")
plotText("HCT", x= 4.5, y = 3.15, fontsize = 6, fontcolor = "#F8766D")
#plot F----

plotText("F", x= 5.25, y = 3, fontface = "bold")

box_anchors <- readRDS("data/geneEnrichment_HEK_vs_HCT.rds")
  
plotGG(box_anchors, x = 5.5, y = 3, height = 2, width = 2, just = c("left", "top"))
plotGG(
  plot = addXaxis(box_anchors),
  x = 5.5, y = 3.15,
  width = 2, height = 2, just = c("left", "top")
)
 
plotGG(
  plot = addYaxis(box_anchors, "boxplot"),
  x = 5.25, y = 3,
  width = 2, height = 2, just = c("left", "top")
)       

plotText("Cell Type", x = 6.5 , y =5.2, just = "center", fontsize = 8)
plotText("Gene Expression log2(HCT/HEK)", x = 5.2, y =4, rot = 90, fontsize = 8)


dev.off()