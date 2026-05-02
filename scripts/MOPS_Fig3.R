# MOPS Figure 3 
library(plotgardener)
source("scripts/theme_pg.R")

pdf("plots/MOPS_Fig3.pdf", width = 6, height = 4)
pageCreate(showGuides = FALSE, width = 5.5, height = 4)

#figure 3- CTCF is not required for nha9 looping
#plot A----
plotText("A", x= .1, y = .1, fontface = "bold")
# region showing CTCF and NHA9 loop +/- auxin

# FOR CTCF DEGRON ----------
nha9 <- "data/hic/condition/output/MOPS_HCT_CTCFNHA9_Control_0h/MOPS_HCT_CTCFNHA9_Control_0h_inter_30.hic"
nha9_auxin <- "data/hic/condition/output/MOPS_HCT_CTCFNHA9_5PhIAA_3h/MOPS_HCT_CTCFNHA9_5PhIAA_3h_inter_30.hic" 

nha9_signal <- "data/processed/20231031_cnr/output/mergeSignal/MOPS_HCT116_CTCF_DMSO_3hr_NHA9.bw"  
ctcf_signal <- "data/encode/ENCFF469NQU.bigWig"

loop <- readRDS("data/nha9_loops.rds")[1]   

#plot 
p <- pgParams(assembly = "hg38",
              
              ## Region of loop
              chrom = seqnames1(loop),
              chromstart = start1(loop) - 300e3,
              chromend = end2(loop) + 150e3,
              
              ## Hi-C parameters
              resolution = 10e3,
              #zrange = c(0, 150),
              norm = "KR",
              
              ## Default position
              x = 0.2,
              y = 0.2,
              width = 2.5,
              height = 1,
              space = 0.1)


dat <- readHic(file = nha9, params = p)
Z = quantile(dat$counts[dat$counts > 0], .90)

nha9_hic <- plotHicRectangle(
  params = p,
  zrange = c(0, Z),
  data = nha9
)

dat <- readHic(file = nha9_auxin, params = p)
Z = quantile(dat$counts[dat$counts > 0], .90)

auxin_hic <- plotHicRectangle(
  params = p,
  zrange = c(0, Z),
  y = p$y + p$height + .1,
  data = nha9_auxin
)

annoHeatmapLegend(
  plot = nha9_hic,
  x = p$x + p$width + .1,
  y = nha9_hic$y,
  width = p$space,
  height = p$height * 0.75,
  fontcolor = "black")

annoHeatmapLegend(
  plot = auxin_hic,
  x = p$x + p$width + .1,
  y = auxin_hic$y,
  width = p$space,
  height = p$height * 0.75,
  fontcolor = "black")

plotSignal(params = p, 
           y = ".1b",
           data = nha9_signal,
           height = .25, 
           linecolor = "darkblue",
           fill = "darkblue",
           label = "NHA9", 
           fontsize = 8)

plotSignal(params = p, 
           y = ".1b",
           data = ctcf_signal, 
           height = .25, 
           linecolor = "darkblue",
           fill = "darkblue",
           label = "CTCF",
           fontsize = 8)

plotGenes(
  params = p,
  height = 0.3,
  y = "0.1b"
)

plotGenomeLabel(
  params = p,
  length = p$width,
  y = "0.1b",
  scale = "Kb"
)

plotText("HCT116 + NHA9",
         x = nha9_hic$x,
         y = nha9_hic$y, 
         just = c("top","left"),
         fontsize = 10)

plotText("HCT116 + NHA9 + AUXIN",
         x = auxin_hic$x,
         y = auxin_hic$y, 
         just = c("top","left"),
         fontsize = 10)


 #plot B----
plotText("B", x= 3.1, y = .1, fontface = "bold")
# APA plots of ctcf vs nha9 loops +/- auxin
nha9_ctcf_ctcfloops_dmso <- readRDS("data/APA/nha9_ctcf_ctcfloops_dmso.rds")
nha9_ctcf_ctcfloops_auxin <- readRDS("data/APA/nha9_ctcf_ctcfloops_auxin.rds")
nha9_ctcf_nha9loops_dmso <- readRDS("data/APA/nha9_ctcf_nha9loops_dmso.rds")
nha9_ctcf_nha9loops_auxin <- readRDS("data/APA/nha9_ctcf_nha9loops_auxin.rds")

#ctcf loops
scale <- c(0, max(nha9_ctcf_ctcfloops_dmso, nha9_ctcf_ctcfloops_auxin))
plotMatrix(nha9_ctcf_ctcfloops_dmso, x = 3.26, y = .3, height = .75, width = .75, zrange = scale)
plotMatrix(nha9_ctcf_ctcfloops_auxin, x = 3.26, y = 1.2, height = .75, width = .75, zrange = scale)

#nha9 loops
scale <- c(0, max(nha9_ctcf_nha9loops_dmso, nha9_ctcf_nha9loops_auxin))
plotMatrix(nha9_ctcf_nha9loops_dmso, x = 4.16, y = .3, height = .75, width = .75, zrange = scale)
plotMatrix(nha9_ctcf_nha9loops_auxin, x = 4.16, y = 1.2, height = .75, width = .75, zrange = scale)

#label 
plotText("CTCF Loops", x = 3.26, y = .2, fontsize = 10, just = "left")
plotText("NHA9 Loops", x = 4.16, y = .2, fontsize = 10, just = "left")
plotText("DMSO", x = 3.15, y = .675, rot = 90, fontsize = 10, just = "center")
plotText("AUXIN", x = 3.15, y = 1.575, rot = 90, fontsize = 10, just = "center")

#plot C----
# plotText("C", x= 5.5, y = .1, fontface = "bold")
# # ma plot of nha9 vs ctcf loops
# 
# res_gg_ctcf <- readRDS("data/ctcfDegron_MAplot.rds")
# ctcf_dens_plot <- readRDS("data/ctcfDegron_MAplot_density.rds")
# 
# 
# plotGG(res_gg_ctcf, x = 5.75, y = .2, height = 2, width = 1.5, just = c("left", "top"))
# 
# plotGG(ctcf_dens_plot, x = 7.25, y = .2, height = 2, width = .25, just = c("left", "top"))
# 
# plotGG(
#   plot = addYaxis(res_gg_ctcf, "scatter"),
#   x = 5.6, y = .2,
#   width =1.5, height = 2, just = c("left", "top")
# )
# 
# plotGG(
#   plot = addXaxis(res_gg_ctcf),
#   x = 5.75, y = .35,
#   width =1.5, height = 2, just = c("left", "top")
# )
# 
# plotText(x= 6.5,y = 2.4,label = "mean of normalized counts",just = "center", fontsize = 8)
# plotText(x=5.5,y = 1.2,label = "Hi-C Contact log2FC (Auxin/DMSO)",rot = 90, fontsize = 8)
# 
# plotText("CTCF Loops", x= 7, y = .2, fontsize = 6, fontcolor = "#619CFF")
# plotText("NHA9 Loops", x= 7, y = .3, fontsize = 6, fontcolor = "#F8766D")

#plot D----
#images of cells DMSO vs AUXIN showing CTCF & NHA9 
plotText("C", x= 3.1, y = 2.3, fontface = "bold")
image_ctcf <- png::readPNG("data/CTCFdegron_auxin_images.png")
plotRaster(image_ctcf, x =3.2, y = 2.3,
           height = 1.5, width = 1, 
           just = c("top", "left"))

#plot E----
#image quantification
plotText("D", x= 4.3, y = 2.3, fontface = "bold")
image_plot <- png::readPNG("data/ctcfDegron_entropy.png")
plotRaster(image_plot, x =4.3, y = 2.3,
           height = 1.5, width = 1, 
           just = c("top", "left"))
plotText("D", x= 4.3, y = 2.3, fontface = "bold")

dev.off()