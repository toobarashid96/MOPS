# MOPS Figure 4 
 
library(plotgardener)
library(InteractionSet)
source("scripts/theme_pg.R")

pdf("plots/MOPS_Fig4.pdf", width = 9.5, height = 5.5)
pageCreate(showGuides = FALSE, width = 9.5, height = 5.5)

#ctcf restricts
#plot A----
plotText("A", x= .1, y = .1, fontface = "bold")

res_gg <- readRDS("data/allLoopctcfDegron_maPlot.RDS")
plotGG(res_gg, x = .3, y = .3, height = 2.5, width = 2.5, just = c("left", "top"))

#plotGG(
#    plot = addYaxis(res_gg, "scatter"),
#    x = 3.25, y = .2,
#    width =1.5, height = 2, just = c("left", "top")
#  )
#  
# plotGG(
#   plot = addXaxis(res_gg),
#   x = 5.75, y = .35,
#   width =1.5, height = 2, just = c("left", "top")
# )

#plotText(x= 4.1,y = 2.4,label = "mean of normalized counts",just = "center", fontsize = 8)
#plotText(x=3.2,y = 1.2,label = "Hi-C Contact log2FC (Auxin/DMSO)",rot = 90, fontsize = 8)

plotText("CTCF Loops", x= 2, y = .3, fontsize = 6, fontcolor = "#619CFF", just = "left")
plotText("NHA9 Loops", x= 2, y = .4, fontsize = 6, fontcolor = "#F8766D", just = "left")
plotText("NHA9 Loops (Restricted)", x= 2, y = .5, fontsize = 6, fontcolor = "#B3D89C", just = "left")



#plot B-----
plotText("B", x= .1, y = 3, fontface = "bold")

dens_gg <- readRDS("data/gainedLoop_length_dens.rds")
plotGG(dens_gg, x = .75, y = 3.1, height = 1.75, width = 2, just = c("left", "top"))

plotGG(
   plot = addYaxis(dens_gg, "density"),
   x = .4, y = 3,
   width =2, height = 1.75, just = c("left", "top")
 )

plotGG(
  plot = addXaxis(dens_gg),
  x = .75, y = 3.3,
  width =2, height = 1.75, just = c("left", "top")
)

plotText(x= 1.75,y = 5.15,label = "Loop Length",just = "center", fontsize = 8)
plotText(x=.3,y = 4,label = "Density",rot = 90, fontsize = 8)

plotText("NHA9 Loops", x= 1.15, y = 3.5, fontsize = 6, fontcolor = "#F8766D", just = "left")
plotText("NHA9 Loops (Restricted)", x= 1.75, y = 4.25, fontsize = 6, fontcolor = "#B3D89C", just = "left")


# #plot C-----
# plotText("C", x= .1, y = 5.3, fontface = "bold")
# bam_gg <- readRDS("data/gainedLoop_auxin_bamCounts_dens.rds")
# 
# plotGG(bam_gg, x = .75, y = 5.3, height = 1.75, width = 2, just = c("left", "top"))
# 
# plotGG(
#   plot = addYaxis(bam_gg, "density"),
#   x = .4, y = 5.2,
#   width =2, height = 1.75, just = c("left", "top")
# )
# 
# plotGG(
#   plot = addXaxis(bam_gg),
#   x = .75, y = 5.5,
#   width =2, height = 1.75, just = c("left", "top")
# )
# 
# plotText(x= 1.75,y = 7.3,label = "CTCF Reads within Loops",just = "center", fontsize = 8)
# plotText(x=.3,y = 6.25,label = "Density",rot = 90, fontsize = 8)
# 
# plotText("NHA9 Loops", x= 1.15, y = 5.75, fontsize = 6, fontcolor = "#F8766D", just = "left")
# plotText("NHA9 Loops (Restricted)", x= 1.65, y = 6.15, fontsize = 6, fontcolor = "#B3D89C", just = "left")


# region showing gained NHA9 loop after -/+ auxin in the CTCF degron 
#plot D----
plotText("C", x= 3.25, y = .1, fontface = "bold")
# FOR CTCF DEGRON ----------
nha9 <- "data/hic/condition/output/MOPS_HCT_CTCFNHA9_Control_0h/MOPS_HCT_CTCFNHA9_Control_0h_inter_30.hic"
nha9_auxin <- "data/hic/condition/output/MOPS_HCT_CTCFNHA9_5PhIAA_3h/MOPS_HCT_CTCFNHA9_5PhIAA_3h_inter_30.hic" 

parent <- "data/hic/condition/output/MOPS_HCT_CTCFparental_Control_0h/MOPS_HCT_CTCFparental_Control_0h_inter_30.hic"
parent_auxin <- "data/hic/condition/output/MOPS_HCT_CTCFparental_5PhIAA_3h/MOPS_HCT_CTCFparental_5PhIAA_3h_inter_30.hic"

nha9_signal <- "data/processed/20231031_cnr/output/mergeSignal/MOPS_HCT116_CTCF_DMSO_3hr_NHA9.bw"  
ctcf_signal <- "data/encode/ENCFF469NQU.bigWig"


pixels <- readRDS("data/CTCF_degron_all_loops.rds")
loops <- interactions(pixels)

gained_loops <- loops[loops$log2FoldChange > 1 & loops$padj < .1,]

loop <- gained_loops[3]   

#plot 
p <- pgParams(assembly = "hg38",
              
              ## Region of loop
              chrom = seqnames1(loop),
              chromstart = start1(loop) - 300e3,
              chromend = end2(loop) + 300e3,
              
              ## Hi-C parameters
              resolution = 10e3,
              #zrange = c(0, 150),
              norm = "SCALE",
              
              ## Default position
              x = 3.5,
              y = 0.3,
              width = 2.5,
              height = 0.75,
              space = 0.1)

#plot nha9----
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
  y = ".1b",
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


plotText("+CTCF +NHA9",
         x = nha9_hic$x,
         y = nha9_hic$y, 
         just = c("top","left"),
         fontsize = 10)

plotText("-CTCF +NHA9",
         x = auxin_hic$x,
         y = auxin_hic$y, 
         just = c("top","left"),
         fontsize = 10)


#plot parental---


dat <- readHic(file = parent, params = p)
Z = quantile(dat$counts[dat$counts > 0], .90)

parent_hic <- plotHicRectangle(
  params = p,
  zrange = c(0, Z),
  y = ".1b",
  data = parent
)

dat <- readHic(file = parent_auxin, params = p)
Z = quantile(dat$counts[dat$counts > 0], .90)

parent_auxin_hic <- plotHicRectangle(
  params = p,
  zrange = c(0, Z),
  y = ".1b",
  data = parent_auxin
)

annoHeatmapLegend(
  plot = parent_hic,
  x = p$x + p$width + .1,
  y = parent_hic$y,
  width = p$space,
  height = p$height * 0.75,
  fontcolor = "black")

annoHeatmapLegend(
  plot = parent_auxin_hic,
  x = p$x + p$width + .1,
  y = parent_auxin_hic$y,
  width = p$space,
  height = p$height * 0.75,
  fontcolor = "black")


plotText("+CTCF - NHA9",
         x = parent_hic$x,
         y = parent_hic$y, 
         just = c("top","left"),
         fontsize = 10)

plotText("-CTCF -NHA9",
         x = parent_auxin_hic$x,
         y = parent_auxin_hic$y, 
         just = c("top","left"),
         fontsize = 10)

plotSignal(params = p, 
           y = ".1b",
           data = nha9_signal,
           height = .25, 
           linecolor = "darkblue",
           fill = "darkblue",
           range = c(0,75),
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


annoPixels(plot = nha9_hic, data = loop, type = "box")
annoPixels(plot = auxin_hic, data = loop, type = "box")

annoPixels(plot = parent_hic, data = loop, type = "box")
annoPixels(plot = parent_auxin_hic, data = loop, type = "box")

#add highlights for gained loops 
annoHighlight(plot = nha9_hic, chrom = seqnames1(loop), chromstart = start1(loop) - 5e3, chromend = end1(loop) + 5e3,
              height = 4.5, y = .3)

annoHighlight(plot = nha9_hic, chrom = seqnames1(loop), chromstart = start2(loop) - 5e3, chromend = end2(loop) + 5e3,
              height = 4.5, y = .3)

#plot c----
plotText("D", x= 6.5, y = .1, fontface = "bold")
library(png)
diagram <- readPNG("plots/fig4Diagram.png")
plotRaster(diagram, x = 6.75, y = .3, height = 2, width = 3, just = c("top","left"))

#same loop
dmso_same_norm <- readRDS("data/APA_nha9pair_sameLoop_dmso.rds")
auxin_same_norm <- readRDS("data/APA_nha9pair_sameLoop_auxin.rds")
scale <- c(min(dmso_same_norm,auxin_same_norm), max(dmso_same_norm,auxin_same_norm))
#dmso
dmso_same <- plotMatrix(dmso_same_norm, height = 1, width = 1, x = 7, y = 2.75, zrange = scale)
#auxin
plotMatrix(auxin_same_norm, height = 1, width = 1, x = 7, y = 3.85, zrange = scale)

annoHeatmapLegend(dmso_same, orientation = "h", height = .1, width = 1, 
                  x = 7, y = 4.95)
#diff loop
dmso_diff_norm <- readRDS("data/APA_nha9pair_diffLoop_dmso.rds")
auxin_diff_norm <- readRDS("data/APA_nha9pair_diffLoop_auxin.rds")

scale <- c(min(dmso_diff_norm,auxin_diff_norm), max(dmso_diff_norm,auxin_diff_norm))
#dmso
dmso_diff <- plotMatrix(dmso_diff_norm, height = 1, width = 1, x = 8.1, y = 2.75, zrange = scale)
#auxin
plotMatrix(auxin_diff_norm, height = 1, width = 1, x = 8.1, y = 3.85, zrange = scale)

annoHeatmapLegend(dmso_diff, orientation = "h", height = .1, width = 1, 
                  x = 8.1, y = 4.95)
plotText("DMSO", x = 6.8, y = 3.25, rot = "90")
plotText("AUXIN", x = 6.8, y = 4.35, rot = "90")
plotText("Intra", x = 7.5, y = 2.6)
plotText("Inter", x = 8.6, y = 2.6)

dev.off()