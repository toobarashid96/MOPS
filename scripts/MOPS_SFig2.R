library(plotgardener)
source("scripts/theme_pg.R")

pdf("plots/MOPS_SFig2.pdf", width = 9, height = 2.5)
pageCreate(showGuides = FALSE, width = 9, height = 2.5)

#h3k27ac analysis 
plotText("A", fontface = "bold", x = .1, y = 0.1)
log2FC_h3k_dens <- readRDS("data/log2FC_h3k27ac_densPlot.rds")

plotGG(log2FC_h3k_dens, x = .35, y = .2, height = 1.75, width = 2, just = c("left", "top"))

plotGG(
  plot = addYaxis(log2FC_h3k_dens, "density"),
  x = .15, y = .2,
  width =2, height = 1.75, just = c("left", "top")
)

plotGG(
  plot = addXaxis(log2FC_h3k_dens),
  x = .35, y = .35,
  width = 2, height = 1.75, just = c("left", "top")
)

plotText(x= 1.2,y = 2.15,label = "Log2(NHA9/Parental)",just = "center", fontsize = 8)
plotText(x= 1.3,y = 2.3,label = "of H3K27ac Signal",just = "center", fontsize = 8)
plotText(x= .05,y = 1, label = "Density",rot = 90, fontsize = 8)


plotText("at", x= 1.3, y = .5, fontsize = 6, fontcolor = "#F8766D", just = "center")
plotText("CTCF", x= 1.2, y = .6, fontsize = 6, fontcolor = "#F8766D", just = "left")
plotText("Peaks", x= 1.2, y = .7, fontsize = 6, fontcolor = "#F8766D", just = "left")
plotText("at", x= 1.6, y = .9, fontsize = 6, fontcolor = "#00BFC4", just = "center")
plotText("NHA9 Peaks", x= 1.4, y = 1, fontsize = 6, fontcolor = "#00BFC4", just = "left")



plotText("B", fontface = "bold", x = 2.6, y = 0.1)
enh_rank_scatter <- readRDS("data/enh_rank_scatter.rds")

plotGG(enh_rank_scatter, x = 3.1, y = .2, height = 1.75, width = 2, just = c("left", "top"))

plotGG(
  plot = addYaxis(enh_rank_scatter, "scatter"),
  x = 2.8, y = .2,
  width =2, height = 1.75, just = c("left", "top")
)

plotGG(
  plot = addXaxis(enh_rank_scatter),
  x = 3.1, y = .4,
  width = 2, height = 1.75, just = c("left", "top")
)

plotText(x= 4.1, y = 2.25,label = "Rank",just = "center", fontsize = 8)
plotText(x= 2.7, y = 1, label = "H3K27ac Signal",rot = 90, fontsize = 8)
plotText("H3K27ac Peaks", x= 4.10, y = .5, fontsize = 6, fontcolor = "red", just = "left")
plotText("at", x= 4.45, y = .6, fontsize = 6, fontcolor = "red", just = "center")
plotText("NHA9 Binding Sites", x= 4.10, y = .7, fontsize = 6, fontcolor = "red", just = "left")

plotText("C", fontface = "bold", x = 5.5, y = 0.1)
enh_rank_density <- readRDS("data/enh_rank_density.rds")

plotGG(enh_rank_density, x = 6.15, y = .2, height = 1.75, width = 2, just = c("left", "top"))

plotGG(
  plot = addYaxis(enh_rank_density, "density"),
  x = 5.7, y = .2,
  width =2, height = 1.75, just = c("left", "top")
)

plotGG(
  plot = addXaxis(enh_rank_density),
  x = 6.15, y = .4,
  width = 2, height = 1.75, just = c("left", "top")
)

plotText(x= 7.25, y = 2.25,label = "Rank",just = "center", fontsize = 8)
plotText(x= 5.5, y = 1, label = "Density",rot = 90, fontsize = 8)

plotText("H3K27ac Peaks", x= 8.1, y = .5, fontsize = 6, fontcolor = "red", just = "left")
plotText("at", x= 8.35, y = .6, fontsize = 6, fontcolor = "red", just = "center")
plotText("NHA9 Binding Sites", x= 8.1, y = .7, fontsize = 6, fontcolor = "red", just = "left")

plotText("H3K27ac Peaks", x= 6.5, y = .2, fontsize = 6, fontcolor = "gray", just = "left")
plotText("NOT at", x= 6.75, y = .3, fontsize = 6, fontcolor = "gray", just = "center")
plotText("NHA9 Binding Sites", x= 6.5, y = .4, fontsize = 6, fontcolor = "gray", just = "left")

dev.off()