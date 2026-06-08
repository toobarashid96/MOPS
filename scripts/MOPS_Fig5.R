#MOPS figure 5- RAD21 is required
pdf("plots/MOPS_Fig5.pdf", width = 8, height = 4.5)
pageCreate(showGuides = FALSE, width = 8, height = 4.5)
#plot A----
# region showing CTCF and NHA9 loop +/- auxin (show most weakened loop)
plotText("A", x= .1, y = .1, fontface = "bold")

# FOR RAD21 DEGRON ----------
nha9 <- "data/hic/condition/output/MOPS_HCT_RAD21NHA9_Control_0h/MOPS_HCT_RAD21NHA9_Control_0h_inter_30.hic"
nha9_auxin <- "data/hic/condition/output/MOPS_HCT_RAD21NHA9_5PhIAA_3h/MOPS_HCT_RAD21NHA9_5PhIAA_3h_inter_30.hic" 

nha9_signal <- "data/processed/20231031_cnr/output/mergeSignal/MOPS_HCT116_RAD21_DMSO_3hr_NHA9.bw"
rad21_signal <- "data/processed/chip/rad21/output/mergeSignal/MOPS_HCT116_RAD21-degron_NHA9_RAD21.bw"

loop <- readRDS("data/nha9_loops.rds")[37]   

#plot 
p <- pgParams(assembly = "hg38",
              
              ## Region of loop
              chrom = seqnames1(loop),
              chromstart = start1(loop) - 150e3,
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

nha9_track <- plotSignal(params = p, 
           y = ".1b",
           data = nha9_signal,
           height = .25, 
           linecolor = "darkblue",
           fill = "darkblue",
           label = "NHA9", 
           fontsize = 8)

rad21_track <- plotSignal(params = p, 
           y = ".1b",
           data = rad21_signal, 
           height = .25, 
           linecolor = "darkblue",
           fill = "darkblue",
           label = "RAD21",
           fontsize = 8)

plotText(paste0(max(readBigwig(nha9_signal, params = p)$score), "-"),  
         x = as.numeric(nha9_track$x) + as.numeric(nha9_track$width) - .1,
         y = as.numeric(nha9_track$y),
         fontsize = 4)

plotText(paste0(max(readBigwig(rad21_signal, params = p)$score), "-"),  
         x = as.numeric(rad21_track$x) + as.numeric(nha9_track$width) - .1,
         y = as.numeric(rad21_track$y),
         fontsize = 4)


plotGenes(
  params = p,
  height = 0.3,
  y = "0.1b"
)

plotGenomeLabel(
  params = p,
  length = p$width,
  y = "0.1b",
  scale = "bp"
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
# APA plots of ctcf vs nha9 loops +/- auxin

plotText("B", x= 3.1, y = .1, fontface = "bold")
# APA plots of ctcf vs nha9 loops +/- auxin
nha9_rad21_ctcfloops_dmso <- readRDS("data/APA/nha9_rad21_ctcfloops_dmso.rds")
nha9_rad21_ctcfloops_auxin <- readRDS("data/APA/nha9_rad21_ctcfloops_auxin.rds")
nha9_rad21_nha9loops_dmso <- readRDS("data/APA/nha9_rad21_nha9loops_dmso.rds")
nha9_rad21_nha9loops_auxin <- readRDS("data/APA/nha9_rad21_nha9loops_auxin.rds")

#ctcf loops
scale <- c(0, max(nha9_rad21_ctcfloops_dmso, nha9_rad21_ctcfloops_auxin))
plotMatrix(nha9_ctcf_ctcfloops_dmso, x = 3.26, y = .2, height = 1, width = 1, zrange = scale)
plotMatrix(nha9_ctcf_ctcfloops_auxin, x = 3.26, y = 1.3, height = 1, width = 1, zrange = scale)

#nha9 loops
scale <- c(0, max(nha9_rad21_nha9loops_dmso, nha9_rad21_nha9loops_auxin))
plotMatrix(nha9_rad21_nha9loops_dmso, x = 4.36, y = .2, height = 1, width = 1, zrange = scale)
plotMatrix(nha9_rad21_nha9loops_auxin, x = 4.36, y = 1.3, height = 1, width = 1, zrange = scale)

#label 
plotText("CTCF Loops", x = 3.76, y = .1, fontsize = 10)
plotText("NHA9 Loops", x = 4.86, y = .1, fontsize = 10)
plotText("DMSO", x = 3.2, y = .7, rot = 90, fontsize = 10)
plotText("AUXIN", x = 3.2, y = 1.8, rot = 90, fontsize = 10)

#plot C----
# distance decay plots
plotText("C", x= 5.5, y = .1, fontface = "bold")

scatter_length <- readRDS("data/rad21Degron_nha9loopLength_scatterplot.rds")


plotGG(scatter_length, x = 5.85, y = .2, height = 2, width = 1.5, just = c("left", "top"))


plotGG(
  plot = addYaxis(scatter_length, "scatter"),
  x = 5.6, y = .2,
  width =1.5, height = 2, just = c("left", "top")
)

plotGG(
  plot = addXaxis(scatter_length),
  x = 5.85, y = .35,
  width =1.5, height = 2, just = c("left", "top")
)

plotText(x= 6.5,y = 2.4,label = "Loop Size",just = "center", fontsize = 8)
plotText(x=5.5,y = 1.2,label = "Hi-C Contact log2(Auxin/DMSO)",rot = 90, fontsize = 8)

 
#plot D---- 

plotText("D", x= 3, y = 2.6, fontface = "bold")
barplot_anchor <- readRDS("data/RAD21_chip_barplot.rds")

plotGG(barplot_anchor, x = 3.3, y = 2.6, height =1.25, width = 2, just = c("left", "top"))


plotGG(
  plot = addYaxis(barplot_anchor, "scatter"),
  x = 3.1, y = 2.6,
  width = 2, height = 1.25, just = c("left", "top")
)

plotGG(
  plot = addXaxis(barplot_anchor),
  x = 3.3, y = 2.8,
  width =2, height = 1.25, just = c("left", "top")
)

plotText(x=2.9,y = 3.25,label = "Percent bound by RAD21",rot = 90, fontsize = 8)
plotText(x= 4.25,y = 4.1,label = "Loop Type",just = "center", fontsize = 8)
#plot E----

plotText("E", x= 5.5, y = 2.6, fontface = "bold")

rad21_dens_plot <- readRDS("data/RAD21_chip_densplot.rds")

plotGG(rad21_dens_plot, x = 5.85, y = 2.6, height =1.25, width = 2, just = c("left", "top"))

plotGG(
  plot = addYaxis(rad21_dens_plot, "density"),
  x = 5.65, y = 2.6,
  width = 2, height = 1.25, just = c("left", "top")
)

plotGG(
  plot = addXaxis(rad21_dens_plot),
  x = 5.85, y = 2.75,
  width =2, height = 1.25, just = c("left", "top")
)

plotText(x=5.5,y = 3.25,label = "Density",rot = 90, fontsize = 8)
plotText(x= 6.65,y = 4.1,label = "RAD21 bam counts",just = "center", fontsize = 8)

plotText("CTCF Loops", x= 7.2, y = 3, fontsize = 6, fontcolor = "#779ABB", just = "center")
plotText("NHA9 Loops", x= 6.2, y = 2.65, fontsize = 6, fontcolor = "#372554", just = "center")
dev.off()