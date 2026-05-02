# MOPS figure 1
# NHA9 forms phase-seperation driven loops in HCT116 cells 

library(plotgardener)
library(mariner)
source("scripts/theme_pg.R")

pdf("plots/MOPS_Fig1.pdf", width = 8, height = 4.5)
pageCreate(showGuides = FALSE, width = 7.5, height = 4)

#panel A- example region showing CTCF and NHA9 loops + signal tracks----
#HCT116-CTCF degron +/- nha9 cell line used 

parental <- "data/hic/condition/output/MOPS_HCT_CTCFparental_Control_0h/MOPS_HCT_CTCFparental_Control_0h_inter_30.hic"
nha9 <- "data/hic/condition/output/MOPS_HCT_CTCFNHA9_Control_0h/MOPS_HCT_CTCFNHA9_Control_0h_inter_30.hic"

nha9_signal <- "data/processed/20231031_cnr/output/mergeSignal/MOPS_HCT116_CTCF_DMSO_3hr_NHA9.bw"
ctcf_signal <- "data/encode/ENCFF469NQU.bigWig"
h3k27ac_signal <- "data/processed/20231031_cnr/output/mergeSignal/MOPS_HCT116_CTCF_DMSO_3hr_H3K27ac.bw"

loop <- readRDS("data/nha9_loops.rds")[1] 

plotText("A", x= 0, y = 0, fontface = "bold")

# plot --------------------------------------------------------------------

p <- pgParams(assembly = "hg38",
              
              ## Region of loop
              chrom = seqnames1(loop),
              chromstart = start1(loop) - 300e3,
              chromend = end2(loop) + 150e3,
              
              ## Hi-C parameters
              resolution = 10e3,
              norm = "KR",
              
              ## Default position
              x = 0.1,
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

plotText("CTCF Loop", fontsize = 8, plot = parental_hic, x = .45, y = .4)

plotSegments(
  x0 = .45, y0 = 0.5, x1 = .45, y1 = .75,
  arrow = arrow(type = "closed", length = unit(.1, "inches")), fill = "black"
)


dat <- readHic(file = nha9, params = p)
Z = quantile(dat$counts[dat$counts > 0], .90)

nha9_hic <- plotHicRectangle(
  params = p,
  y = p$y + p$height + .05,
  zrange = c(0, Z),
  data = nha9
)

plotText("NHA9 Loops", fontsize = 8, plot = parental_hic, x = 1.55, y = 1.35)

plotSegments(
  x0 = 1.55, y0 = 1.45, x1 = 1.55, y1 = 1.7,
  arrow = arrow(type = "closed", length = unit(.1, "inches")), fill = "black"
)

plotSegments(
  x0 = 1.35, y0 = 1.60, x1 = 1.35, y1 = 1.85,
  arrow = arrow(type = "closed", length = unit(.1, "inches")), fill = "black"
)

plotSegments(
  x0 = 1.75, y0 = 1.60, x1 = 1.75, y1 = 1.85,
  arrow = arrow(type = "closed", length = unit(.1, "inches")), fill = "black"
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

ctcf_track <- plotSignal(params = p, 
           y = ".1b",
           data = ctcf_signal, 
           height = .25, 
           linecolor = "darkblue",
           fill = "darkblue",
           label = "CTCF (HCT116)",
           range = c(0.1,378), 
           fontsize = 6)


plotText(paste0(max(readBigwig(nha9_signal, params = p)$score), "-"),  
         x = as.numeric(nha9_track$x) + as.numeric(nha9_track$width) - .1,
         y = as.numeric(nha9_track$y),
        fontsize = 4)

plotText(paste0(max(readBigwig(h3k27ac_signal, params = p)$score), "-"), 
         x = as.numeric(h3k_track$x) + as.numeric(h3k_track$width) - .1,
         y = as.numeric(h3k_track$y),
         fontsize = 4)

plotText(paste0(round(max(readBigwig(ctcf_signal, params = p)$score),1), "-"), 
         x = as.numeric(ctcf_track$x) + as.numeric(ctcf_track$width) - .1 ,
         y = as.numeric(ctcf_track$y),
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
  scale = "Kb",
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








#panel B - MA plot  ------
#plot -----------------------
plotText("B", x= 2.65, y = 0, fontface = "bold")

res_gg <- readRDS("data/nha9_vs_parental_maPlot.RDS")

plotGG(
  res_gg,
  x = 2.9,
  y = .1,
  width = 2.5,
  height = 2
)

plotGG(
  plot = addYaxis(res_gg, "scatter"),
  x = 2.75, y = .1,
  width =2.5, height = 2, just = c("left", "top")
)

plotGG(
  plot = addXaxis(res_gg),
  x = 2.9, y = .25,
  width =2.5, height = 2, just = c("left", "top")
)

plotText("109", x = 4.15, y = .3, fontcolor = "#F8766D", fontsize = 9)
plotText("Gained Loops", x = 4, y = .4, fontcolor = "#F8766D", fontsize = 9)

plotText("33", x = 4.15, y = 1.5, fontcolor = "#619CFF", fontsize = 9)
plotText("Lost Loops", x = 4, y = 1.6, fontcolor = "#619CFF", fontsize = 9)

plotText(x=4.15,y = 2.3,label = "mean of normalized counts",just = "center", fontsize = 8)
plotText(x=2.7,y = 1.1,label = "Hi-C Contact log2FC (+/- NHA9)",rot = 90, fontsize = 8)


library(mariner)
library(stringr)
library(data.table)
   
   











#panel C - APA plots ------
#plot-------
parental_nha9loops_dmso <- readRDS("data/APA/parental_nha9loops_dmso.rds")
nha9_nha9loops_dmso <- readRDS("data/APA/nha9_nha9loops_dmso")

#nha9 loops
plotText("C", x= 2.65, y = 2.6, fontface = "bold")
scale <- c(0, max(nha9_nha9loops_dmso, parental_nha9loops_dmso))
plotMatrix(parental_nha9loops_dmso,x = 3.1, y = 2.75, height = 1, width = 1, zrange = scale)
plotMatrix(nha9_nha9loops_dmso,x = 4.3, y = 2.75, height = 1, width = 1, zrange = scale)

plotText("NHA9 Loops", x = 2.9, y = 3.25, rot = 90, fontsize = 8)
plotText(" - NHA9", x = 3.6, y = 2.65, fontsize = 8)
plotText(" + NHA9", x = 4.8, y = 2.65, fontsize = 8)



#panel D - density plots -----
#plot----
h3k_dens_plot <- readRDS("data/h3k27ac_enrich_nha9_vs_ctcf_anchors.RDS")
nha9_dens_plot <- readRDS("data/nha9_enrich_nha9_vs_ctcf_anchors.RDS")
h3k_wilcox <- readRDS("data/wilcox_h3k27ac_enrich_nha9_vs_ctcf_anchors.RDS")
nha9_wilcox <- readRDS("data/wilcox_nha9_enrich_nha9_vs_ctcf_anchors.RDS")
gene_dens_plot <- readRDS("data/upGene_enrich_nha9_vs_ctcf_anchors.RDS")
geneExp_wilcox <- readRDS("data/wilcox_geneExp_enrich_nha9_vs_ctcf_anchors.RDS")

  #nha9 plot-----
  plotText("D", x= 5.75, y = 0, fontface = "bold")
  plotGG(
    nha9_dens_plot,
    x = 6,
    y = .1,
    width = 1.5,
    height = 1,
    just = c("left", "top")
  )
  plotGG(
    plot = addXaxis(nha9_dens_plot),
    x = 6, y = .25,
    width = 1.5, height = 1, just = c("left", "top")
  )
  
  plotGG(
    plot = addYaxis(nha9_dens_plot, "density"),
    x = 5.9, y = .1,
    width = 1.5, height = 1, just = c("left", "top")
  )
  
  plotSegments(x0 = 6.45, y0 = .1, x1 = 6.75, y1 = .1, linecolor = "gray")
  plotText(signif(nha9_wilcox$p.value, 3), fontsize = 5,
           x = 6.6, y = .05)
  plotText("CTCF", x= 6.2, y = .25, fontsize = 6, fontcolor = "#F8766D")
  plotText("NHA9", x= 7, y = .75, fontsize = 6, fontcolor = "#619CFF")
  plotText(x=6.75,y = 1.3,label = "NHA9 Reads at Anchors",just = "center", fontsize = 7)
  plotText(x=5.75,y = .6,label = "Density",rot = 90, fontsize = 7)

  
 
  #h3k27 plot-----
  plotText("E", x= 5.75, y = 1.35, fontface = "bold")
  plotGG(
    h3k_dens_plot,
    x = 6,
    y = 1.5,
    width = 1.5,
    height = 1,
    just = c("left", "top")
  )
  
  plotGG(
    plot = addXaxis(h3k_dens_plot),
    x = 6, y = 1.65,
    width = 1.5, height = 1, just = c("left", "top")
  )
  
  plotGG(
    plot = addYaxis(h3k_dens_plot, "density"),
    x = 5.8, y = 1.5,
    width = 1.5, height = 1, just = c("left", "top")
  )
  
  plotSegments(x0 = 6.55, y0 = 1.5, x1 = 6.9, y1 = 1.5, linecolor = "gray")
  plotText(signif(h3k_wilcox$p.value, 3), fontsize = 5,
           x = 6.725, y = 1.45)
  plotText("CTCF", x= 6.28, y = 1.65, fontsize = 6, fontcolor = "#F8766D")
  plotText("NHA9", x= 7.25, y = 2.1, fontsize = 6, fontcolor = "#619CFF")
  plotText(x=6.75,y = 2.7,label = "H3K27ac Reads at Anchors",just = "center", fontsize = 7)
  plotText(x=5.65,y = 2,label = "Density",rot = 90, fontsize = 7)  

   
  #third (rna) plot----
  plotText("F", x= 5.75, y = 2.8, fontface = "bold")
  plotGG(
    gene_dens_plot,
    x = 6,
    y = 2.9,
    width = 1.5,
    height = 1,
    just = c("left", "top")
  )
  
  plotGG(
    plot = addXaxis(gene_dens_plot),
    x = 6, y = 3.05,
    width = 1.5, height = 1, just = c("left", "top")
  )
  
  plotGG(
    plot = addYaxis(gene_dens_plot,"density"),
    x = 5.75, y = 2.9,
    width = 1.5, height = 1, just = c("left", "top")
  )
  
  plotSegments(x0 = 6.65, y0 = 2.88, x1 = 6.90, y1 = 2.88, linecolor = "gray")
  plotText(signif(geneExp_wilcox$p.value, 3), fontsize = 5,
           x = 6.79, y = 2.83)
  plotText("CTCF", x= 6.5, y = 3.05, fontsize = 6, fontcolor = "#F8766D")
  plotText("NHA9", x= 7.1, y = 3.55, fontsize = 6, fontcolor = "#619CFF")

  plotText(x=6.75,y = 4.1,label = "Log2Fold Change of Genes at Anchors",just = "center", fontsize = 7)
  plotText(x=5.65,y = 3.4,label = "Density",rot = 90, fontsize = 7)
dev.off()