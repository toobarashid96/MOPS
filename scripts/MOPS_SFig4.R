#Supplemental Figure 4 - RAD21

pdf("plots/MOPS_SFig4.pdf", height = 3, width = 7)
pageCreate(showGuides = FALSE, width = 7, height = 3)
#MA plot
plotText("A", x= .1, y = .1, fontface = "bold")

res_gg <- readRDS("data/allLooprad21Degron_maPlot.rds")
plotGG(res_gg, x = .3, y = .3, height = 2.5, width = 2.5, just = c("left", "top"))

plotText("CTCF Loops", x= 2, y = .3, fontsize = 6, fontcolor = "#619CFF", just = "left")
plotText("NHA9 Loops", x= 2, y = .4, fontsize = 6, fontcolor = "#F8766D", just = "left")



#plot B----
#images of cells DMSO vs AUXIN showing CTCF & NHA9 
plotText("B", x= 3.1, y = .1, fontface = "bold")
image_dmso <- png::readPNG("data/rad21_dmso_3hr_003_merged_scalebar.png")
image_auxin <- png::readPNG("data/rad21_auxin_3hr_003_merged_scalebar.png")
plotRaster(image_dmso, x =3.3, y = .3,
           height = 1, width = 1, 
           just = c("top", "left"))

plotRaster(image_auxin, x =3.3, y = 1.35,
           height = 1, width = 1, 
           just = c("top", "left"))
plotText("DMSO", x = 3.2, y = .8, rot = 90, just = "center", fontsize = 12)
plotText("Auxin", x = 3.2, y = 1.85, rot = 90, just = "center", fontsize = 12)

plotText("RAD21", x = 4.15, y = .35, just = "center", fontsize = 6, fontcolor = "green", fontface = "bold")
plotText("NHA9", x = 4.15, y = .43, just = "center", fontsize = 6, fontcolor = "red", fontface = "bold")


#plot C----
#image quantification
plotText("C", x= 4.75, y = .1, fontface = "bold")
rad21_entropy_bar <- readRDS("data/rad21_entropy_bar.rds")

plotGG(rad21_entropy_bar, x = 5, y = .3,
       height = 2, width = 1.5, 
       just = c("top", "left"))

plotGG(
  plot = addYaxis(rad21_entropy_bar, "boxplot"),
  x = 4.9, y = .3,
  width =1.5, height = 2, just = c("left", "top")
)

plotGG(
  plot = addXaxis(rad21_entropy_bar),
  x = 5, y = .45,
  width = 1.5, height = 2, just = c("left", "top")
)

plotText(x=5.75,y = .2,label = "RAD21 Degron", fontsize = 10, just = "center")
plotText(x=4.8,y = 1.3,label = "Entropy", rot = 90, fontsize = 10)

plotSegments(x0 = 5.5, x1 = 6, y0 = .5, y1 = .5)
plotText("n.s.", x = 5.75, y = .4, just = "center", fontsize = 8)
dev.off()