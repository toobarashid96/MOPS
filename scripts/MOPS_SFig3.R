#Supplemental Fig 3- CTCF imaging quantification 

library(plotgardener)
source("scripts/theme_pg.R")

pdf("plots/MOPS_SFig3.pdf", width = 1.75, height = 2.5)
pageCreate(showGuides = FALSE, width = 1.75, height = 2.5)

#image quantification

ctcf_entropy_bar <- readRDS("data/ctcf_entropy_bar.rds")

plotGG(ctcf_entropy_bar, x = .5, y = .5,
       height = 1.5, width = 1, 
       just = c("top", "left"))

plotGG(
  plot = addYaxis(ctcf_entropy_bar, "boxplot"),
  x = .4, y = .5,
  width =1, height = 1.5, just = c("left", "top")
)

plotGG(
  plot = addXaxis(ctcf_entropy_bar),
  x = .5, y = .7,
  width = 1, height = 1.5, just = c("left", "top")
)

plotText(x=1,y = .35,label = "CTCF Degron", fontsize = 8, just = "center")
plotText(x=.3,y = 1.05,label = "Entropy",rot = 90, fontsize = 8)

plotSegments(x0 = .75, x1 = 1.25, y0 = .75, y1 = .75)
plotText("n.s.", x = 1, y = .65, just = "center", fontsize = 8)

dev.off()