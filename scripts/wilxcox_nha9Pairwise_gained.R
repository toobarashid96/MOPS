#wilcox for different domain pairwise nha9 interactions 

mat <- readRDS("data/Mats_nha9pairsInDiffLoop.rds")

auxin <- mat[9:13,9:13,1:2] |> as.numeric()
dmso <- mat[9:13,9:13,3:4] |> as.numeric()

wilcox.test(auxin, dmso)

median(auxin)/median(dmso)

