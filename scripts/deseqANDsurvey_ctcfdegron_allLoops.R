# differential loops CTCFdegron +/- Auxin treatment 
# now looking at all loops! not just annotated loops 
#script identifies gained loops and surveys them 

# load libraries ----
library(data.table)
library(DESeq2)
library(InteractionSet)
library(plotgardener)
library(mariner)

#read in samplesheet and subsest
samples <- fread("data/HiC_full_samplesheet.txt")
subset_samples <- samples[grep("CTCFNHA9", samples$fullfilepath)]


loopFiles <- list.files(path=c("data/sip_loops/MOPS_HCT_CTCFNHA9_5PhIAA_3h_inter_30",
                               "data/sip_loops/MOPS_HCT_CTCFNHA9_Control_0h_inter_30"),
                        pattern="5kbLoops.txt",
                        full.names=TRUE,
                        recursive=TRUE)

# read in loops, convert to gInteractions, snap loops to 10kb, name loops by source 
loops <- 
  lapply(loopFiles, fread) |>
  lapply(as_ginteractions) |>
  lapply(snapToBins, binSize = 10e3) |>
  setNames(gsub("^.*loops/(.*)/5kb.*$", "\\1", loopFiles))

# mergePairs to reduce loop redunancy 
mergedLoops <- mergePairs(x=loops, radius=10e3, column="APScoreAvg") |>
  snapToBins(binSize = 10e3) #snap to 10kb after merge 
saveRDS(mergedLoops, "data/mergedLoops_CTCFNHA9_allLoops.rds")

pixels <- pullHicPixels(
  x=mergedLoops,
  files=subset_samples$fullfilepath,
  h5File = "data/loopCounts/All_ctcfLoopsCounts_ctcfdegron.h5",
  binSize=10e3,
  blockSize=100e6
)

colData_big <- cbind(colData(pixels), subset_samples)

colData_big$Condition <- colData_big$Condition |> 
  as.factor() |>
  forcats::fct_relevel(c("Control", "5PhIAA"))

#check they matchy in order
colnames(pixels) == rownames(colData_big)

dds <- DESeqDataSetFromMatrix(
  countData = counts(pixels),
  colData = colData_big,
  design = ~Bio_Rep + Condition
)

#sizeFactors to account for most loops being lost 
sizeFactors(dds) <- rep(1, ncol(dds))
dds <- DESeq(dds)
resultsNames(dds)

## Get shrunken results
res <- lfcShrink(
  dds,
  coef = "Condition_5PhIAA_vs_Control",
  type = "apeglm"
)

## Add to rowData of InteractionMatrix
rowData(pixels) <- cbind(rowData(pixels), res)

summary(res)

plotMA(res)

base::saveRDS(pixels, "data/CTCF_degron_all_loops.rds")

#identify gained loops 
pixels <- readRDS("data/CTCF_degron_all_loops.rds")
loops <- interactions(pixels)

gained_loops <- loops[loops$log2FoldChange > 1 & loops$padj < .1,]
saveRDS(gained_loops, "data/gained_loops_ctcfdegron.rds")

#look at the size of gained loops
gained_loops$length <- end2(gained_loops) - start1(gained_loops)

dataframe_size <- cbind(gained_loops$length, gained_loops$log2FoldChange)
colnames(dataframe_size) <- c("sizes", "log2FoldChange")

library(ggplot2)
scatter <- ggplot(dataframe_size, aes(x = sizes, y = log2FoldChange)) + 
  geom_point(size = 2) +
  geom_hline(yintercept = 0, col = "gray", linetype ="dashed") +
  geom_smooth(method = "lm", formula= y~x, se = FALSE) +
  scale_x_continuous(trans='log10') +
  theme_classic()

saveRDS(scatter, "data/scatter_ctcfdegron_gainedLoops_length.rds")

#are these loops bound by nha9?
gained_loops_gi <- GInteractions(anchor1 = anchors(gained_loops, "first"), 
                             anchor2 = anchors(gained_loops, "second"))

nha9_peaks <- plyranges::read_narrowpeaks("data/processed/20231031_cnr/output/peaks/MOPS_HCT116_CTCF_Auxin_3hr_NHA9_peaks.narrowPeak")
out <- linkOverlaps(gained_loops_gi, nha9_peaks, maxgap = 10000) 
gained_loop_withNHA9 <- gained_loops[unique(out$query),]
length(gained_loop_withNHA9)/length(gained_loops)

#survey the gained loops ----
library(plotgardener)

#sort 
loops <- gained_loops
parent_hic <- "data/hic/condition/output/MOPS_HCT_CTCFNHA9_Control_0h/MOPS_HCT_CTCFNHA9_Control_0h_inter_30.hic"
rad21_hic <- "data/hic/condition/output/MOPS_HCT_CTCFNHA9_5PhIAA_3h/MOPS_HCT_CTCFNHA9_5PhIAA_3h_inter_30.hic"

parent_dmso <- "data/hic/condition/output/MOPS_HCT_CTCFparental_Control_0h/MOPS_HCT_CTCFparental_Control_0h_inter_30.hic"
parent_auxin <- "data/hic/condition/output/MOPS_HCT_CTCFparental_5PhIAA_3h/MOPS_HCT_CTCFparental_5PhIAA_3h_inter_30.hic"


dmso_ctcf_signal <- "data/encode/ENCFF469NQU.bigWig"
dmso_nha9_signal <- "data/processed/20231031_cnr/output/mergeSignal/MOPS_HCT116_CTCF_DMSO_3hr_NHA9.bw"
dmso_h3k27ac_signal <- "data/processed/20231031_cnr/output/mergeSignal/MOPS_HCT116_CTCF_DMSO_3hr_H3K27ac.bw"

auxin_ctcf_signal <- "data/encode/ENCFF469NQU.bigWig"
auxin_nha9_signal <- "data/processed/20231031_cnr/output/mergeSignal/MOPS_HCT116_CTCF_Auxin_3hr_NHA9.bw"
auxin_h3k27ac_signal <- "data/processed/20231031_cnr/output/mergeSignal/MOPS_HCT116_CTCF_Auxin_3hr_H3K27ac.bw"


pdf("plots/surveyPlots_CTCFdegron_gainedLoops_parentalCompare.pdf", width = 12, height = 6)
for (i in 1:length(gained_loops)) {
  pageCreate(width = 10, height = 6, showGuides = FALSE)
  
  p <- pgParams(assembly = "hg38",
                
                ## Region
                chrom = seqnames1(loops)[i],
                chromstart = start1(loops)[i] - 250e3,
                chromend = end2(loops)[i] + 250e3,
                
                ## Hi-C parameters
                resolution = 10e3,
                #zrange = c(0, 100),
                norm = "SCALE",
                
                ## Default position
                x = 0.5,
                y = 0.5,
                width = 4,
                height = 2,
                space = 0.1)
  
  dat <- readHic(file = parent_hic, params = p)
  Z = quantile(dat$counts[dat$counts > 0], .90)
  
  parent_dmso_plot <- plotHicRectangle(
    params = p,
    data = parent_hic,
    zrange = c(0,Z)
  )
  
  dat <- readHic(file = parent_dmso, params = p)
  Z = quantile(dat$counts[dat$counts > 0], .90)
  
  parent_auxin_plot <- plotHicRectangle(
    params = p,
    y = 2.7,
    data = parent_dmso,
    zrange = c(0,Z)
  )
  
  
  
  dat <- readHic(file = parent_hic, params = p)
  Z = quantile(dat$counts[dat$counts > 0], .90)
  

  rad21_dmso_plot <- plotHicRectangle(
    params = p,
    data = parent_hic,
    zrange = c(0,Z),
    x = p$x + p$width +.5
  )
  
  
  dat <- readHic(file = rad21_hic, params = p)
  Z = quantile(dat$counts[dat$counts > 0], .90)
  
  
  rad21_auxin_plot <- plotHicRectangle(
    params = p,
    data = rad21_hic,
    zrange = c(0,Z),
    x = p$x + p$width +.5,
    y = 2.7
  )
  
  
  plotText(label = "Parental",
           x = .1, 
           y = .1,
           just = c("top", "left")
    
  )
  
  plotText(label = "NHA9",
           x = 5, 
           y = .1,
           just = c("top", "left")
           
  )
  
  plotText(
    label = "DMSO",
    x = parent_dmso_plot$x,
    y = parent_dmso_plot$y,
    just = c("left", "top")
  )
  plotText(
    label = "Auxin",
    x = parent_auxin_plot$x,
    y = parent_auxin_plot$y,
    just = c("left", "top")
  )
  

  plotText(
    label = "DMSO",
    x = rad21_dmso_plot$x,
    y = rad21_dmso_plot$y,
    just = c("left", "top")
  )
  
    plotText(
    label = "Auxin",
    x = rad21_auxin_plot$x,
    y = rad21_auxin_plot$y,
    just = c("left", "top")
  )

  
  annoPixels(plot = parent_dmso_plot, data = loops[i], type = "box")
  annoPixels(plot = rad21_dmso_plot, data = loops[i], type = "box")
  
  annoPixels(plot = parent_auxin_plot, data = loops[i], type = "box")
  annoPixels(plot = rad21_auxin_plot, data = loops[i], type = "box")

}
dev.off()
