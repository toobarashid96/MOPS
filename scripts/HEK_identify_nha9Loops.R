#this script determines which loops are bound by nha9 at both anchors in HEK cells 
#data from Ahn et al 2019

# load libraries ----
library(GenomicRanges)
library(plyranges)
library(InteractionSet)
library(data.table)
library(bamsignals)
library(DESeq2)
library(mariner)

#identify differential loops between WT and PS as putative NHA9 loops----

#load loops lists
loopFiles <- list.files(path="data/nature_ahn/sip_loops",
                        pattern="5kbLoops.txt",
                        full.names=TRUE,
                        recursive=TRUE)

#read in loops put in a giant list and turn into a gInteractions
loops <-
  lapply(loopFiles, fread) |>
  lapply(as_ginteractions) |>
  lapply(snapToBins, binSize = 10e3) |>
  setNames(gsub("^.*loops/(.*)/5kb.*$", "\\1", loopFiles))

#mergePairs
mergedLoops <- mergePairs(x=loops, radius=10e3, column="APScoreAvg") |>
  snapToBins(binSize = 10e3)

saveRDS(mergedLoops, "data/HEK_mergedLoops.rds")

#Pull pixels for DeSeq analysis 
#samplesheet 
PS_samples <- fread("data/nature_ahn/hic/dietjuicer/20250205_samplesheet_core.txt")
WT_samples <- fread("data/nature_ahn/hic/dietjuicer/20241008_samplesheet_core.txt")

samples <- rbind(WT_samples, PS_samples) 
samples <- samples[,!c("Tech_Rep", "Read1", "Read2")] |> 
  unique()
samples$filename <- paste0(samples$Project, "_", 
                           samples$Cell_Type, "_",
                           samples$Genotype, "_",
                           samples$Bio_Rep)

samples$hicFilePath <- paste0("data/nature_ahn/hic/dietjuicer/output/", 
                              samples$filename, "/",
                              samples$filename, "_inter_30.hic")

pixels <- pullHicPixels(
  x=mergedLoops,
  files=samples$hicFilePath,
  h5File = "data/loopCounts/HEK_LoopsCounts.h5",
  binSize=10e3,
  blockSize=100e6
)

base::saveRDS(object = pixels, file = "data/loopCounts/HEK_LoopsCounts.rds")


##DeSeq to identify differential loops, putative NHA9 loops in HEKs 

## start deseq from here 
#load counts, set up colData
loopCounts <- readRDS(file = "data/loopCounts/HEK_LoopsCounts.rds")

colData <- cbind(colData(loopCounts), samples)
countData <- counts(loopCounts)

#refactor genotype, FS is base level
colData$Genotype <- colData$Genotype |> 
  as.factor() |>
  relevel("FS")


#check they matchy in order
colnames(countData) == rownames(colData)

#Deseq
dds <- DESeqDataSetFromMatrix(
  countData = countData,
  colData = colData,
  design = ~Bio_Rep + Genotype
)

dds <- DESeq(dds)
resultsNames(dds)

## Get shrunken results
res <- lfcShrink(
  dds,
  coef = "Genotype_WT_vs_FS",
  type = "apeglm"
)

#View results 
summary(res)
plotMA(res)

#add data to loopCounts
rowData(loopCounts) <- res

#identify putative NHA9 loops
sig_diffLoops <- loopCounts[which(rowData(loopCounts)$padj <= 0.1 & rowData(loopCounts)$log2FoldChange > 0)]

#create a giInteractions obj from putative NHA9 loops
sigLoops_gi <-
  GInteractions(anchor1 = anchors(sig_diffLoops, "first"), anchor2 = anchors(sig_diffLoops, "second"))
saveRDS(sigLoops_gi, file = "data/HEK_significantDiffLoopsNHA9_ginteractions.rds")

#identify HEK NHA9 loops, bound by NHA9 at the anchors 

#read in HEK NHA9 peaks
nha9peaks <- read_narrowpeaks("data/nature_ahn/chip/bagPipes/output/peaks/NHA9_HEK_HA_1_peaks.narrowPeak") |>
  as_granges()

#putative NHA9 loops
loops <- readRDS("data/HEK_significantDiffLoopsNHA9_ginteractions.rds")

#identify loops with nha9 at both anchors 
out <- linkOverlaps(loops, nha9peaks, maxgap = 10000)

#what percent are bound?
length(unique(out$query))/length(loops)

#create list of HEK NHA9 loops
nha9_loops_HEK <- loops[unique(out$query),]

#extract signal at nha9 at anchors
#bam number of reads-----

hek_nha9_firstAnchor_density <- bamCount("data/nature_ahn/chip/bagPipes/output/align/NHA9_HEK_HA_1_nodups_sorted.bam", anchors(nha9_loops_HEK)$first) 
hek_nha9_secondAnchor_density <- bamCount("data/nature_ahn/chip/bagPipes/output/align/NHA9_HEK_HA_1_nodups_sorted.bam", anchors(nha9_loops_HEK)$second) 

#attach signal as metadata 
mcols(nha9_loops_HEK)$nha9AnchorSignal <- hek_nha9_firstAnchor_density + hek_nha9_secondAnchor_density

#refine list to those with NHA9 signal of > 500 
final_nha9_loops <- nha9_loops_HEK[!rowMedians(cbind(mcols(nha9_loops_HEK)$nha9AnchorSignal,mcols(nha9_loops_HEK)$nha9AnchorSignal)) < 500, ]

#save final HEK NHA9 loop list
saveRDS(final_nha9_loops, "data/HEK_nha9Loops.rds")
