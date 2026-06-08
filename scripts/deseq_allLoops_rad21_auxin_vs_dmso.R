# load libraries ----
library(data.table)
library(DESeq2)
library(InteractionSet)
library(plotgardener)
library(mariner)

#read in samplesheet and subsest
samples <- fread("data/HiC_full_samplesheet.txt")
subset_samples <- samples[grep("RAD21NHA9", samples$fullfilepath)]


loopFiles <- list.files(path=c("data/sip_loops/MOPS_HCT_RAD21NHA9_5PhIAA_3h_inter_30",
                               "data/sip_loops/MOPS_HCT_RAD21NHA9_Control_0h_inter_30"),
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
saveRDS(mergedLoops, "data/mergedLoops_RAD21NHA9_allLoops.rds")

pixels <- pullHicPixels(
  x=mergedLoops,
  files=subset_samples$fullfilepath,
  h5File = "data/loopCounts/All_rad21LoopsCounts_rad21degron.h5",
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

base::saveRDS(pixels, "data/RAD21_degron_all_loops.rds")
