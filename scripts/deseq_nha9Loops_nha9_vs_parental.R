# identify putative differential NHA9 loops in nha9_vs_parental deseq analysis 

# load libraries ----
library(data.table)
library(mariner)
library(DESeq2)
library(InteractionSet)


# merge loop lists for the two degron cell lines with NHA9 and parental line ----

# list loop files
loopFiles <- list.files(path=c("data/sip_loops/MOPS_HCT_CTCFNHA9_Control_0h_inter_30",
                               "data/sip_loops/MOPS_HCT_RAD21NHA9_Control_0h_inter_30",
                               "data/sip_loops/20240811_sip_loops/MOPS_HCT_parental_Control_inter_30"),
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

# save final merged loops 
saveRDS(mergedLoops, "data/merged_nha9_parental_loops.rds")


# pull Hi-C pixels ----

# subset sample sheet to only look at non-auxin treated samples 
samples <- fread("data/HiC_full_samplesheet.txt")
subset_samples <- samples[grep("Control", samples$fullfilepath)]

# load in all merged loops (generated above)
mergedLoops <- readRDS("data/merged_nha9_parental_loops.rds")

# pull Hi-C pixels from all loops 
pixels <- pullHicPixels(
  x=mergedLoops,
  files=subset_samples$fullfilepath,
  h5File = "data/loopCounts/Nha9controlLoopsCounts.h5",
  binSize=10e3,
  blockSize=100e6)

# save loop pixel counts 
saveRDS(object = pixels, file = "data/loopCounts/Nha9controlLoopsCounts.rds")


# Deseq ----

# load loop counts 
loopCounts <- readRDS(file = "data/loopCounts/Nha9controlLoopsCounts.rds")

# generate colData and countData 
colData_big <- cbind(colData(loopCounts), subset_samples)
countData_big <- counts(loopCounts)

# refactor genotype to make parental the base 
colData_big$Genotype <- colData_big$Genotype |> 
  as.factor() |>
  relevel("parental")

# check they matchy in order
colnames(countData_big) == rownames(colData_big)

#create deseq object 
dds <- DESeqDataSetFromMatrix(
  countData = countData_big,
  colData = colData_big,
  design = ~Bio_Rep + Degron + Genotype
)

# run DESeq
dds <- DESeq(dds)

resultsNames(dds)

# Get shrunken results
res <- lfcShrink(
  dds,
  coef = "Genotype_NHA9_vs_parental",
  type = "apeglm"
)

summary(res)
plotMA(res)


# save results ----
# add deseq results to loops 
rowData(loopCounts) <- res
saveRDS(loopCounts, file = "data/nha9_vs_parental_diffHiC_loopCounts.rds")

# filter for significantly gained loops (padj > .1, l2FC > 0)
sig_diffLoops <- loopCounts[which(rowData(loopCounts)$padj <= 0.1 & rowData(loopCounts)$log2FoldChange > 0)]

# create GInteractions object of just significantly gained loops 
sigLoops_gi <- GInteractions(anchor1 = anchors(sig_diffLoops, "first"), 
                             anchor2 = anchors(sig_diffLoops, "second"),
                             mcol = rowData(sig_diffLoops))
# save
saveRDS(sigLoops_gi, file = "data/Diff_GainedLoops_NHA9.rds")

