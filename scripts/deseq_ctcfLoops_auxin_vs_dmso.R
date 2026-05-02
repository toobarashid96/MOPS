# identify putative differential CTCF loops in 
# parentalHCT auxin_vs_dmso deseq analysis 

# load packages ----
library(data.table)
library(mariner)
library(DESeq2)


# merge loop lists for the two degron cell lines with NHA9 and parental line ----

  # read in loops, convert to gInteractions, snap loops to 10kb 
  loops <- fread("data/sip_loops/20240811_sip_loops/MOPS_HCT_parental_Control_inter_30/5kbLoops.txt") |>
    as_ginteractions() |>
    snapToBins(binSize = 10e3) 


# pull Hi-C pixels ----

  # subset sample sheet to only look at non-auxin treated samples 
  samples <- fread("data/HiC_full_samplesheet.txt")
  subset_samples <- samples[grep("parental", samples$fullfilepath)]


# pull Hi-C pixels from all loops 
pixels <- pullHicPixels(
  x=loops,
  files=subset_samples$fullfilepath,
  h5File = "data/loopCounts/parentalLoopsCounts.h5",
  binSize=10e3,
  blockSize=100e6)

# save loop pixel counts 
saveRDS(object = pixels, file = "data/loopCounts/parentalLoopsCounts.rds")

# Deseq ----

# load loop counts 
loopCounts <- readRDS(file = "data/loopCounts/parentalLoopsCounts.rds")

# generate colData and countData 
colData_big <- cbind(colData(loopCounts), subset_samples)
countData_big <- counts(loopCounts)

# refactor Condition to make DMSO the base 
colData_big$Condition <- colData_big$Condition |> 
  as.factor() |>
  relevel("Control")

# check they matchy in order
colnames(countData_big) == rownames(colData_big)

#create deseq object 
dds <- DESeqDataSetFromMatrix(
  countData = countData_big,
  colData = colData_big,
  design = ~ Degron + Bio_Rep + Condition
)


#change size factors to account for most loops being lost 
sizeFactors(dds) <- rep(1, ncol(dds))

# run DESeq
dds <- DESeq(dds)

resultsNames(dds)

# Get shrunken results
res <- lfcShrink(
  dds,
  coef = "Condition_5PhIAA_vs_Control",
  type = "apeglm"
)

summary(res)
plotMA(res)



# save results ----
# add deseq results to loops 
rowData(loopCounts) <- res
saveRDS(loopCounts, file = "data/parental_auxin_vs_dmso_diffHiC_loopCounts.rds")

# filter for significantly gained loops (padj > .1, l2FC > 0)
sig_diffLoops <- loopCounts[which(rowData(loopCounts)$padj <= 0.1 & rowData(loopCounts)$log2FoldChange < 0)]

# create GInteractions object of just significantly gained loops 
sigLoops_gi <- GInteractions(anchor1 = anchors(sig_diffLoops, "first"), 
                             anchor2 = anchors(sig_diffLoops, "second"),
                             mcol = rowData(sig_diffLoops))
# save
saveRDS(sigLoops_gi, file = "data/Diff_lostLoops_CTCF.rds")

