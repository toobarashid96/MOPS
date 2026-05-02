#Deseq nha9 cells auxin_vs_dmso
#using all loops, not just annotated loops

# load libraries ----
library(DESeq2)
library(data.table)
library(mariner)
library(ggplot2)
source("scripts/theme_pg.R")

#pull pixels for nha9 loops in the RAD21degron-NHA9 cells -----------------
#sample sheet
samples <- fread("data/HiC_full_samplesheet.txt")
subset_samples <- samples[grep("RAD21NHA9", samples$fullfilepath)]

#load loops
mergedLoops <- readRDS("data/merged_nha9_parental_loops.rds")

pixels <- pullHicPixels(
  x=mergedLoops,
  files=subset_samples$fullfilepath,
  h5File = "data/loopCounts/AllLoopsCounts_rad21degron.h5",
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

#change size factors to account for most loops being lost 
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

rowData(pixels)

all_loops <- interactions(pixels)

all_loops$looptype <- "other"

nha9_loops <- readRDS("data/nha9_loops.rds")

# mark NHA9 loops
hits_nha9 <- findOverlaps(all_loops, nha9_loops, type = "equal")
all_loops$looptype[queryHits(hits_nha9)] <- "nha9"


dataframe <- as.data.frame(all_loops)
dataframe$degron <- "RAD21"
dataframe_nha9loops <- dataframe[dataframe$looptype == "nha9",]
nrow(dataframe_nha9loops)

sizes <- abs(dataframe_nha9loops$start1 - dataframe_nha9loops$start2)
fc <- dataframe_nha9loops$log2FoldChange
dataframe_size <- cbind(dataframe_nha9loops, sizes)
saveRDS(dataframe_size, "df_rad21degron_auxin_nha9loops.rds")

scatter_length <- ggplot(dataframe_size, aes(x = sizes, y = log2FoldChange)) +
  geom_point(size = 2, col = "#372554") +
  geom_hline(yintercept = 0, col = "gray", linetype ="dashed") +
  geom_smooth(method = "lm", formula= y~x, se = FALSE, col = "#372554") +
  scale_x_continuous(trans='log10') +
  theme_pg +
  theme(legend.position = "NONE",
        axis.ticks.length = unit(-.1, "cm"))

saveRDS(scatter_length, "data/rad21Degron_nha9loopLength_scatterplot.rds")


#pull pixels for nha9 loops in the CTCFdegron-NHA9 cells -----------------
subset_samples <- samples[grep("CTCFNHA9", samples$fullfilepath)]

pixels <- pullHicPixels(
  x=mergedLoops,
  files=subset_samples$fullfilepath,
  h5File = "data/loopCounts/AllLoopsCounts_ctcfdegron.h5",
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

#change size factors to account for most loops being lost 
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

rowData(pixels)

all_loops <- interactions(pixels)

all_loops$looptype <- "other"

nha9_loops <- readRDS("data/nha9_loops.rds")

# mark NHA9 loops
hits_nha9 <- findOverlaps(all_loops, nha9_loops, type = "equal")
all_loops$looptype[queryHits(hits_nha9)] <- "nha9"


dataframe <- as.data.frame(all_loops)
dataframe$degron <- "CTCF"
dataframe_nha9loops <- dataframe[dataframe$looptype == "nha9",]
nrow(dataframe_nha9loops)

sizes <- abs(dataframe_nha9loops$start1 - dataframe_nha9loops$start2)
fc <- dataframe_nha9loops$log2FoldChange
dataframe_size_ctcf <- cbind(dataframe_nha9loops, sizes)

ctcf_rad <- rbind(dataframe_size, dataframe_size_ctcf)
