# DEseq2 analysis for parental vs nha9 for genes at nha9 anchors IN HEK CELLS

# load libraries ----
library(ggplot2)
library(data.table)
library(tximeta)
library(DESeq2)
library(tidyverse)
library(TxDb.Hsapiens.UCSC.hg38.knownGene)
source("scripts/theme_pg.R")

#sample sheet as coldata
colData <-
  fread("data/nature_ahn/rna/bagpipes/output/NHA9_HEK_RNApipeSamplesheet.txt") |> 
  as.data.frame()

setnames(colData, "sn", "names")

#quant file path
colData$files <- paste0("data/nature_ahn/rna/bagpipes/output/quant/",
                        colData$names,
                        "/quant.sf")
file.exists(colData$files)

#summarize to gene with tximeta
se <- tximeta(colData)
gse <- summarizeToGene(se)

#convert to factor 
colData(gse)[] <- lapply(colData(gse), as.factor)

#deseq
dds <- DESeqDataSet(gse, design = ~Bio_Rep + Genotype)

#filter low counts
keep <- rowSums(counts(dds) >= 10) >= 4
dds <- dds[keep,]

dds <- DESeq(dds)
resultsNames(dds)
res <- lfcShrink(dds, coef="Genotype_NHA9_vs_EV", type= "apeglm")
summary(res) 
plotMA(res)
plotPCA(vst(dds), intgroup = c("Genotype"))


#get unshruken DE genes
de_ranges <- GRanges(
  seqnames = seqnames(rowRanges(dds)),
  ranges = ranges(rowRanges(dds)),
  strand = strand(rowRanges(dds)),
  mcols = results(dds)  # Attach the shrunken results as metadata
)

de_ranges$mcols.gene_id <- names(de_ranges)
colnames(mcols(de_ranges)) <- c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj", "gene_id")


## Add gene symbols to de_genes and
## remove non-standard chromosomes
de_genes <- 
  inner_join(x = as.data.table(de_ranges),
             y = as.data.table(rowData(gse)) |>
               dplyr::select(c("gene_id", "symbol", "tx_ids")),
             by = "gene_id") |>
  makeGRangesFromDataFrame(keep.extra.columns = TRUE) |>
  keepStandardChromosomes(pruning.mode = "coarse")

## Add seqinfo to object
txdb <- 
  TxDb.Hsapiens.UCSC.hg38.knownGene |>
  keepStandardChromosomes()
seqlevels(de_genes) <- seqlevels(txdb)
seqinfo(de_genes) <- seqinfo(txdb)


#identify genes at nha9 anchors
library(GenomicFeatures)
nha9_loops <- readRDS("data/HEK_nha9Loops.rds")
out <- findOverlaps(nha9_loops, promoters(de_genes), maxgap = 5000)
plot1 <- de_genes[subjectHits(out),] |> as.data.frame()
plot1$looptype <- "nha9"
saveRDS(plot1, "data/genes_HEK_nha9Anchors.rds")


#visualize as density plots 
gene_dens_plot <- ggplot(plot1, aes(x = log2FoldChange, fill = looptype)) +
  geom_density(alpha = .5) 