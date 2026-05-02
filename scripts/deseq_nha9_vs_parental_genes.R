# DEseq2 analysis comparing parental vs nha9 genes expression 
# additionally identify genes at the anchors of nha9 loops 

# load libraries ----
library(ggplot2)
library(data.table)
library(tximeta)
library(DESeq2)
library(tidyverse)
library(TxDb.Hsapiens.UCSC.hg38.knownGene)
library(GenomicFeatures)
source("scripts/theme_pg.R")

#sample sheet as coldata
colData <-
  fread("data/processed/rnaseq/20250723_rnaseq2/output/MOPS_HCT116_RNApipeSamplesheet.txt") |> 
  as.data.frame()

setnames(colData, "sn", "names")

colData$Genotype <- forcats::fct_relevel(colData$Genotype, c("RAD21_Degron_Parental","RAD21_Degron_NHA9")) 


#quant file path
colData$files <- paste0("data/processed/rnaseq/20250723_rnaseq2/output/quant/",
                        colData$names,
                        "/quant.sf")
file.exists(colData$files)

#subset just the DMSO data 
sub_colData <- colData[which(colData$Treatment == "DMSO"),]

#summarize to gene with tximeta
se <- tximeta(sub_colData)
gse <- summarizeToGene(se)

#convert to factor 
colData(gse)[] <- lapply(colData(gse), as.factor)

#deseq
dds <- DESeqDataSet(gse, design = ~Bio_Rep + Genotype)

#filter out low counts
keep <- rowSums(counts(dds) >= 10) >= 4
dds <- dds[keep,]

dds <- DESeq(dds)
resultsNames(dds)

#shurnken reults
res <- lfcShrink(dds, coef="Genotype_RAD21_Degron_NHA9_vs_RAD21_Degron_Parental", type= "apeglm")

#results 
summary(res) 
plotMA(res)
plotPCA(vst(dds), intgroup = c("Genotype"))

#get ranges and attach results 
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
nha9_loops <- readRDS("data/nha9_loops.rds")
out <- findOverlaps(nha9_loops, promoters(de_genes), maxgap = 5000)
plot1 <- de_genes[subjectHits(out),] |> as.data.frame()
plot1$looptype <- "nha9"
saveRDS(plot1, "data/genes_HCT_nha9Anchors.rds")

#identify genes at ctcf anchors 
ctcf_loops <- readRDS("data/ctcf_loops.rds")
out <- findOverlaps(ctcf_loops, promoters(de_genes), maxgap = 5000)
plot2 <- de_genes[subjectHits(out),] |> as.data.frame()
plot2$looptype <- "ctcf"

plot <- rbind(plot1,plot2)

#get median gene expression by loop type
median <- plot |> 
  group_by(looptype) |> 
  summarize(median=median(log2FoldChange)) 

#wilcox test 
geneExp_wilcox <- wilcox.test(plot1$log2FoldChange, plot2$log2FoldChange)
saveRDS(geneExp_wilcox, "data/wilcox_geneExp_enrich_nha9_vs_ctcf_anchors.RDS")

#visualize as density plots 
gene_dens_plot <- ggplot(plot, aes(x = log2FoldChange, fill = looptype)) +
  geom_density(alpha = .5) + 
  geom_vline(data = median, aes(xintercept = median, color = looptype), linetype = 2) +
  theme_pg +
  theme(legend.position = "none", 
        axis.ticks.length = unit(-.1, "cm"))

#save for figure script
saveRDS(gene_dens_plot, "data/upGene_enrich_nha9_vs_ctcf_anchors.RDS")
