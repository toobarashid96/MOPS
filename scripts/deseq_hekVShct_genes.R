# DEseq2 analysis for genes at hct vs hek anchors

# load libraries ----
library(ggplot2)
library(data.table)
library(tximeta)
library(DESeq2)
library(tidyverse)
library(TxDb.Hsapiens.UCSC.hg38.knownGene)
source("scripts/theme_pg.R")

##Merge samplesheets 
#sample sheet as coldata
colData <-
  fread("data/processed/rnaseq/20250723_rnaseq2/output/MOPS_HCT116_RNApipeSamplesheet.txt") |> 
  as.data.frame()

setnames(colData, "sn", "names")

#quant file path
colData$files <- paste0("data/processed/rnaseq/20250723_rnaseq2/output/quant/",
                        colData$names,
                        "/quant.sf")
file.exists(colData$files)

#subset just the DMSO data 
sub_colData <- colData[which(colData$Treatment == "DMSO" & colData$Genotype == "RAD21_Degron_NHA9"),]


#sample sheet as coldata
hek_colData <-
  fread("data/nature_ahn/rna/bagpipes/output/NHA9_HEK_RNApipeSamplesheet.txt") |> 
  as.data.frame()

setnames(hek_colData, "sn", "names")

#quant file path
hek_colData$files <- paste0("data/nature_ahn/rna/bagpipes/output/quant/",
                        hek_colData$names,
                        "/quant.sf")
file.exists(hek_colData$files)

#subset just the DMSO data 
hek_colData <- hek_colData[which(hek_colData$Genotype == "NHA9"),]

common_cols <- intersect(names(sub_colData), names(hek_colData))

merged_colData <- bind_rows(
  dplyr::select(sub_colData, all_of(common_cols)),
  dplyr::select(hek_colData, all_of(common_cols))
)

merged_colData$Cell_Type <- forcats::fct_relevel(merged_colData$Cell_Type, c("HEK","HCT116")) 


#summarize to gene with tximeta
se <- tximeta(merged_colData)
gse <- summarizeToGene(se)

#convert to factor 
colData(gse)[] <- lapply(colData(gse), as.factor)

#deseq design
dds <- DESeqDataSet(gse, design = ~Bio_Rep + Cell_Type)

#filter out low counts
keep <- rowSums(counts(dds) >= 10) >= 4
dds <- dds[keep,]

#deseq
dds <- DESeq(dds)
resultsNames(dds)
res <- lfcShrink(dds, coef="Cell_Type_HCT116_vs_HEK", type= "apeglm")
summary(res) 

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


#grab lg2fc for hct nha9 genes 

hct_genes <- readRDS("data/genes_HCT_nha9Anchors.rds")

plot1 <- res[hct_genes$gene_id,] |> 
  as.data.frame()
plot1$celltype <- "HCT"

hct_degenes <- de_genes[de_genes$gene_id %in% hct_genes$gene_id,]

#grab lg2fc for hek nha9 genes 
hek_genes <- readRDS("data/genes_HEK_nha9Anchors.rds") 
hek_degenes <- de_genes[de_genes$gene_id %in% hek_genes$gene_id,]

plot2 <- res[hek_degenes$gene_id,] |>
  as.data.frame()
plot2$celltype <- "HEK"

#overlapping genes 
intersect(hek_degenes$symbol, hct_degenes$symbol)

#combine for plotting
merged <- bind_rows(plot1, plot2) |>
  group_by(across(-celltype)) |> 
  summarise(celltype = paste(unique(celltype), collapse = ","), .groups = "drop") |>
  as.data.frame()

#plot
box_anchors <- ggplot(merged, aes(y = log2FoldChange, x = celltype, fill = celltype)) +
  geom_boxplot(outlier.shape = NA) +
  scale_fill_manual(values = c("#F8766D", "gray", "#619CFF")) +
  guides(fill = "none") +
  scale_x_discrete(labels = c("HCT", "Both", "HEK")) +
  coord_cartesian(ylim =c(-5,5)) + 
  theme_pg +
  theme(
    axis.ticks.length = unit(-.1, "cm")
  )

saveRDS(box_anchors, "data/geneEnrichment_HEK_vs_HCT.rds")

