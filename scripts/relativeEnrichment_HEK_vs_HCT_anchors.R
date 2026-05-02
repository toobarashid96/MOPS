#this script determines the relative NHA9 binding at HEK vs HCT loops 

# load libraries ----
library(DESeq2)
library(bamsignals)
library(ggplot2)
source("scripts/theme_pg.R")


# identify anchors from loops, annotate source
all_nha9_loops <- readRDS("data/HEK_HCT_nha9loops.rds")
all_nha9_anchors <- anchors(all_nha9_loops, type = "both") 
all_nha9_anchors <- unlist(as(all_nha9_anchors, "GRangesList"))

loop_type <- mcols(all_nha9_loops)$loopsource |>
  rep(2)

all_nha9_anchors$loopsource <- loop_type


#extract signal, create count matrix
HEK_bam <- "data/nature_ahn/chip/bagPipes/output/align/NHA9_HEK_HA_1_nodups_sorted.bam"
HCT_bam_1 <- "data/processed/20231031_cnr/output/align/MOPS_HCT116_CTCF_DMSO_3hr_NHA9_1_1_nodups_sorted.bam"
HCT_bam_2 <- "data/processed/20231031_cnr/output/align/MOPS_HCT116_CTCF_DMSO_3hr_NHA9_2_1_nodups_sorted.bam"
hek_counts <- bamCount(HEK_bam, all_nha9_anchors) 
hct_1_counts <- bamCount(HCT_bam_1, all_nha9_anchors)
hct_2_counts <- bamCount(HCT_bam_2, all_nha9_anchors)

all_nha9_anchors$hek <- hek_counts
all_nha9_anchors$hct_1 <- hct_1_counts
all_nha9_anchors$hct_2 <- hct_2_counts


#Deseq 
coldata <- DataFrame(cell_line = c("HEK", "HCT", "HCT"),
                     rep = c(1,1,2),
                     row.names = c("hek", "hct_1", "hct_2"))

dds <- DESeqDataSetFromMatrix(countData = as.matrix(mcols(all_nha9_anchors)[2:4]),
                              colData = coldata,
                              design = ~ rep + cell_line)
dds <- estimateSizeFactors(dds)
normCounts <- counts(dds, normalized = TRUE)

#create normalized counts 
mean_control <- normCounts[, 1]
mean_treated <- rowMeans(normCounts[, 2:3])

# Compute log2 fold change with pseudocount to avoid log(0)
log2fc <- log2(mean_treated + 1) - log2(mean_control + 1)

all_nha9_anchors$log2fc <- log2fc

#plot
plot <- as.data.frame(mcols(all_nha9_anchors))
plot <- plot[!plot$loopsource == "BOTH",]
box_anchors <- ggplot(plot, aes(x = log2fc, fill = loopsource)) +
  geom_density(alpha = .5) +
  guides(fill = "none") +
  theme_pg +
  theme(
    axis.ticks.length = unit(-.1, "cm")
  )

#save plot for figure script 
saveRDS(box_anchors, "data/nha9Enrichment_HEK_vs_HCT.rds")


