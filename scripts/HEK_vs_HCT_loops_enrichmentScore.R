# HEK vs HCT loops & enrichment score 
# this script compares loop enrichment score for NHA9 loops in the different
# cell types

# load libraries ----
library(data.table)
library(GenomicFeatures)
library(ggplot2)
library(SummarizedExperiment)
library(mariner)
source("scripts/theme_pg.R")

#merge loops lists between HCT and HEK cells, add annotations for HEK/HCT/BOTH ----
loops_hek <- readRDS("data/HEK_nha9Loops.rds")
loops_hek$loopsource <- "HEK"
loops_hct <- readRDS("data/nha9_loops.rds")
loops_hct$loopsource <- "HCT"

out <- findOverlaps(loops_hek, loops_hct)

loops_hek$loopsource[queryHits(out)] <- "BOTH" 
loops_hct$loopsource[subjectHits(out)] <- "BOTH" 

loops_HEK_HCT <- c(loops_hek, loops_hct) 

loops_HEK_HCT <- loops_HEK_HCT[order(seqnames1(loops_HEK_HCT))]   #sort loops by chr
#save loop list
saveRDS(loops_HEK_HCT, "data/HEK_HCT_nha9loops.rds")


#calculate loop enrichment score---- 

#create merge sample sheet for HEK and HCT----
HEK_samples <- fread("data/nature_ahn/hic/dietjuicer/20241008_samplesheet_core.txt")
HEK_samples <- HEK_samples[,!c("Tech_Rep", "Read1", "Read2")] |> 
  unique()
HEK_samples$filename <- paste0(HEK_samples$Project, "_", 
                               HEK_samples$Cell_Type, "_",
                               HEK_samples$Genotype, "_",
                               HEK_samples$Bio_Rep)

HEK_samples$hicFilePath <- paste0("data/nature_ahn/hic/dietjuicer/output/", 
                                  HEK_samples$filename, "/",
                                  HEK_samples$filename, "_inter_30.hic")

HCT_samples <- fread("data/hic/bioreps/20230601_samplesheet.txt")
HCT_samples <- HCT_samples[grepl("NHA9", Genotype) & grepl("Control", Condition)]
HCT_samples <- HCT_samples[,!c("Seq_Rep", "Read1", "Read2", "Sequencing_Directory", "Condition", "Time")] |> 
  unique()
HCT_samples$filename <- paste0(HCT_samples$Project, "_", 
                               HCT_samples$Cell_Type, "_",
                               HCT_samples$Genotype, "_Control_0h_", 
                               HCT_samples$Bio_Rep, "_",
                               HCT_samples$Tech_Rep)

HCT_samples$hicFilePath <- paste0("data/hic/bioreps/output/", 
                                  HCT_samples$filename, "/",
                                  HCT_samples$filename, "_inter_30.hic")


samples <- rbind(HEK_samples[,c("Genotype", "Cell_Type", "Genotype", "Bio_Rep", "hicFilePath")], 
                 HCT_samples[,c("Genotype", "Cell_Type", "Genotype", "Bio_Rep", "hicFilePath")])

#perform loop enrichment ----
loop_enrich <- calcLoopEnrichment(loops_HEK_HCT, samples$hicFilePath,
                                  fg = selectCenterPixel(mhDist = 1, buffer = 5), 
                                  bg = selectTopLeft(n = 4, buffer = 5) + selectBottomRight(n = 4, buffer = 5))

saveRDS(loop_enrich, "data/HEK_HCT_nha9loops_enrichScores.rds")



## plot enrihcment scores 
loop_enrich<- readRDS("data/HEK_HCT_nha9loops_enrichScores.rds")
plot_df <- data.frame(HEK_score = rowMedians(as.matrix(loop_enrich[, c(1,2)])),
                      HCT_ctcf_score = rowMedians(as.matrix(loop_enrich[, c(5,6)])),
                      HCT_rad21_score = rowMedians(as.matrix(loop_enrich[, c(3,4,7,8,9,10)])),
                      loopsource = loops_HEK_HCT$loopsource)

#select some good cell type specific loops to highlight 

##find loops with good cell type specficity 
# dataframe_scores <- cbind(plot_df, loops_HEK_HCT)
# View(dataframe_scores)

highlight_points <- c(37, 168, 186)
plot_df$highlight <- ifelse(rownames(plot_df) %in% highlight_points, "Highlighted", "Normal")



# plot
ctcf_scatter <- ggplot(plot_df, aes(x = HEK_score, y = HCT_ctcf_score, color = highlight)) + 
  geom_point() +
  scale_color_manual(values = c("Highlighted" = "red", "Normal" = "#344966")) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey") +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey") +
  theme_pg + 
  theme(legend.position = "none",
        axis.ticks.length = unit(-.1, "cm")) 

#save plot for figure script 
saveRDS(ctcf_scatter, "data/scatter_HEK_vs_HCT_loopEnrichment.RDS")
