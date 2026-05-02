# identify NHA9 loops ----
# NHA9 loop criteria 
  # 1) loop must be gained when NHA9 is added to the cells
      # this is identified as differential in nha9_vs_parental deseq analysis 
  # 2) loop must be bound by NHA9 at both anchors
  # 3) combined NHA9 signal at both anchors must reach a threshold value

# load libraries ----
library(GenomicRanges)
library(plyranges)
library(InteractionSet)
library(bamsignals)

#load in putative NHA9 loops from nha9_vs_parental deseq analysis 
diff_loops <- readRDS("data/Diff_GainedLoops_NHA9.rds") 

#load in NHA9 peaks in both cell lines, create a consensus peak list
ctcfdegron_nha9peaks <- read_narrowpeaks("data/processed/20231031_cnr/output/peaks/MOPS_HCT116_CTCF_DMSO_3hr_NHA9_peaks.narrowPeak")
rad21degron_nha9peaks <- read_narrowpeaks("data/processed/20231031_cnr/output/peaks/MOPS_HCT116_RAD21_DMSO_3hr_NHA9_peaks.narrowPeak")

mergepeaks <- c(ctcfdegron_nha9peaks, rad21degron_nha9peaks) |> 
  reduce()

#find loops with NHA9 peaks at both anchors 
out <- linkOverlaps(diff_loops, mergepeaks, maxgap = 10000)

nha9_loops <- diff_loops[unique(out$query),]

#extract NHA9 signal at NHA9 anchors 
ctcf_nha9_firstAnchor_density <- bamCount("data/processed/20231031_cnr/output/mergeAlign/MOPS_HCT116_CTCF_DMSO_3hr_NHA9_nodups_sorted.bam", anchors(nha9_loops)$first) 
ctcf_nha9_secondAnchor_density <- bamCount("data/processed/20231031_cnr/output/mergeAlign/MOPS_HCT116_CTCF_DMSO_3hr_NHA9_nodups_sorted.bam", anchors(nha9_loops)$second) 
rad21_nha9_firstAnchor_density <- bamCount("data/processed/20231031_cnr/output/mergeAlign/MOPS_HCT116_RAD21_DMSO_3hr_NHA9_nodups_sorted.bam", anchors(nha9_loops)$first) 
rad21_nha9_secondAnchor_density <- bamCount("data/processed/20231031_cnr/output/mergeAlign/MOPS_HCT116_RAD21_DMSO_3hr_NHA9_nodups_sorted.bam", anchors(nha9_loops)$second) 


mcols(nha9_loops)$CTCFdeg_nha9AnchorSignal <- ctcf_nha9_firstAnchor_density + ctcf_nha9_secondAnchor_density
mcols(nha9_loops)$RAD21deg_nha9AnchorSignal <- rad21_nha9_firstAnchor_density + rad21_nha9_secondAnchor_density

#refine to just loops with signal value greater than 500
final_nha9_loops <- nha9_loops[!rowMedians(cbind(mcols(nha9_loops)$CTCFdeg_nha9AnchorSignal,mcols(nha9_loops)$RAD21deg_nha9AnchorSignal)) < 500, ]

#save loop list
saveRDS(final_nha9_loops, "data/nha9_loops.rds")