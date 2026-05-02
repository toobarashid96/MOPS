# identify CTCF loops ----
  # CTCF loop criteria 
  # 1) loop must be lost upon auxin treatment in the parental cells
  # this is identified as differential in auxin_vs_DMSO deseq analysis 
  # 2) loop must be bound by CTCF at both anchors

# load libraries ----
library(GenomicRanges)
library(plyranges)
library(InteractionSet)

#load putative CTCF loops (from auxin_vs_DMSO deseq analysis)
diff_loops <- readRDS("data/Diff_lostLoops_CTCF.rds") 

#load CTCF peaks 
mergepeaks <- read_narrowpeaks("./data/encode/ENCFF463FGL.bed")

#identify loops with CTCF at both anchors 
out <- linkOverlaps(diff_loops, mergepeaks, maxgap = 10000)

ctcf_loops <- diff_loops[unique(out$query),]

#save loop list 
saveRDS(ctcf_loops, "data/ctcf_loops.rds")