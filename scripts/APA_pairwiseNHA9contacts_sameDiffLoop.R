#this scripts creates APA plots of all pairwise NHA9 interactions
#compares NHA9 interactions within a CTCF domain vs across a CTCF domain 

# load libraries ----
library(dplyr)
library(data.table)
library(plotgardener)
library(mariner)


#identify nha9 peaks inside of loops
nha9_peaks <- plyranges::read_narrowpeaks("data/processed/20231031_cnr/output/peaks/MOPS_HCT116_CTCF_DMSO_3hr_NHA9_peaks.narrowPeak") 

mergedLoops <- readRDS("data/mergedLoops_CTCFNHA9_allLoops.rds") |>
  InteractionSet::swapAnchors(mode = "order")

mergedLoops_gr <- GRanges(seqnames = seqnames1(mergedLoops), 
                          ranges = IRanges(start = start1(mergedLoops), end = end2(mergedLoops)))

out <- findOverlaps(nha9_peaks, mergedLoops_gr, type = "within")

#peaks inside loops
inside_loop_peaks <- nha9_peaks[unique(queryHits(out)),]

#add label loopids
out_concat <- out |>
  as.data.frame() |>
  group_by(queryHits) |>
  summarise(subjectHits = paste(subjectHits, collapse = ","),
            .groups = "drop"
  )
inside_loop_peaks$LoopID <- out_concat$subjectHits

#pairwise interactions of inside loops 
ov <- findOverlaps(inside_loop_peaks, inside_loop_peaks, maxgap = 2e6) |> 
  as.data.table() |>
  filter(queryHits != subjectHits) 

#dataframe outlining pairing matches 
pairing_df <- data.frame(peak1 = ov$queryHits, 
                         peak2 = ov$subjectHits, 
                         loop1 = inside_loop_peaks$LoopID[ov$queryHits],
                         loop2 = inside_loop_peaks$LoopID[ov$subjectHits])

#identify nha9 peaks inside the same loop
same_df <- dplyr::filter(pairing_df, loop1 == loop2) #peaks in same loops
diff_df <- dplyr::filter(pairing_df, loop1 != loop2)  #peaks in diff loops, potentially in the same 
test <- diff_df[grepl(",", as.character(diff_df$loop1)) | grepl(",", as.character(diff_df$loop2)),]

loops <- lapply(strsplit(test$loop1, ","), as.numeric)
loops2 <- lapply(strsplit(test$loop2, ","), as.numeric)

test$check <- sapply(seq_along(loops), function(i) {
  any(loops[[i]] %in% unlist(loops2[i]))
})

insameLoop_df <- rbind(test[test$check == TRUE, -5], same_df)

peaks_in_sameLoop <- InteractionSet::GInteractions(
  anchor1 = inside_loop_peaks[insameLoop_df$peak1,],
  anchor2 = inside_loop_peaks[insameLoop_df$peak2,]) |>
  InteractionSet::swapAnchors(mode = "order") |>
  unique() |>
  snapToBins(binSize = 10e3)

#select only interactions that are between 100kb and 500kb 
peaks_in_sameLoop$length <- end2(peaks_in_sameLoop) - start1(peaks_in_sameLoop)

peaks_in_sameLoop_filt <- peaks_in_sameLoop[peaks_in_sameLoop$length > 150e3]
peaks_in_sameLoop_filt <- peaks_in_sameLoop_filt[peaks_in_sameLoop_filt$length <= 500e3]

#identify nha9 peaks inside the diff peaks
notInsameLoop_df <- test[test$check == FALSE,]

peaks_in_diffLoop <- InteractionSet::GInteractions(
  anchor1 = inside_loop_peaks[notInsameLoop_df$peak1,],
  anchor2 = inside_loop_peaks[notInsameLoop_df$peak2,]) |>
  InteractionSet::swapAnchors(mode = "order") |>
  unique() |>
  snapToBins(binSize = 10e3)

#select only interactions that are between 100kb and 500kb 
peaks_in_diffLoop$length <- end2(peaks_in_diffLoop) - start1(peaks_in_diffLoop)

peaks_in_diffLoop_filt <- peaks_in_diffLoop[peaks_in_diffLoop$length > 150e3]
peaks_in_diffLoop_filt <- peaks_in_diffLoop_filt[peaks_in_diffLoop_filt$length <= 500e3]

#apa before and after auxin 

#load in hicFiles

hic_files <- list.files("data/hic/bioreps/output/", "CTCFNHA9.*inter_30\\.hic$", full.names = TRUE,
                        recursive = TRUE)

#same loop matrices 
same_regions <- pixelsToMatrices(x=peaks_in_sameLoop_filt, buffer=5)
same_matrices <-
  same_regions |>
  removeShortPairs() |>
  pullHicMatrices(files=hic_files,
                  binSize=5e3, blockSize=100e6)
aggMats_same <- aggHicMatrices(x=same_matrices, by="files")

saveRDS(aggMats_same, "data/Mats_nha9pairsInSameLoop.rds")

#diff loop matrices 
diff_regions <- pixelsToMatrices(x=peaks_in_diffLoop_filt, buffer=5)
diff_matrices <-
  diff_regions |>
  removeShortPairs() |>
  pullHicMatrices(files=hic_files,
                  binSize=5e3, blockSize=100e6)
aggMats_diff <- aggHicMatrices(x=diff_matrices, by="files")
saveRDS(aggMats_diff, "data/Mats_nha9pairsInDiffLoop.rds")


pdf("plots/avgContact_sameDiff_nha9_peaks.pdf", width = 5, height = 5)

pageCreate(height = 5, width = 5, showGuides = FALSE)

#dmso_same_mat <- apply(aggMats_same[,,c(3,4), drop = FALSE], c(1,2), sum, na.rm=TRUE)
dmso_same_mat <- aggMats_same[,,3] + aggMats_same[,,4] 
dmso_same_norm <- dmso_same_mat/length(peaks_in_sameLoop_filt)

#auxin_same_mat <- apply(aggMats_same[,,c(1,2)], c(1,2), sum, na.rm=TRUE)
auxin_same_mat <- aggMats_same[,,1] + aggMats_same[,,2]
auxin_same_norm <- auxin_same_mat/length(peaks_in_sameLoop_filt)

scale <- c(min(dmso_same_norm,auxin_same_norm), max(dmso_same_norm,auxin_same_norm))
#dmso
dmso_same <- plotMatrix(dmso_same_norm, height = 1, width = 1, x = .5, y = .5, zrange = scale)
#auxin
plotMatrix(auxin_same_norm, height = 1, width = 1, x = 2, y = .5, zrange = scale)

annoHeatmapLegend(dmso_same, orientation = "v", height = 1, width = .1, 
                  x = 3.3, y = .5)

# dmso_diff_mat <- apply(aggMats_diff[,,c(3,4)], c(1,2), sum, na.rm=TRUE)
dmso_diff_mat <- aggMats_diff[,,3] + aggMats_diff[,,4]
dmso_diff_norm <- dmso_diff_mat/length(peaks_in_diffLoop_filt)
# auxin_diff_mat <- apply(aggMats_diff[,,c(1,2)], c(1,2), sum, na.rm=TRUE)
auxin_diff_mat <- aggMats_diff[,,1] + aggMats_diff[,,2]
auxin_diff_norm <- auxin_diff_mat/length(peaks_in_diffLoop_filt)
scale <- c(min(dmso_diff_norm,auxin_diff_norm), max(dmso_diff_norm,auxin_diff_norm))
#dmso
dmso_diff <- plotMatrix(dmso_diff_norm, height = 1, width = 1, x = .5, y = 2, zrange = scale)
#auxin
plotMatrix(auxin_diff_norm, height = 1, width = 1, x = 2, y = 2, zrange = scale)

annoHeatmapLegend(dmso_diff, orientation = "v", height = 1, width = .1, 
                  x = 3.3, y = 2)
dev.off()

#save for figure script
saveRDS(dmso_same_norm, "data/APA_nha9pair_sameLoop_dmso.rds")
saveRDS(auxin_same_norm, "data/APA_nha9pair_sameLoop_auxin.rds")
saveRDS(dmso_diff_norm, "data/APA_nha9pair_diffLoop_dmso.rds")
saveRDS(auxin_diff_norm, "data/APA_nha9pair_diffLoop_auxin.rds")