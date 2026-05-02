#APA bw top N nha9 peaks
#are there more potential loops than that we've called?

# load libraries ----
library (data.table)
library(InteractionSet)

#load in NHA9 peaks
peaks <- fread("data/processed/20231031_cnr/output/peaks/MOPS_HCT116_CTCF_DMSO_3hr_NHA9_peaks.xls") 
top_peaks <- peaks[order(-peaks$fold_enrich), ] |> 
  head(1000) |> 
  dplyr::filter(chr %in% c(paste0("chr", 1:22), "chrX", "chrY")) |> 
  GRanges()  

## Calculate interaction pairs between enh and prom within 2Mb, adapated from sarahs function
ov <- findOverlaps(top_peaks, top_peaks, maxgap = 2e6) |> 
  as.data.table() |>
  dplyr::filter(queryHits != subjectHits) 

newInteractions <- InteractionSet::GInteractions(
  anchor1 = top_peaks[ov$queryHits,],
  anchor2 = top_peaks[ov$subjectHits,]) |>
  InteractionSet::swapAnchors(mode = "order") |>
  unique() |> 
  snapToBins(binSize = 5e3) 

newInteractions_gr <- GRanges(seqnames = seqnames1(newInteractions), 
                   ranges = IRanges(start = start1(newInteractions), end = end2(newInteractions)))

## subtract out the called loops
nha9_loops <- readRDS("data/nha9_loops.rds")

nha9_gr <- GRanges(seqnames = seqnames1(nha9_loops), 
                   ranges = IRanges(start = start1(nha9_loops), end = end2(nha9_loops)))
ov <- findOverlaps(newInteractions_gr, nha9_gr)

nha9Pairs <- newInteractions[-queryHits(ov),]

#generate APAs 

#samplesheet
samples <- fread("data/HiC_full_samplesheet.txt")
samples_subset <- samples[samples$Condition == "Control",]

regions <- pixelsToMatrices(x=nha9Pairs, buffer=5)

matrices <-
  regions |>
  removeShortPairs() |>
  pullHicMatrices(files=samples_subset$fullfilepath, 
                  binSize=5e3, blockSize=100e6) 

aggMats <- aggHicMatrices(x=matrices, by="files")
dimnames(aggMats)

parental <- apply(as.array(aggMats[,,c(5:8,13:16)]), c(1,2), sum, na.rm=TRUE) / length(regions |> removeShortPairs())
nha9 <- apply(as.array(aggMats[,,c(1:4,9:12,17:20)]), c(1,2), sum, na.rm=TRUE) / length(regions |> removeShortPairs())

library(plotgardener)
pageCreate(showGuides = FALSE)

scale <- c(min(parental,nha9), max(parental,nha9))

parental_apa <- plotMatrix(parental, height = 1, width = 1, x = 2, y = 2, zrange = scale)
plotMatrix(nha9, height = 1, width = 1, x = 2, y = 3.25, zrange = scale)
annoHeatmapLegend(parental_apa, orientation = "h", height = .1, width = 1, 
                  x = 2, y = 4.5)
plotText("Parental", x = 1.5, y = 2.5)
plotText("NHA9", x = 1.5, y = 3.75)
