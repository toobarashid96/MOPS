#APA plots of NHA9 loops
#compare HCT parental cells to HCT-NHA9 cells 

# load libraries ----
library(mariner)
library(data.table)

#APA plot generation ------

#load sample sheet
samples <- fread("data/HiC_full_samplesheet.txt")

#read in NHA9 loops
diffnha9_loops <- readRDS("data/nha9_loops.rds")

#create APA matrices 
regions <- pixelsToMatrices(x=diffnha9_loops, buffer=5)

matrices <-
  regions |>
  removeShortPairs() |>
  pullHicMatrices(files=samples$fullfilepath,
                  binSize=10e3, blockSize=100e6)

#aggregate by files  
aggMats <- aggHicMatrices(x=matrices, by="files")
dimnames(aggMats)

parental_nha9loops_dmso <- apply(as.array(aggMats[,,c(9,10,13,14)]), c(1,2), sum, na.rm=TRUE)
nha9_nha9loops_dmso <- apply(as.array(aggMats[,,c(1,2,5,6,17:20)]), c(1,2), sum, na.rm=TRUE)

#save APA objects, plot in the figure script 
saveRDS(parental_nha9loops_dmso, "data/APA/parental_nha9loops_dmso.rds")
saveRDS(nha9_nha9loops_dmso, "data/APA/nha9_nha9loops_dmso")