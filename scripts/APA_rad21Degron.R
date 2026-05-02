#this plot generates APA plots before and after RAD21 degradation 
#CTCF and NHA9 loops before and after RAD21 degradation 

# load libraries ----
library(mariner)
library(data.table)

#load samplesheet
samples <- fread("data/HiC_full_samplesheet.txt")

#read in ctcf loops
ctcf_loops <- readRDS("data/ctcf_loops.rds") 

#generate matrices and pull pixels for APA
regions <- pixelsToMatrices(x=ctcf_loops, buffer=5)

matrices <-
  regions |>
  removeShortPairs() |>
  pullHicMatrices(files=samples$fullfilepath, 
                  binSize=10e3, blockSize=100e6) 

#aggregate by files 
aggMats <- aggHicMatrices(x=matrices, by="files")
dimnames(aggMats)

ctcf_dmso <- apply(as.array(aggMats[,,c(1,2,17,18,19,20)]), c(1,2), sum, na.rm=TRUE)
ctcf_auxin <- apply(as.array(aggMats[,,c(3,4,21,22,23,24)]), c(1,2), sum, na.rm=TRUE)


#read nha9 loops
nha9_loops <- readRDS("data/nha9_loops.rds") 

#generate matrices and pull pixels for APA
regions <- pixelsToMatrices(x=nha9_loops, buffer=5)

matrices <-
  regions |>
  removeShortPairs() |>
  pullHicMatrices(files=samples$fullfilepath, 
                  binSize=10e3, blockSize=100e6) 

#aggregate by files 
aggMats <- aggHicMatrices(x=matrices, by="files")
dimnames(aggMats)

nha9_dmso <- apply(aggMats[,,c(1,2,17,18,19,20)], c(1,2), sum, na.rm=TRUE)
nha9_auxin <- apply(aggMats[,,c(3,4,21,22,23,24)], c(1,2), sum, na.rm=TRUE)


#save for figure script
saveRDS(ctcf_dmso, "data/APA/nha9_rad21_ctcfloops_dmso.rds")
saveRDS(ctcf_auxin, "data/APA/nha9_rad21_ctcfloops_auxin.rds")
saveRDS(nha9_dmso, "data/APA/nha9_rad21_nha9loops_dmso.rds")
saveRDS(nha9_auxin, "data/APA/nha9_rad21_nha9loops_auxin.rds")