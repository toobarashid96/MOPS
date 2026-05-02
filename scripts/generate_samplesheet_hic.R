# Hi-C data sample sheet
library(data.table)
library(stringr)

samples <- fread("data/hic/bioreps/20230601_samplesheet.txt") #this should be pulled from the HIC dietjuicer output 
samples$filename <- paste0(samples$Project, "_", samples$Cell_Type, 
                           "_", samples$Genotype, "_", samples$Condition,
                           "_", samples$Time, "_", samples$Bio_Rep, "_", 
                           samples$Tech_Rep)
samples$filepath <- "/users/t/o/tooba/from_work/MOPS/data/hic/bioreps/output"
samples$fullfilepath <- paste0(samples$filepath, "/", samples$filename, "/", samples$filename, "_inter_30.hic")
samples$Degron <- str_extract(samples$Genotype, "RAD21|CTCF")
samples$Genotype <- str_extract(samples$Genotype, "NHA9|parental")

#save sample sheet
write.table(samples, file = "data/HiC_full_samplesheet.txt", sep = "\t",
            row.names = FALSE, col.names = TRUE)