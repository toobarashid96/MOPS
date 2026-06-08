#APA score for inter vs intra domains 
library(mariner)

dmso_same_norm <- readRDS("data/APA_nha9pair_sameLoop_dmso.rds")
auxin_same_norm <- readRDS("data/APA_nha9pair_sameLoop_auxin.rds")
dmso_diff_norm <- readRDS("data/APA_nha9pair_diffLoop_dmso.rds")
auxin_diff_norm <- readRDS("data/APA_nha9pair_diffLoop_auxin.rds")

matrix_name <- dmso_diff_norm

foreground <- median(matrix_name[10:13, 10:13])
background <- median(matrix_name[18:20, 18:20])

score <- foreground/background 
score


matrix_name <- auxin_diff_norm

foreground <- median(matrix_name[10:13, 10:13])
background <- median(matrix_name[18:20, 18:20])
                     
score <- foreground/background
score
                   

matrix_name <- dmso_same_norm

foreground <- median(matrix_name[10:13, 10:13])
background <- median(matrix_name[18:20, 18:20])

score <- foreground/background 
score


matrix_name <- auxin_same_norm

foreground <- median(matrix_name[10:13, 10:13])
background <- median(matrix_name[18:20, 18:20])

score <- foreground/background
score

                     