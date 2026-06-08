#gained loop analysis 
#loop size 

#load libraries 
source("scripts/theme_pg.R")
library(ggplot2)

#load gained loops
gained_loops <- readRDS("data/restricted_nha9_loops.rds")

#add length as metadata 
mcols(gained_loops)$loop_length <- (start2(gained_loops) - start1(gained_loops)) / 1000

#load nha9 loops
nha9_loops <- readRDS("data/nha9_loops.rds")

#add length as metadata 
mcols(nha9_loops)$loop_length <- (start2(nha9_loops) - start1(nha9_loops)) / 1000

#create dataframe for plotting
gained_df <- data.frame(length = mcols(gained_loops)$loop_length,
           loop_type = "restriced nha9 loop")

nha9_df <- data.frame(length = mcols(nha9_loops)$loop_length,
                        loop_type = "nha9 loop")
plot <- rbind(gained_df, nha9_df)

#slap a wilcox on that 
wilcox.test(gained_df$length, nha9_df$length)

#plot
options(scipen = 999)
dens_gg <- ggplot(plot, aes(x = length, fill = loop_type)) +
  geom_density(alpha = .5) + 
  scale_fill_manual(values = c("#F8766D", "#B3D89C")) +
  theme_pg +
  theme(
    legend.position = "NONE",
    axis.ticks.length = unit(-.1, "cm"))

#save for figure plot
saveRDS(dens_gg, "data/gainedLoop_length_dens.rds")
