# DRIPseq R run 
library(data.table)
library(dplyr)
library(tidyverse)

# Trying with GenomicPlot

BiocManager::install("GenomicPlot")
library(GenomicPlot)

bam_ip <- "/home/msc/Kirthana_2024/post-thesis/epi_multiome_results/dripseq/pp_results_1/aligned/filtered_files/SRR5137202.filtered.bam"
bam_input <- "/home/msc/Kirthana_2024/post-thesis/epi_multiome_results/dripseq/pp_results_1/aligned/filtered_files/SRR5137203.filtered.bam"

slcr <- "./slcrs_formatted.bed"
lcr <- "./lcrs_formatted.bed"

# Naming samples and regions for better labels
queryfiles <- c(bam_ip)
names(queryfiles) <- c("DRIP_IP")
# Input files 
inputfiles <- c(bam_input)
names(inputfiles) <- c("DRIP_input")

# List of region sets
# Creating a proper bed file first 
slcr <- fread("slcrs_lncrna_only_dripseq_inp.bed")
lcr <- fread("lcrs_lncrna_only_dripseq_inp.bed")
bed_data <- slcr[, .(
  V1 = chr_lncrna,
  V2 = start_lncrna,
  V3 = end_lncrna,
  V4 = ID_lncrna,
  V5 = ".",  # Score column (use "." for no score)
  V6 = strand_lncrna
)]
l_bed_data <- lcr[, .(
  V1 = chr_lncrna,
  V2 = start_lncrna,
  V3 = end_lncrna,
  V4 = ID_lncrna,
  V5 = ".",  # Score column (use "." for no score)
  V6 = strand_lncrna
)]
fwrite(bed_data, "slcrs_formatted.bed", 
       sep = "\t", 
       col.names = FALSE, 
       row.names = FALSE)
fwrite(l_bed_data, "lcrs_formatted.bed", 
       sep = "\t", 
       col.names = FALSE, 
       row.names = FALSE)

centerfiles <- c(lcr, slcr)
names(centerfiles) <- c("LCRs", "SLCRs")

# Setting Import parameters 
import_params <- setImportParams(
  offset = 0, # from feature start to end 
  fix_width = 0, # 0 ensures full read length
  fix_point = "start", # Used read start for coverage
  norm = TRUE, # Normalize by library size 
  useScore = FALSE,
  outRle = TRUE,
  useSizeFactor = FALSE, 
  genome = "hg38"
)

# Generate the metagene plots 
plot_region(
  queryFiles = queryfiles,
  centerFiles = centerfiles,
  inputFiles = inputfiles,
  nbins = 100,
  heatmap = TRUE,
  scale = FALSE,
  regionName = "broadPeak",
  importParams = import_params,
  verbose = TRUE,
  fiveP = -1000,
  threeP = 1000,
  smooth = TRUE, 
  transform = NA,
  stranded = TRUE,
  outPrefix = "metagene_SLCR_vs_LCR_BP_2",
  Ylab = "DRIP-seq signal",
  rmOutlier = 0,
  nc = 10
)

# Running with broad Peaks 
slcr <- fread("DRIP_slcrs_annotated.bed")
lcr <- fread("DRIP_lcrs_annotated.bed")
# Keeping most significant peak
slcr <- slcr %>%
  group_by(V14) %>%
  slice_max(V8, n = 1) %>%
  ungroup()
lcr <- lcr %>%
  group_by(V14) %>%
  slice_max(V8, n = 1) %>%
  ungroup()

slcr_bed <- data.frame(
  V1 = slcr$V1,           # chromosome
  V2 = slcr$V2,           # start
  V3 = slcr$V3,           # end
  V4 = slcr$V4,           # peak name
  V5 = slcr$V5,           # score
  V6 = ifelse(grepl("POS", slcr$V14), "+", "-")  # strand conversion
)

lcr_bed <- data.frame(
  V1 = lcr$V1,
  V2 = lcr$V2,
  V3 = lcr$V3,
  V4 = lcr$V4,
  V5 = lcr$V5,
  V6 = ifelse(grepl("POS", lcr$V14), "+", "-")
)

fwrite(slcr_bed, "slcrs_for_genomicplot.bed", 
       sep = "\t", col.names = FALSE, row.names = FALSE)
fwrite(lcr_bed, "lcrs_for_genomicplot.bed", 
       sep = "\t", col.names = FALSE, row.names = FALSE)

slcr <- "./slcrs_for_genomicplot.bed"
lcr <- "./lcrs_for_genomicplot.bed"

# Performing for all bam files 
queryfiles <- c(
  #"/home/msc/Kirthana_2024/post-thesis/epi_multiome_results/dripseq/pp_results_1/aligned/filtered_files/SRR5137204.filtered.bam"
  "/home/msc/Kirthana_2024/post-thesis/epi_multiome_results/dripseq/pp_results_1/aligned/filtered_files/SRR5137201.filtered.bam"
  #"/home/msc/Kirthana_2024/post-thesis/epi_multiome_results/dripseq/pp_results_1/aligned/filtered_files/SRR5137200.filtered.bam"
)

names(queryfiles) <- c(
  "DRIP_IP"
  #"DRIP_IP_rep2",
  #"DRIP_IP_rep3"
)

inputfiles <- c(
  #"/home/msc/Kirthana_2024/post-thesis/epi_multiome_results/dripseq/pp_results_1/aligned/filtered_files/SRR5137203.filtered.bam"
  "/home/msc/Kirthana_2024/post-thesis/epi_multiome_results/dripseq/pp_results_1/aligned/filtered_files/SRR5137202.filtered.bam"
  #"/home/msc/Kirthana_2024/post-thesis/epi_multiome_results/dripseq/pp_results_1/aligned/filtered_files/SRR5137197.filtered.bam"
)

names(inputfiles) <- c(
  "DRIP_input"
  #"DRIP_input_rep2",
  #"DRIP_input_rep3"
)
slcr <- "./SLCRs_unique.bed"
lcr  <- "./LCRs_unique.bed"

centerfiles <- c(lcr, slcr)

names(centerfiles) <- c(
  "LCRs",
  "SLCRs"
)

import_params <- setImportParams(
  offset = 0,
  fix_width = 0,
  fix_point = "start",   
  norm = TRUE,
  useScore = FALSE,
  outRle = TRUE,
  useSizeFactor = FALSE,
  genome = "hg38"
)

p <- plot_region(
  queryFiles = queryfiles,
  centerFiles = centerfiles,
  inputFiles = inputfiles,
  nbins = 100,
  heatmap = TRUE,
  scale = TRUE,                 # IMPORTANT for gene body plots
  regionName = "Gene Body Region",
  importParams = import_params,
  verbose = TRUE,
  fiveP = -3000,                 # upstream of TSS
  threeP = 3000,                 # downstream of TES
  smooth = TRUE,
  transform = NA,
  stranded = TRUE,
  outPrefix = "metagene_SLCR_vs_LCR_curr_un",
  Ylab = "DRIP-seq signal",
  rmOutlier = 0,
  nc = 10
)

# Importing the neccessary files and replotting to save as SVG
setwd("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/dripseq")
library(data.table)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)

read_deeptools_matrix <- function(file){
  
  m <- fread(file, skip = 1)
  
  signal <- m[,7:ncol(m)]
  
  signal
}
slcr <- read_deeptools_matrix("Ratio-over-Input_DRIP_IP_rep2_SLCRs_matrix.tab")
lcr  <- read_deeptools_matrix("Ratio-over-Input_DRIP_IP_rep2_LCRs_matrix.tab")

nbins <- ncol(slcr)

pos <- seq(-3000, 103000, length.out = nbins)

slcr_mean <- colMeans(slcr, na.rm = TRUE)
lcr_mean  <- colMeans(lcr, na.rm = TRUE)

meta_df <- data.frame(
  position = pos,
  SLCRs = slcr_mean,
  LCRs = lcr_mean
)

meta_df_long <- pivot_longer(meta_df, -position,
                             names_to="type",
                             values_to="signal")


p <- ggplot(meta_df_long,
            aes(position, signal, color=type)) +
  # Grey background for gene body
  annotate("rect",
           xmin = 0, xmax = 100000,
           ymin = -Inf, ymax = Inf,
           fill = "grey90", alpha = 0.5) +
  # Use geom_smooth instead of geom_line for smoother curves
  geom_smooth(span = 0.1, se = FALSE, linewidth = 2.2) +
  # span controls the smoothness (lower = less smooth, higher = more smooth)
  
  geom_vline(xintercept = c(0,100000),
             linetype="dashed",
             linewidth=1.5) +
  
  geom_vline(xintercept = c(-3000,103000),
             linetype="dotted",
             alpha=0.5,
             linewidth=1) +
  
  scale_color_manual(values=c(
    SLCRs="#D55E00",
    LCRs="#0072B2"
  )) +
  
  theme_classic(base_size = 16) +
  
  labs(
    title="DRIP-seq Signal of lncRNAs",
    x="Gene Body",
    y="DRIP signal (Ratio over Input)",
    color="lncRNA Category"
  ) +
  
  scale_y_continuous(expand = expansion(mult = c(0.15, 0.15))) +
  
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    
    axis.title.x = element_text(size = 18, face = "bold"),
    axis.title.y = element_text(size = 18, face = "bold"),
    
    legend.title = element_text(size = 20, face = "bold"),
    legend.text = element_text(size = 20, face = "bold"),
    legend.key.size = unit(1.2, "cm"),           # Increase legend key size
    legend.key.width = unit(1.8, "cm"),
    
    plot.title = element_text(size = 24, face = "bold", hjust = 0.5),
    
    plot.margin = margin(20,20,60,20)
  ) +
  guides(color = guide_legend(override.aes = list(linewidth = 2.5))) +
  
  coord_cartesian(xlim = c(0, 100000), clip = "off")

print(p)

ggsave(
  filename = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/dripseq.png",
  plot = p,
  width = 10,
  height = 8,
  dpi = 300
)
ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/dripseq.svg",
  p,
  width = 10,
  height = 8
)
slcr_vals <- as.vector(as.matrix(slcr))
lcr_vals  <- as.vector(as.matrix(lcr))

violin_df <- data.frame(
  signal=c(slcr_vals,lcr_vals),
  type=c(rep("SLCRs",length(slcr_vals)),
         rep("LCRs",length(lcr_vals)))
)

p_violin <- ggplot(violin_df,
                   aes(type, signal, fill=type)) +
  
  geom_violin(trim=TRUE, alpha=0.7) +
  
  geom_boxplot(width=0.15,
               outlier.shape=NA,
               alpha=0.9) +
  
  stat_compare_means(
    comparisons = list(c("SLCRs", "LCRs")),
    method = "wilcox.test",
    label = "p.signif",
    label.x = 1.0,
    label.y = 0.75,
    bracket.size = 0.4,
    tip.length = 0.01
  )+
  
  scale_fill_manual(values=c(
    SLCRs="#D55E00",
    LCRs="#0072B2"
  )) +
  
  labs( title = "DRIP-seq Signal",
       x="lncRNA Category",
       y="DRIP Ratio-over-Input") +
  
  theme_classic(base_size=16) +
  theme(
    legend.position = "none",
    
    # Title
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    
    # Axis titles
    axis.title.x = element_text(size = 18, face = "bold"),
    axis.title.y = element_text(size = 18, face = "bold"),
    
    # Axis tick labels
    axis.text.x = element_text(size = 16, face = "bold"),
    axis.text.y = element_text(size = 16)
  ) + 
  theme(legend.position="none")
print(p_violin)
ggsave(
  filename = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/dripseq_violin.png",
  plot = p_violin,
  width = 4,
  height = 4,
  dpi = 300
)
ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/dripseq_violin.svg",
  p_violin,
  width = 4,
  height = 4
)