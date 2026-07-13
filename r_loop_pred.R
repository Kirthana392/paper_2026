# Running an R-loop prediction tool
# QmRLFS 

# Preparing the sequence files 
# Primary assembly file in: /home/msc/Kirthana_2024/post-thesis/epi_multiome_results/dripseq/hg38
# GRCh38.primary_assembly.plus_rRNA.fa

# SLCR and LCR files are in: /home/msc/Kirthana_2024/post-thesis/epi_multiome_results/lncrna_pcg_closeby
# slcrs_formatted.bed
# lcrs_formatted.bed
# The unique SLCRs and LCRs are given by 
# SLCRs_unique.bed, LCRs_unique.bed
# Creating separate sequence files 

# Getting fasta sequences using bedtools 
 samtools faidx /home/msc/Kirthana_2024/post-thesis/epi_multiome_results/dripseq/hg38/GRCh38.primary_assembly.plus_rRNA.fa


bedtools getfasta \
-fi /home/msc/Kirthana_2024/post-thesis/epi_multiome_results/dripseq/hg38/GRCh38.primary_assembly.plus_rRNA.fa \
-bed /home/msc/Kirthana_2024/post-thesis/epi_multiome_results/lncrna_pcg_closeby/SLCRs_unique.bed \
-s \
-name \
-fo SLCRs_sequences.fa

bedtools getfasta \
-fi /home/msc/Kirthana_2024/post-thesis/epi_multiome_results/dripseq/hg38/GRCh38.primary_assembly.plus_rRNA.fa \
-bed /home/msc/Kirthana_2024/post-thesis/epi_multiome_results/lncrna_pcg_closeby/LCRs_unique.bed \
-s \
-name \
-fo LCRs_sequences.fa

# Running QmRLFS on it now
# conda activate py2env
# Installing neccessary libraries (BioPython etc)
# Running parallely like so
seqkit split -p 8 SLCRs_sequences.fa
# Running on each section separately
for f in SLCRs_sequences.part_*.fa
do
python QmRLFS-finder.py --model m1 -i $f -o ${f%.fa} &
  done
wait
# Combining into single file
# take header from the first file
head -n 1 LCRs_sequences.part_001.out.table.txt > LCRs_RLFS_all.out.table.txt

# append all other files without headers
for f in LCRs_sequences.part_*.out.table.txt
do
tail -n +2 "$f" >> LCRs_RLFS_all.out.table.txt
done

# Importing here and plotting the propensity graph
setwd("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/dripseq/r_loop_pred")
SLCRs <- read.delim("~/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/dripseq/r_loop_pred/SLCRs_RLFS_all.out.table.txt", header=FALSE)
LCRs <- read.delim("~/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/dripseq/r_loop_pred/LCRs_RLFS_all.out.table.txt", header=FALSE)

colnames <- c(
  "Name",
  "model",
  "location",
  "start_RIZ",
  "end_RIZ",
  "length_RIZ",
  "G_RIZ",
  "Gs3_RIZ",
  "Gs4_RIZ",
  "perc_G_RIZ",
  "sequence_RIZ",
  "Linker",
  "start_REZ",
  "end_REZ",
  "length_REZ",
  "G_REZ",
  "Gs3_REZ",
  "Gs4_REZ",
  "perc_G_REZ",
  "sequence_REZ",
  "strand"
)

colnames(SLCRs) <- colnames
colnames(LCRs) <- colnames

slcr_unique <- unique(SLCRs$Name)
lcr_unique <- unique(LCRs$Name)
length(slcr_unique)
length(lcr_unique)

# Calculate the lengths (counts)
# Load ggplot2
library(ggplot2)

# Given total numbers
total_slcr <- 2623
total_lcr <- 2148

# Calculate the lengths (counts) from your unique objects
slcr_count <- length(slcr_unique)
lcr_count <- length(lcr_unique)

# Calculate fractions
slcr_fraction <- slcr_count / total_slcr
lcr_fraction <- lcr_count / total_lcr

# Create a data frame with both count and fraction information
df <- data.frame(
  Category = factor(c("LCRs", "SLCRs"), levels = c("LCRs", "SLCRs")),
  Count = c(lcr_count, slcr_count),
  Fraction = c(lcr_fraction, slcr_fraction),
  Total = c(total_lcr, total_slcr)
)

# Create labels that show both count and fraction
df$label <- paste0(df$Count, "/", df$Total, "\n(", sprintf("%.1f", df$Fraction * 100), "%)")

# Create the barplot with ggplot2 - text right on top
library(ggplot2)
library(scales)
p <- ggplot(df, aes(x = Category, y = Fraction, fill = Category)) +
  
  geom_col(
    width = 0.7,
    color = "black",
    linewidth = 0.6
  ) +
  
  geom_text(
    aes(label = label),
    vjust = -0.5,
    size = 5
  ) +
  
  scale_fill_manual(
    values = c(
      "LCRs" = "#4F9FD3",
      "SLCRs" = "#E8893C"
    )
  ) +
  
  labs(
    title = "Predicted R-loops in lncRNAs",
    x = "lncRNA Category",
    y = "Percentage of lncRNAs (%)"
  ) +
  
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    limits = c(0, 0.5)
  ) +
  
  theme_classic(base_size = 16) +
  theme(
    legend.position = "none",
    
    # Title
    plot.title = element_text(
      size = 16,
      face = "bold",
      hjust = 0.5
    ),
    
    # Axis titles
    axis.title.x = element_text(
      size = 18,
      face = "bold"
    ),
    axis.title.y = element_text(
      size = 18,
      face = "bold"
    ),
    
    # Axis tick labels
    axis.text.x = element_text(
      size = 16,
      face = "bold"
    ),
    axis.text.y = element_text(
      size = 16
    )
  )

print(p)

ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/rloop_fraction.png",
  p,
  width = 5,
  height = 5,
  dpi = 300
)

ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/rloop_fraction.svg",
  p,
  width = 5,
  height = 5
)

LCRs$perc_G_RIZ <- as.numeric(LCRs$perc_G_RIZ)

# For unique SLCRs and LCRs
SLCRs_un <- SLCRs %>% 
  group_by(Name) %>% 
  slice_max(perc_G_RIZ) %>% 
  ungroup()

# For unique SLCRs and LCRs
LCRs_un <- LCRs %>% 
  group_by(Name) %>% 
  slice_max(perc_G_RIZ) %>% 
  ungroup()

# Perc G RIZ and G REZ
median(SLCRs_un$perc_G_RIZ, na.rm = T)
median(LCRs_un$perc_G_RIZ, na.rm = T)
median(SLCRs_un$perc_G_REZ, na.rm = T)
median(LCRs_un$perc_G_REZ, na.rm = T)

# Length GRIZ and GREZ
median(SLCRs_un$length_RIZ, na.rm = T)
median(LCRs_un$length_RIZ, na.rm = T)

median(SLCRs_un$length_REZ, na.rm = T)
median(LCRs_un$length_REZ, na.rm = T)

# Length of Linker
LCRs_un$Linker <- as.numeric(LCRs_un$Linker)
SLCRs_un$Linker <- as.numeric(SLCRs_un$Linker)
median(SLCRs_un$Linker, na.rm = T)
median(LCRs_un$Linker, na.rm = T)


