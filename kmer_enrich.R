### ---- SEQUENCE BASED ANALYSIS ---- ###
# Conducting a kmer enrichment analysis of SLCRs and LCRs full gene body

# Files are in the server (What was made for QMRLFS)
# /home/msc/Kirthana_2024/post-thesis/epi_multiome_results/dripseq/r_loop_pred
# Working directory: /home/msc/Kirthana_2024/post-thesis/epi_multiome_results/kmer_enrich

library(Biostrings)
library(dplyr)
library(ggplot2)

lcr <- readDNAStringSet("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/kmer_enrich/LCRs_sequences.fa")
slcr <- readDNAStringSet("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/kmer_enrich/SLCRs_sequences.fa")

# GC percentage per sequence
gc_lcr <- rowSums(letterFrequency(lcr, letters = c("G","C"), as.prob = TRUE)) * 100
gc_slcr <- rowSums(letterFrequency(slcr, letters = c("G","C"), as.prob = TRUE)) * 100

gc_lcr_pct <- gc_lcr
gc_slcr_pct <- gc_slcr
# Mean GC percentage
df_gc <- data.frame(
  Type = c("LCRs", "SLCRs"),
  GC_percent = c(
    mean(gc_lcr_pct),
    mean(gc_slcr_pct)
  )
)

category_colors <- c(
  "LCRs" = "#4F9FD3",
  "SLCRs" = "#E8893C"
)

p <- ggplot(df_gc, aes(x = Type, y = GC_percent, fill = Type)) +
  geom_col(width = 0.7,
           color = "black",
           linewidth = 0.6) +
  geom_text(
    aes(label = sprintf("%.1f%%", GC_percent)),
    vjust = -0.5,
    size = 5
  ) +
  scale_fill_manual(values = category_colors) +
  labs(
    title = "GC Content",
    x = "lncRNA category",
    y = "Mean GC content (%)"
  ) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    plot.title = element_text(
      size = 16,
      face = "bold",
      hjust = 0.5
    ),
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
  ) +
  coord_cartesian(
    ylim = c(0, max(df_gc$GC_percent) * 1.2)
  ) + ylim(0,100)

print(p)

ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/GC_content_barplot.png",
  p,
  width = 5,
  height = 5,
  dpi = 300
)

ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/GC_content_barplot.svg",
  p,
  width = 5,
  height = 5
)

# Running Homer
# Target file - SLCR
# Background file - LCR

cmd <- paste(
    "export PATH=$PATH:/home/msc/Kirthana_2024/post-thesis/groseq/homer/bin &&",
    "findMotifs.pl", 
    "LCRs_sequences.fa",
    "fasta",
    "SLCR_vs_LCR",
    "-fasta", "SLCRs_sequences.fa",
    "-len 4,5,6",
    "-norevopp",
    "-S 25",
    "-p 20")
system(cmd)


## Defining promoters (TSS +/- 1kb)
# /home/msc/Kirthana_2024/post-thesis/epi_multiome_results/lncrna_pcg_closeby
library(readr)
library(dplyr)

bed <- read_tsv("LCRs_unique.bed", col_names = FALSE)
colnames(bed) <- c("chr", "start", "end", "name", "score", "strand")

# TSS is defined based on strand 
# + strand - TSS = start
# - strand - TSS = end

bed_TSS <- bed %>% mutate(TSS = ifelse(strand == "+", start, end),
	TSS_start = pmax(TSS - 1000, 0),
	TSS_end = TSS + 1000) %>%
	select(chr, TSS_start, TSS_end, name, strand)

write_tsv(bed_TSS, "/home/msc/Kirthana_2024/post-thesis/epi_multiome_results/kmer_enrich/LCRs_TSS_1kb_window.bed", col_names = FALSE)

# Extracting the TSS regions from the sequence fasta file 
# samtools faidx /home/msc/Kirthana_2024/post-thesis/epi_multiome_results/dripseq/hg38/GRCh38.primary_assembly.plus_rRNA.fa

system(paste("bedtools", "getfasta", 
"-fi /home/msc/Kirthana_2024/post-thesis/epi_multiome_results/dripseq/hg38/GRCh38.primary_assembly.plus_rRNA.fa", 
"-bed SLCRs_TSS_1kb_window.bed", 
"-s", 
"-name", 
"-fo SLCRs_promoter_sequences.fa"))

system(paste("bedtools", "getfasta", 
"-fi /home/msc/Kirthana_2024/post-thesis/epi_multiome_results/dripseq/hg38/GRCh38.primary_assembly.plus_rRNA.fa", 
"-bed LCRs_TSS_1kb_window.bed", 
"-s", 
"-name", 
"-fo LCRs_promoter_sequences.fa"))

# Now running kmer_enrich on the promoter regions
cmd <- paste(
    "export PATH=$PATH:/home/msc/Kirthana_2024/post-thesis/groseq/homer/bin &&",
    "findMotifs.pl", 
    "LCRs_promoter_sequences.fa",
    "fasta",
    "LCR_vs_SLCR_Prom",
    "-fasta", "SLCRs_promoter_sequences.fa",
    "-len 4,5,6",
    "-norevopp",
    "-S 25",
    "-p 20")
system(cmd)

# Plotting kmer enrichment 
library(data.table)
library(ggplot2)
library(dplyr)
setwd("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/kmer_enrich")
kmers <- fread("knownResults_lcr_slcr.txt")
kmers <- fread("knownResults_slcr_lcr.txt")

# promoter kmers

kmers <- fread("knownResults_slcr_lcr_prom.txt")
kmers <- fread("knownResults_lcr_slcr_prom.txt")

top <- kmers %>%
  arrange(`P-value`) %>%
  slice_head(n = 20) %>%
  mutate(
    motif = factor(`Motif Name`, levels = rev(`Motif Name`)),
    logP = -log10(`P-value`)
  )
kmers <- kmers %>%
  mutate(
    `P-value` = as.numeric(`P-value`)
  )
p <- ggplot(top, aes(x = logP, y = motif)) +
  geom_col(fill = "#E8893C") +
  theme_classic() +
  labs(
    x = expression(-log[10](P~value)),
    y = "SLCR vs LCRs Promoters Enriched Motifs"
  )
ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/slcr_vs_lcr_prom.png",
  p,
  width = 12,
  height = 7,
  dpi = 300
)

ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/slcr_vs_lcr_prom.svg",
  p,
  width = 12,
  height = 7
)
print(p)
