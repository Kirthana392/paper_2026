# Enhancer overlap script

## Finding consensus coordinates first from 6 files
## Source: https://screen.wenglab.org/downloads
## ELS extraction (active regions)
# awk -F'\t' '$10 == "dELS" || $10 == "pELS"' nkcell.bed > nkcell_ELS.bed
## Bedtools for finding consensus peaks
# # Count how many cell type files each accession appears in
# Extract accession (col 4) from each ELS file
#cut -f4 bcell_ELS.bed > acc_bcell.txt
#cut -f4 cd14_monocyte_ELS.bed > acc_cd14.txt
#cut -f4 cd4_Tcell_ELS.bed > acc_cd4.txt
#cut -f4 cd8_Tcell_ELS.bed > acc_cd8.txt
#cut -f4 gm12878_ELS.bed > acc_gm12878.txt
#cut -f4 nkcell_ELS.bed > acc_nkcell.txt

# Concatenate all, count how many files each accession appears in
#cat acc_bcell.txt acc_cd14.txt acc_cd4.txt \
#acc_cd8.txt acc_gm12878.txt acc_nkcell.txt \
#| sort | uniq -c | awk '$1 >= 4 {print $2}' \
#> consensus_accessions_4ct.txt

# Check how many consensus enhancers you have
#wc -l consensus_accessions_4ct.txt

#grep -Ff consensus_accessions_4ct.txt cd14_monocyte_ELS.bed \
#>     | cut -f1-4,10 \
#>     > pbmc_consensus_enhancers_4ct.bed

# FInding the number of times the enhancer accession appears
# cat acc_bcell.txt acc_cd14.txt acc_cd4.txt \
#>     acc_cd8.txt acc_gm12878.txt acc_nkcell.txt \
#>     | sort | uniq -c | awk '{print $1}' \
#>     | sort | uniq -c
#82708 1
#24044 2
#12756 3
#8570 4
#8148 5
#11026 6

setwd("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/enhancers/Human_PBMCs")
pbmc_enh <- read.delim("~/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/enhancers/Human_PBMCs/pbmc_consensus_enhancers_4ct.bed", header=FALSE)

# awk -F',' 'NR>1 {print $1"\t"$2"\t"$3"\t"$4}' slcr_nearest_full.csv > slcr_lncrna.bed

# Same for lcr file
#awk -F',' 'NR>1 {print $1"\t"$2"\t"$3"\t"$4}' lcr_nearest_full.csv > lcr_lncrna.bed

# Check they look right
#head slcr_lncrna.bed
#head lcr_lncrna.bed

slcr <- fread("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/slcr_lncrna.bed")
lcr <- fread("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/lcr_lncrna.bed")

slcr <- slcr %>% 
  distinct(V4, .keep_all = T)
lcr <- lcr %>% 
  distinct(V4, .keep_all = T)

write.table(slcr, 
            file = "slcr_lncrna_1.bed",
            sep = "\t",
            quote = FALSE,
            row.names = FALSE,
            col.names = FALSE)

write.table(lcr, 
            file = "lcr_lncrna_1.bed",
            sep = "\t",
            quote = FALSE,
            row.names = FALSE,
            col.names = FALSE)

slcr_enh <- read.delim("~/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/enhancers/Human_PBMCs/slcr_enhancers.bed", header=FALSE)
lcr_enh <- read.delim("~/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/enhancers/Human_PBMCs/lcr_enhancers.bed", header=FALSE)

slcr_all <- fread("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/slcr_nearest_full.csv")
lcr_all <- fread("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/lcr_nearest_full.csv")

slcr <- unique(slcr_all$ID_lncrna)
lcr <- unique(lcr_all$ID_lncrna)

#only keeping lncRNA-enhancer maps those that have a <100 bp relaxation
slcr_enh <- slcr_enh %>% filter(V10 == 0)
lcr_enh <- lcr_enh %>% filter(V10 == 0)

slcr_enh <- slcr_enh %>% distinct(V4, .keep_all = T)
lcr_enh <- lcr_enh %>% distinct(V4, .keep_all = T)

table(slcr_enh$V9)
table(lcr_enh$V9)

# calculating the percentage
slcr_enh_n <- nrow(slcr_enh)
lcr_enh_n <- nrow(lcr_enh)

df <- data.frame(
  Type = c("SLCRs", "LCRs"),
  enhancer_overlap = c(slcr_enh_n, lcr_enh_n),
  total = c(length(slcr), length(lcr))
)
df <- df %>%
  mutate(percent_overlap = enhancer_overlap / total * 100)

library(ggplot2)
library(ggpubr)

category_colors <- c(
  "LCRs"  = "#4F9FD3",
  "SLCRs" = "#E8893C"
)
library(rlang)

`%||%` <- rlang::`%||%`
p <- ggplot(df, aes(x = Type, y = percent_overlap, fill = Type)) +
  geom_col(width = 0.7,
           color = "black",
           linewidth = 0.6) +
  geom_text(
    aes(label = sprintf("%.1f%%", percent_overlap)),
    vjust = -0.5,
    size = 5
  ) +
  scale_fill_manual(values = category_colors) +
  labs(
    title = "Enhancer Overlap Percentage",
    x = "lncRNA category",
    y = "Percentage of lncRNAs (%)"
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
  stat_pvalue_manual(
    data.frame(
      group1 = "LCRs",
      group2 = "SLCRs",
      y.position = max(df$percent_overlap) * 2,
      label = "***"
    ),
    label = "label",
    tip.length = 0.01,
    size = 6
  ) +
  coord_cartesian(ylim = c(0, 100))
print(p)
ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/enhancer_overlap_barplot.png",
  p,
  width = 5,
  height = 5,
  dpi = 300
)

ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/enhancer_overlap_barplot.svg",
  p,
  width = 5,
  height = 5
)