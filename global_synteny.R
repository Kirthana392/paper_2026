## Global Synteny (hg38 -> mm39)
# Downloading the neccessary files 
# wget https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToMm39.over.chain.gz
# wget https://hgdownload.soe.ucsc.edu/goldenPath/mm39/liftOver/mm39ToHg38.over.chain.gz
# wget https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_32/gencode.v32.long_noncoding_RNAs.gtf.gz
# wget https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M33/gencode.vM33.primary_assembly.annotation.gtf.gz
# wget https://ftp.ensembl.org/pub/release-84/gtf/mus_musculus/Mus_musculus.GRCm38.84.gtf.gz
# gunzip gencode.vM33.long_noncoding_RNAs.gtf.gz

library(GenomicRanges)
library(rtracklayer)
library(tidyverse)
library(GenomicFeatures)
library(dplyr)
library(ggplot2)
setwd("")
# To be done with both the gencode file as well as the Ensembl
human_gtf <- import("gencode.v32.primary_assembly.annotation.gtf")
human_lncrna <- human_gtf[
  human_gtf$type == "gene" &
    human_gtf$gene_type == "lncRNA"
]

cat("Human lncRNA genes:", length(human_lncrna), "\n")

mouse_gtf <- import("gencode.vM33.primary_assembly.annotation.gtf")
lnc_biotypes <- c(
  "lincRNA",
  "antisense",
  "sense_intronic",
  "sense_overlapping",
  "3prime_overlapping_ncRNA",
  "macro_lncRNA",
  "bidirectional_promoter_lncRNA"
)
mouse_lncrna <- mouse_gtf[
  mouse_gtf$type == "gene" &
    mouse_gtf$gene_type == "lncRNA"
]

cat("Mouse lncRNA genes:", length(mouse_lncrna), "\n")

human_bed <- data.frame(
  chrom  = as.character(seqnames(human_lncrna)),
  start  = start(human_lncrna),
  end    = end(human_lncrna),
  name   = mcols(human_lncrna)$gene_id,
  score  = 0,
  strand = as.character(strand(human_lncrna))
)
mouse_bed <- data.frame(
  chrom  = as.character(seqnames(mouse_lncrna)),
  start  = start(mouse_lncrna),
  end    = end(mouse_lncrna),
  name   = mcols(mouse_lncrna)$gene_id,
  score  = 0,
  strand = as.character(strand(mouse_lncrna))
)
export(human_bed, "gencode.v32.long_noncoding_RNAs.bed", format = "BED")
export(mouse_bed, "gencode.vM33.long_noncoding_RNAs.bed", format = "BED")

setwd()
# Loading human lncRNA annotation
human <- import("gencode.v32.long_noncoding_RNAs.bed", format = "BED")
seqlevelsStyle(human) <- "UCSC"
names(human) <- sub("\\.\\d+$", "", mcols(human)$name)
# Loading mouse lncRNA annotation
mouse <- import("gencode.vM33.long_noncoding_RNAs.bed", format = "BED")
seqlevelsStyle(mouse) <- "UCSC"
names(mouse) <- sub("\\.\\d+$", "", mcols(mouse)$name)
# Loading the chain files

hg38_to_mm39 <-import.chain("hg38ToMm39.over.chain")
mm39_to_hg38 <- import.chain("mm39ToHg38.over.chain")

# Human to Mouse liftover

human_to_mouse <- liftOver(human, hg38_to_mm39)
human_mapped <- unlist(human_to_mouse)
cat("Human lncRNAs lifted to mouse:", length(human_mapped), "/", length(human), "\n")

# Mouse to Human Liftover

mouse_to_human <- liftOver(mouse, mm39_to_hg38)
mouse_mapped <- unlist(mouse_to_human)
cat("mouse lncRNAs lifted to human:", length(mouse_mapped), "/", length(mouse), "\n")

# Bidirectional overlap
# Direction 1 : Human ---> Mouse

dir1 <- findOverlaps(human_to_mouse, mouse, ignore.strand = TRUE)
pairs_dir1 <- data.frame(
  human_id = names(human_to_mouse)[queryHits(dir1)],
  mouse_id = names(mouse)[subjectHits(dir1)]
  ) %>% distinct()

cat("\nDirection 1 (human → mouse):", n_distinct(pairs_dir1$human_id), "human lncRNAs with mouse overlap\n")
dim(pairs_dir1)
# Direction 2 : Mouse ---> Human

dir2 <- findOverlaps(mouse_to_human, human, ignore.strand = TRUE)
pairs_dir2 <- data.frame(
  mouse_id = names(mouse_to_human)[queryHits(dir2)],
  human_id = names(human)[subjectHits(dir2)]
) %>% distinct()

cat("\nDirection 2 (mouse → human):", n_distinct(pairs_dir2$mouse_id), "mouse lncRNAs with human overlap\n")
dim(pairs_dir2)

# Intersecting both directions
key_dir1 <- paste(pairs_dir1$human_id, pairs_dir1$mouse_id, sep = "__")
key_dir2 <- paste(pairs_dir2$human_id, pairs_dir2$mouse_id, sep = "__")

lnc_con_global <- pairs_dir1 %>%
  mutate(key = paste(human_id, mouse_id, sep = "__")) %>%
   filter(key %in% key_dir2) %>%
   dplyr::select(-key) %>%
   distinct

cat("\n── Globally Conserved lncRNAs (lnc_con_global) ──\n")
cat("Total conserved pairs:",          nrow(lnc_con_global), "\n")
cat("Unique conserved human lncRNAs:", n_distinct(lnc_con_global$human_id), "/", length(human), "\n")
cat("Unique conserved mouse lncRNAs:", n_distinct(lnc_con_global$mouse_id), "/", length(mouse), "\n")

slcr <- fread("SLCRs_unique.bed")
lcr <- fread("LCRs_unique.bed")

slcr_mouse <- intersect(lnc_con_global$human_id, slcr$V4)
lcr_mouse <- intersect(lnc_con_global$human_id, lcr$V4)
# Significance tests 
# Chi-square test
tab <- matrix(
  c(685, 1463,
    540, 2083),
  nrow = 2,
  byrow = TRUE
)

rownames(tab) <- c("LCR", "SLCR")
colnames(tab) <- c("Success", "Failure")

tab

chisq.test(tab)

# Proportion test
prop.test(
  x = c(685, 540),
  n = c(2148, 2623)
)

## Plot 

# Bidirectional liftover barplot with chi-square significance

# Data
data <- data.frame(
  category = c("LCRs", "SLCRs"),
  success  = c(685, 540),
  total    = c(2148, 2623)
)
data$percentage <- (data$success / data$total) * 100

# Chi-square test
tab <- matrix(
  c(685, 1463, 540, 2083),
  nrow = 2, byrow = TRUE
)
chi_result <- chisq.test(tab)
p_val <- chi_result$p.value

# Significance label
sig_label <- if (p_val < 0.001) "***" else if (p_val < 0.01) "**" else if (p_val < 0.05) "*" else "ns"

# Colors
category_colors <- c("LCRs" = "#4F9FD3", "SLCRs" = "#E8893C")

# Plot
p <- ggplot(data, aes(x = category, y = percentage, fill = category)) +
  geom_bar(
    stat = "identity",
    width = 0.45,
    color = "black",      # border color
    linewidth = 0.4       # border thickness
  ) +
  
  geom_text(
    aes(label = paste0(round(percentage, 1), "%")),
    vjust = -0.5,
    size = 4,
    fontface = "bold",
    color = "black"
  ) +
  
  annotate(
    "segment",
    x = 1, xend = 1,
    y = max(data$percentage) + 2,
    yend = max(data$percentage) + 5
  ) +
  
  annotate(
    "segment",
    x = 2, xend = 2,
    y = max(data$percentage) + 2,
    yend = max(data$percentage) + 5
  ) +
  
  annotate(
    "segment",
    x = 1, xend = 2,
    y = max(data$percentage) + 5,
    yend = max(data$percentage) + 5
  ) +
  
  annotate(
    "text",
    x = 1.5,
    y = max(data$percentage) + 6.5,
    label = sig_label,
    size = 6,
    fontface = "bold",
    color = "black"
  ) +
  
  #annotate(
   # "text",
   # x = 1.5,
   # y = max(data$percentage) + 9,
    #label = "χ² p < 0.001",
    #size = 3.5,
    #fontface = "bold",
    #color = "black"
 # ) #+
  
  scale_fill_manual(values = category_colors) +
  
  scale_y_continuous(
    limits = c(0, max(data$percentage) + 13),
    expand = c(0, 0),
    labels = function(x) paste0(x)
  ) +
  
  labs(
    title = "Global Synteny: Bidirectional Liftover",
    x = "lncRNA Category",
    y = "Bidirectional liftover (%)"
  ) +
  
  theme_classic(base_size = 13) +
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
    
    axis.text.x = element_text(
      size = 16,
      face = "bold"
    ),
    
    axis.text.y = element_text(
      size = 16,
      face = "bold"
    ),
    
    legend.text = element_text(
      size = 14,
      face = "bold"
    )
  ) 
ggsave(
  filename = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/global_synt.png",
  plot = p,
  width = 5,
  height = 6,
  dpi = 300
)
ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/global_synt.svg",
  p,
  width = 5,
  height = 6
)
print(p)
## Reading the counts data
setwd("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/global_synt")
mouse_counts <- fread("mouse_tpm.txt")
colnames(mouse_counts)[1] <- c("gene_id")

slcr_mouse <- fread("slcr_mouse.csv")
lcr_mouse <- fread("lcr_mouse.csv")

slcr_mouse_counts <- mouse_counts %>% filter(gene_id %in% slcr_mouse$mouse_id)
lcr_mouse_counts <- mouse_counts %>% filter(gene_id %in% lcr_mouse$mouse_id)

# Plotting the median expression 
# Median TPM across tissues
slcr_df <- slcr_mouse_counts %>%
  mutate(Median_TPM = apply(select(., -gene_id), 1, median, na.rm = TRUE)) %>%
  select(gene_id, Median_TPM) %>%
  mutate(Group = "SLCRs")

lcr_df <- lcr_mouse_counts %>%
  mutate(Median_TPM = apply(select(., -gene_id), 1, median, na.rm = TRUE)) %>%
  select(gene_id, Median_TPM) %>%
  mutate(Group = "LCRs")

plot_df <- bind_rows(lcr_df, slcr_df)

# Remove zeros
plot_df <- plot_df %>%
  mutate(log10_Median_TPM = log10(Median_TPM + 1))

# Log10 transform
plot_df <- plot_df %>%
  mutate(log10_Median_TPM = log10(Median_TPM))

# Remove outliers within each group
plot_df_no_outliers <- plot_df %>%
  group_by(Group) %>%
  filter(
    log10_Median_TPM >= quantile(log10_Median_TPM, 0.25) -
      1.5 * IQR(log10_Median_TPM),
    log10_Median_TPM <= quantile(log10_Median_TPM, 0.75) +
      1.5 * IQR(log10_Median_TPM)
  ) %>%
  ungroup()

# Wilcoxon test
wilcox_res <- wilcox.test(
  log10_Median_TPM ~ Group,
  data = plot_df_no_outliers
)

p_label <- paste0("Wilcoxon p = ", signif(wilcox_res$p.value, 3))

category_colors <- c(
  "LCRs" = "#4F9FD3",
  "SLCRs" = "#E8893C"
)

ggplot(plot_df_no_outliers,
       aes(x = Group,
           y = log10_Median_TPM,
           fill = Group)) +
  geom_boxplot(width = 0.6,
               outlier.shape = NA) +
  scale_fill_manual(values = category_colors) +
  annotate(
    "segment",
    x = 1, xend = 2,
    y = max(plot_df_no_outliers$log10_Median_TPM) * 1.05,
    yend = max(plot_df_no_outliers$log10_Median_TPM) * 1.05
  ) +
  annotate(
    "text",
    x = 1.5,
    y = max(plot_df_no_outliers$log10_Median_TPM) * 1.08,
    label = p_label,
    fontface = "bold"
  ) +
  labs(
    x = "",
    y = expression(Log[10]~"(Median TPM)")
  ) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    axis.text = element_text(face = "bold", color = "black"),
    axis.title = element_text(face = "bold", color = "black")
  )

# How many SLCRs and LCRs are expressed in Mouse tissues
# Number of tissues
n_tissues <- ncol(mouse_counts) - 1

# Count non-zero tissues per gene
nonzero_counts <- rowSums(mouse_counts[, -1] > 0, na.rm = TRUE)

# Expressed in majority of tissues
expressed_genes <- mouse_counts$gene_id[
  nonzero_counts > (n_tissues / 2)
]

# Count expressed SLCRs and LCRs
n_slcr_expressed <- sum(slcr_mouse$mouse_id %in% expressed_genes)
n_lcr_expressed  <- sum(lcr_mouse$mouse_id %in% expressed_genes)

cat("Expressed SLCRs:", n_slcr_expressed, "of", nrow(slcr_mouse), "\n")
cat("Expressed LCRs:", n_lcr_expressed, "of", nrow(lcr_mouse), "\n")


plot_df <- data.frame(
  Group = c("LCRs", "SLCRs"),
  Percentage = c(
    100 * n_lcr_expressed / nrow(lcr_mouse),
    100 * n_slcr_expressed / nrow(slcr_mouse)
  )
)

category_colors <- c(
  "LCRs"  = "#4F9FD3",
  "SLCRs" = "#E8893C"
)

p <- ggplot(plot_df,
       aes(x = Group,
           y = Percentage,
           fill = Group)) +
  geom_col(stat = "identity",
           width = 0.45,
           color = "black",      # border color
           linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.1f%%", Percentage)),
            vjust = -0.4,
            size = 5,
            fontface = "bold") +
  scale_fill_manual(values = category_colors) +
  labs(
    title = "Expressed Genes in Mouse",
    x = "lncRNA Category",
    y = "Post-Liftover Expressed Genes (%)"
  ) +
  scale_y_continuous(
    limits = c(0, max(plot_df$Percentage) * 1.15),
    expand = c(0, 0)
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
    
    axis.text.x = element_text(
      size = 16,
      face = "bold"
    ),
    
    axis.text.y = element_text(
      size = 16,
      face = "bold"
    )
  )
ggsave(
  filename = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/expr_global_synt.png",
  plot = p,
  width = 5,
  height = 6,
  dpi = 300
)
ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/expr_global_synt.svg",
  p,
  width = 5,
  height = 6
)
print(p)
# Local Synteny 
# Reading and extracting lncrna and pcg info from mouse gencode file
mouse <- import("gencode.vM33.primary_assembly.annotation.gtf")
seqlevelsStyle(mouse) <- "UCSC"
mouse$gene_id <- sub("\\.\\d+$", "", mouse$gene_id)
table(mouse$gene_type)
head(table(mouse$gene_id))
head(table(mouse$type))

mouse_lncrna <- mouse[
  mouse$type == "gene" &
    mouse$gene_type == "lncRNA"
]
mouse_pcg <- mouse[
  mouse$type == "gene" &
    mouse$gene_type == "protein_coding"
]

mouse_lncrna_bed <- data.frame(
  chrom  = as.character(seqnames(mouse_lncrna)),
  start  = start(mouse_lncrna),
  end    = end(mouse_lncrna),
  name   = mcols(mouse_lncrna)$gene_id,
  score  = 0,
  strand = as.character(strand(mouse_lncrna))
)

mouse_pcg_bed <- data.frame(
  chrom  = as.character(seqnames(mouse_pcg)),
  start  = start(mouse_pcg),
  end    = end(mouse_pcg),
  name   = mcols(mouse_pcg)$gene_id,
  score  = 0,
  strand = as.character(strand(mouse_pcg))
)
export(mouse_lncrna_bed, "mouse_lncrna.bed", format = "BED")
export(mouse_pcg_bed, "mouse_pcg.bed", format = "BED")

system(paste("bedtools closest -a mouse_pcg.bed -b mouse_lncrna.bed -d> pcg_lncrna_nearest_mouse.bed"))

mouse_nearest_pairs <- fread("pcg_lncrna_nearest_mouse.bed")
colnames(mouse_nearest_pairs) <- c("chr_pcg", "start_pcg", "end_pcg", "ID_pcg", "score_pcg","strand_pcg", "chr_lncrna", "start_lncrna", "end_lncrna", "ID_lncrna", "score_lncrna", "strand_lncrna","distance")
mouse_nearest_pairs <- mouse_nearest_pairs %>% mutate(Log_dist = log10(distance))

p <- ggplot(mouse_nearest_pairs, aes(x = Log_dist)) +
  geom_density(fill = "#8E44AD", alpha = 0.5) +
  labs(
    x = "Log10 Distance",
    y = "Density",
    title = "Density Distribution of Pairwise Distances"
  ) +
  theme_classic()
print(p)

fwrite(mouse_nearest_pairs, "mouse_nearest_pairs.csv")
mouse_nearest_pairs <- fread("mouse_nearest_pairs.csv")
# Importing human pairs 
human_nearest_pairs <- fread("pcg_lncrna_nearest_human.csv")
human_nearest_pairs <- human_nearest_pairs %>% 
  mutate(score_pcg = 0, score_lncrna = 0) %>% 
  dplyr::select(chr_pcg, start_pcg, end_pcg, ID_pcg, score_pcg,strand_pcg, chr_lncrna, start_lncrna, end_lncrna, ID_lncrna, score_lncrna, strand_lncrna,distance, Log_dist)

# Lifting over the coordinates  
hg38_to_mm39 <-import.chain("hg38ToMm39.over.chain")
lncrna <- human_nearest_pairs %>%
  dplyr::select(chr_lncrna, start_lncrna, end_lncrna,
                ID_lncrna, score_lncrna, strand_lncrna) %>%
  distinct(ID_lncrna, .keep_all = TRUE)

pcg <- human_nearest_pairs %>%
  dplyr::select(chr_pcg, start_pcg, end_pcg,
                ID_pcg, score_pcg, strand_pcg) %>%
  distinct(ID_pcg, .keep_all = TRUE)

# preparing granges objects
lncrna_gr <- makeGRangesFromDataFrame(
  lncrna,
  keep.extra.columns = TRUE,
  seqnames.field     = "chr_lncrna",
  start.field        = "start_lncrna",
  end.field          = "end_lncrna",
  strand.field       = "strand_lncrna"
)
names(lncrna_gr) <- lncrna$ID_lncrna
pcg_gr <- makeGRangesFromDataFrame(
  pcg,
  keep.extra.columns = TRUE,
  seqnames.field     = "chr_pcg",
  start.field        = "start_pcg",
  end.field          = "end_pcg",
  strand.field       = "strand_pcg"
)
names(pcg_gr) <- pcg$ID_pcg
lncrna_lifted <- liftOver(lncrna_gr, hg38_to_mm39)
pcg_lifted    <- liftOver(pcg_gr,    hg38_to_mm39)

lncrna_lifted_ids <- names(lncrna_lifted)[lengths(lncrna_lifted) > 0]
pcg_lifted_ids    <- names(pcg_lifted)[lengths(pcg_lifted) > 0]

# Converting to a dataframe to get mouse coordinates also
lncrna_lifted_df <- as.data.frame(unlist(lncrna_lifted)) %>%
  dplyr::rename(
    mouse_chr_lncrna    = seqnames,
    mouse_start_lncrna  = start,
    mouse_end_lncrna    = end,
    mouse_strand_lncrna = strand
  ) %>%
  dplyr::select(ID_lncrna, mouse_chr_lncrna,        # ID_lncrna already there
                mouse_start_lncrna, mouse_end_lncrna,
                mouse_strand_lncrna)

pcg_lifted_df <- as.data.frame(unlist(pcg_lifted)) %>%
  dplyr::rename(
    mouse_chr_pcg    = seqnames,
    mouse_start_pcg  = start,
    mouse_end_pcg    = end,
    mouse_strand_pcg = strand
  ) %>%
  dplyr::select(ID_pcg, mouse_chr_pcg,              # ID_pcg already there
                mouse_start_pcg, mouse_end_pcg,
                mouse_strand_pcg)

# Getting the Mouse gene IDs
mouse_gtf <- import("gencode.vM33.primary_assembly.annotation.gtf")
names(mouse_gtf) <- sub("\\.\\d+$", "", mcols(mouse_gtf)$name)
mouse_genes <- mouse_gtf[mouse_gtf$type == "gene"]


# Getting mouse IDs for the lncRNA
hits_lncrna <- findOverlaps(unlist(lncrna_lifted), mouse_genes)
lncrna_mouse_ids <- data.frame(
  human_lncRNA_id  = names(unlist(lncrna_lifted))[queryHits(hits_lncrna)],
  mouse_gene_id    = mouse_genes$gene_id[subjectHits(hits_lncrna)],
  mouse_gene_name  = mouse_genes$gene_name[subjectHits(hits_lncrna)],
  mouse_biotype    = mouse_genes$gene_biotype[subjectHits(hits_lncrna)]
) %>%
  # clean up name suffix if present e.g. ENSG000001.1 → ENSG000001
  mutate(human_lncRNA_id = sub("\\..*$", "", human_lncRNA_id)) %>%
  distinct()