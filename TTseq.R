# TT-seq analysis
# Preliminary RNA-seq checking
library(dplyr)
library(stringr)

gtf <- read.delim("~/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/ttseq/GSE85201_4e_unique_anno_refinedTypes_finalSet.gtf.gz", header=FALSE, comment.char="#")

table(gtf$V3)
lncRNA <- gtf %>%
  filter(V3 %in% c("lincRNA", "ncRNA"))
protein_coding <- gtf %>% 
  filter(V3 %in% c("protein_coding"))

lncRNA <- lncRNA %>%
  mutate(
    ID = str_extract(V9, "(?<=gene_id\\s)ENSG\\d+(?:\\.\\d+)?") %>%
      str_remove("\\.\\d+$")
  )
sum(is.na(lncRNA$ID))

protein_coding <- protein_coding %>%
  mutate(
    ID = str_extract(V9, "(?<=gene_id\\s)ENSG\\d+(?:\\.\\d+)?") %>%
      str_remove("\\.\\d+$")
  )

# Overlapping the coordinates with SLCRs and LCR coordinates
slcrs <- fread("slcr_nearest_full.csv")
lcrs <- fread("lcr_nearest_full.csv")

slcrs <- slcrs %>% distinct(ID_lncrna, .keep_all = T)
lcrs <- lcrs %>% distinct(ID_lncrna, .keep_all = T)

## Writing bed files 
slcr_bed <- slcrs %>%
  transmute(
    chrom = chr_lncrna,
    chromStart = start_lncrna - 1,   # BED is 0-based
    chromEnd = end_lncrna,
    name = ID_lncrna,
    score = 0,
    strand = strand_lncrna
  )

lcr_bed <- lcrs %>%
  transmute(
    chrom = chr_lncrna,
    chromStart = start_lncrna - 1,
    chromEnd = end_lncrna,
    name = ID_lncrna,
    score = 0,
    strand = strand_lncrna
  )

fwrite(slcr_bed,
       "SLCRs.bed",
       sep = "\t",
       col.names = FALSE)

fwrite(lcr_bed,
       "LCRs.bed",
       sep = "\t",
       col.names = FALSE)

lncRNA_gtf_bed <- lncRNA %>%
  transmute(
    chrom = V1,
    chromStart = V4 - 1,  
    chromEnd = V5,
    name = ID,
    score = 0,
    strand = V7
  )
fwrite(lncRNA_gtf_bed,
       "lncRNA_gtf.bed",
       sep = "\t",
       col.names = FALSE)
setwd("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/ttseq")
system(paste("bedtools sort -i SLCRs.bed > SLCRs_sort.bed"))
system(paste("bedtools sort -i LCRs.bed > LCRs_sort.bed"))
system(paste("bedtools sort -i lncRNA_gtf.bed > lncRNA_gtf_sort.bed"))

system(paste("bedtools closest -a SLCRs_sort.bed -b lncRNA_gtf_sort.bed -d>SLCRs_ttseq.bed"))
system(paste("bedtools closest -a LCRs_sort.bed -b lncRNA_gtf_sort.bed -d>LCRs_ttseq.bed"))

# Keeping only those < 100 bp
SLCRs_ttseq <- SLCRs_ttseq %>% filter(V13 <= 100)
LCRs_ttseq <- LCRs_ttseq %>% filter(V13 <= 100)

# Reading the RNAseq counts file 
tpm_counts <- fread("GSE85201_norm_counts_TPM_GRCh38.p13_NCBI.tsv") 
## Converting Entrez IDs to ENSEMBL
library(AnnotationDbi)
library(org.Hs.eg.db)

entrez_ids <- as.character(tpm_counts$GeneID)
map <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = entrez_ids,
  keytype = "ENTREZID",
  columns = c("ENSEMBL", "SYMBOL")
)
head(map)
map <- map %>%
  dplyr::filter(!is.na(ENSEMBL)) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)

# Adding it to the tpm counts 
tpm_counts <- tpm_counts %>%
  mutate(GeneID = as.character(GeneID)) %>%
  left_join(map, by = c("GeneID" = "ENTREZID")) %>%
  select(-SYMBOL) %>%
  relocate(ENSEMBL)

# SLCR counts 
slcr_counts <- tpm_counts %>% 
  filter(ENSEMBL %in% SLCRs_ttseq$V4)
lcr_counts <- tpm_counts %>% 
  filter(ENSEMBL %in% LCRs_ttseq$V4)

slcr_counts <- slcr_counts %>% select("ENSEMBL"  ,  "GeneID"   ,  "GSM2260187", "GSM2260188" ,"GSM2260189", "GSM2260190" ,"GSM2260191", "GSM2260192","GSM2260193", "GSM2260194")
lcr_counts <- lcr_counts %>% select("ENSEMBL"  ,  "GeneID"   ,  "GSM2260187", "GSM2260188" ,"GSM2260189", "GSM2260190" ,"GSM2260191", "GSM2260192","GSM2260193", "GSM2260194")

slcr_long <- slcr_counts %>%
  pivot_longer(
    cols = starts_with("GSM"),
    names_to = "sample",
    values_to = "expression"
  )
slcr_long <- slcr_long %>%
  mutate(
    time = factor(time,
                  levels = c("0 min", "5 min", "10 min", "15 min"))
  )
slcr_long <- slcr_long %>%
  mutate(
    time = case_when(
      sample %in% c("GSM2260187", "GSM2260188") ~ "0 min",
      sample %in% c("GSM2260189", "GSM2260190") ~ "5 min",
      sample %in% c("GSM2260191", "GSM2260192") ~ "10 min",
      sample %in% c("GSM2260193", "GSM2260194") ~ "15 min"
    )
)
lcr_long <- lcr_counts %>%
  pivot_longer(
    cols = starts_with("GSM"),
    names_to = "sample",
    values_to = "expression"
  )
lcr_long <- lcr_long %>%
  mutate(
    time = case_when(
      sample %in% c("GSM2260187", "GSM2260188") ~ "0 min",
      sample %in% c("GSM2260189", "GSM2260190") ~ "5 min",
      sample %in% c("GSM2260191", "GSM2260192") ~ "10 min",
      sample %in% c("GSM2260193", "GSM2260194") ~ "15 min"
    )
  )

slcr_median <- slcr_long %>%
  group_by(time) %>%
  summarise(median_expression = median(expression, na.rm = TRUE)) %>%
  mutate(type = "SLCRs")

lcr_median <- lcr_long %>%
  group_by(time) %>%
  summarise(median_expression = median(expression, na.rm = TRUE)) %>%
  mutate(type = "LCRs")

combined_median <- bind_rows(slcr_median, lcr_median)
combined_median <- combined_median %>%
  mutate(
    time = factor(time,
                  levels = c("0 min", "5 min", "10 min", "15 min"))
  )
category_colors <- c("SLCRs" = "#E8893C", 
                     "LCRs" = "#4F9FD3") 
ggplot(combined_median,
       aes(x = time,
           y = median_expression,
           color = type,
           group = type)) +
  geom_line(size = 1) +
  geom_point(size = 3) +
  scale_color_manual(values = category_colors) +
  theme_minimal() +
  labs(
    title = "Median expression over time",
    x = "Time",
    y = "Median expression",
    color = "Group"
  ) + ylim(0,10)

# For PCGs now
slcrs <- fread("slcr_nearest_full.csv")
lcrs <- fread("lcr_nearest_full.csv")

pcg_slcr <- slcrs %>% distinct(ID_pcg, .keep_all = T)
pcg_lcr <- lcrs %>% distinct(ID_pcg, .keep_all = T)

pcg_pos_slcr <- pcg_slcr %>% filter(expression_category == "SLCR_POS")
pcg_neg_slcr <- pcg_slcr %>% filter(expression_category == "SLCR_NEG")
pcg_pos_lcr <- pcg_lcr %>% filter(expression_category == "LCR_POS")
pcg_neg_lcr <- pcg_lcr %>% filter(expression_category == "LCR_NEG")

pcg_pos <- bind_rows(pcg_pos_lcr, pcg_pos_slcr)
pcg_neg <- bind_rows(pcg_neg_lcr, pcg_neg_slcr)

# Making bed
pcg_pos_bed <- pcg_pos %>%
  transmute(
    chrom = chr_pcg,
    chromStart = start_pcg - 1,
    chromEnd = end_pcg,
    name = ID_pcg,
    score = 0,
    strand = strand_pcg
  )

pcg_neg_bed <- pcg_neg %>%
  transmute(
    chrom = chr_pcg,
    chromStart = start_pcg - 1,
    chromEnd = end_pcg,
    name = ID_pcg,
    score = 0,
    strand = strand_pcg
  )

fwrite(pcg_pos_bed, "PCG_pos.bed", sep = "\t", col.names = FALSE)
fwrite(pcg_neg_bed, "PCG_neg.bed", sep = "\t", col.names = FALSE)

pcg_gtf_bed <- protein_coding %>%
  transmute(
    chrom = V1,
    chromStart = V4 - 1,  
    chromEnd = V5,
    name = ID,
    score = 0,
    strand = V7
  )
fwrite(pcg_gtf_bed,
       "pcg_gtf.bed",
       sep = "\t",
       col.names = FALSE)
system(paste("bedtools sort -i pcg_gtf.bed > pcg_gtf_sort.bed"))
system(paste("bedtools sort -i PCG_pos.bed > PCG_pos_sort.bed"))
system(paste("bedtools sort -i PCG_neg.bed > PCG_neg_sort.bed"))


system(paste("bedtools closest -a PCG_pos_sort.bed -b pcg_gtf_sort.bed -d>PCG_pos_ttseq.bed"))
system(paste("bedtools closest -a PCG_neg_sort.bed -b pcg_gtf_sort.bed -d>PCG_neg_ttseq.bed"))

PCG_pos_ttseq <- fread("PCG_pos_ttseq.bed")
PCG_neg_ttseq <- fread("PCG_neg_ttseq.bed")

PCG_pos_ttseq <- PCG_pos_ttseq %>% filter(V13 <= 100)
PCG_neg_ttseq <- PCG_neg_ttseq %>% filter(V13 <= 100)

pcg_pos_counts <- tpm_counts %>%
  filter(ENSEMBL %in% PCG_pos_ttseq$V4)

pcg_neg_counts <- tpm_counts %>%
  filter(ENSEMBL %in% PCG_neg_ttseq$V4)
pcg_pos_counts <- pcg_pos_counts %>%
  select(ENSEMBL, GeneID,
         GSM2260187, GSM2260188,
         GSM2260189, GSM2260190,
         GSM2260191, GSM2260192,
         GSM2260193, GSM2260194)

pcg_neg_counts <- pcg_neg_counts %>%
  select(ENSEMBL, GeneID,
         GSM2260187, GSM2260188,
         GSM2260189, GSM2260190,
         GSM2260191, GSM2260192,
         GSM2260193, GSM2260194)

pcg_pos_long <- pcg_pos_counts %>%
  pivot_longer(
    cols = starts_with("GSM"),
    names_to = "sample",
    values_to = "expression"
  )

pcg_neg_long <- pcg_neg_counts %>%
  pivot_longer(
    cols = starts_with("GSM"),
    names_to = "sample",
    values_to = "expression"
  )
pcg_pos_long <- pcg_pos_long %>%
  mutate(
    time = case_when(
      sample %in% c("GSM2260187", "GSM2260188") ~ "0 min",
      sample %in% c("GSM2260189", "GSM2260190") ~ "5 min",
      sample %in% c("GSM2260191", "GSM2260192") ~ "10 min",
      sample %in% c("GSM2260193", "GSM2260194") ~ "15 min"
    )
  )

pcg_neg_long <- pcg_neg_long %>%
  mutate(
    time = case_when(
      sample %in% c("GSM2260187", "GSM2260188") ~ "0 min",
      sample %in% c("GSM2260189", "GSM2260190") ~ "5 min",
      sample %in% c("GSM2260191", "GSM2260192") ~ "10 min",
      sample %in% c("GSM2260193", "GSM2260194") ~ "15 min"
    )
  )
pcg_pos_long <- pcg_pos_long %>%
  mutate(time = factor(time, levels = c("0 min","5 min","10 min","15 min")))

pcg_neg_long <- pcg_neg_long %>%
  mutate(time = factor(time, levels = c("0 min","5 min","10 min","15 min")))

pcg_pos_median <- pcg_pos_long %>%
  group_by(time) %>%
  summarise(median_expression = median(expression, na.rm = TRUE)) %>%
  mutate(type = "PCG_pos")

pcg_neg_median <- pcg_neg_long %>%
  group_by(time) %>%
  summarise(median_expression = median(expression, na.rm = TRUE)) %>%
  mutate(type = "PCG_neg")
pcg_combined_median <- bind_rows(pcg_pos_median, pcg_neg_median)

pcg_colors <- c("PCG_pos" = "gray10",
                "PCG_neg" = "gray")

ggplot(pcg_combined_median,
       aes(x = time,
           y = median_expression,
           color = type,
           group = type)) +
  geom_line(size = 1) +
  geom_point(size = 3) +
  scale_color_manual(values = pcg_colors) +
  theme_minimal() +
  labs(
    title = "PCG median expression over time",
    x = "Time",
    y = "Median expression",
    color = "Group"
  ) + ylim(0, 30)


## This was run on the server
# /home/msc/Kirthana_2024/post-thesis/epi_multiome_results/lncrna_pcg_closeby/ttseq
slcrs <- fread("slcr_nearest_full.csv")
lcrs <- fread("lcr_nearest_full.csv")

library(rtracklayer)
library(GenomicRanges)
library(data.table)
library(ggplot2)

# Making pairwise bed files
slcrs <- slcrs %>%
  mutate(pairID = paste(ID_lncrna, ID_pcg, sep = "-"))

slcrs_l <- slcrs %>% select(chr_lncrna, start_lncrna, end_lncrna, ID_lncrna, strand_lncrna, pairID) %>%  
  mutate(gene_type = "lncRNA")
colnames(slcrs_l) <- c("chrom","start","end","gene_id","strand","pair_id","gene_type")

slcr_pcg <- slcrs %>% select(chr_pcg, start_pcg, end_pcg, ID_pcg, strand_pcg, pairID) %>% 
  mutate(gene_type = "PCG")
colnames(slcr_pcg) <- c("chrom","start","end","gene_id","strand","pair_id","gene_type")

slcrs <- bind_rows(slcrs_l, slcr_pcg)

# lcrs
lcrs <- lcrs %>%
  mutate(pairID = paste(ID_lncrna, ID_pcg, sep = "-"))

lcrs_l <- lcrs %>% select(chr_lncrna, start_lncrna, end_lncrna, ID_lncrna, strand_lncrna, pairID) %>%  
  mutate(gene_type = "lncRNA")
colnames(lcrs_l) <- c("chrom","start","end","gene_id","strand","pair_id","gene_type")

lcr_pcg <- lcrs %>% select(chr_pcg, start_pcg, end_pcg, ID_pcg, strand_pcg, pairID) %>% 
  mutate(gene_type = "PCG")
colnames(lcr_pcg) <- c("chrom","start","end","gene_id","strand","pair_id","gene_type")

lcrs <- bind_rows(lcrs_l, lcr_pcg)
lncrna_pcg <- bind_rows(slcrs, lcrs)
# Write as BED files
write.table(slcrs,
            file = "slcrs.bed",
            sep = "\t",
            quote = FALSE,
            row.names = FALSE,
            col.names = FALSE)

write.table(lcrs,
            file = "lcrs.bed",
            sep = "\t",
            quote = FALSE,
            row.names = FALSE,
            col.names = FALSE)

write.table(lncrna_pcg,
            file = "lncrna_pcg.bed",
            sep = "\t",
            quote = FALSE,
            row.names = FALSE,
            col.names = FALSE)
bw_dir <- './'
out_dir <- "Output"
pairs_bed <- "lncrna_pcg.bed"
dir.create(out_dir, recursive = T, showWarnings = T)

manifest <- data.table(
  gsm       = c("GSM2260187",
                "GSM2260189",
                "GSM2260191",
                "GSM2260193"),
  timepoint = c(0, 5, 10, 15),
  watson    = c(
    "GSM2260187_Jurkat_L_00min_1_AACCAG.bam_antisenseCorrectedCoverage_watson.bigWig",
    "GSM2260189_Jurkat_L_05min_1_AGTGAG.bam_antisenseCorrectedCoverage_watson.bigWig",
    "GSM2260191_Jurkat_L_10min_1_ACCTCA.bam_antisenseCorrectedCoverage_watson.bigWig",
    "GSM2260193_Jurkat_L_15min_1_AAGCCT.bam_antisenseCorrectedCoverage_watson.bigWig"
  ),
  crick     = c(
    "GSM2260187_Jurkat_L_00min_1_AACCAG.bam_antisenseCorrectedCoverage_crick.bigWig",
    "GSM2260189_Jurkat_L_05min_1_AGTGAG.bam_antisenseCorrectedCoverage_crick.bigWig",
    "GSM2260191_Jurkat_L_10min_1_ACCTCA.bam_antisenseCorrectedCoverage_crick.bigWig",
    "GSM2260193_Jurkat_L_15min_1_AAGCCT.bam_antisenseCorrectedCoverage_crick.bigWig"
  )
)

# Build full local paths and confirm every file exists
manifest[, watson_path := file.path(bw_dir, watson)]
manifest[, crick_path  := file.path(bw_dir, crick)]

missing <- manifest[!file.exists(watson_path) | !file.exists(crick_path)]
if (nrow(missing) > 0) {
  message("WARNING: missing files for the following samples (will be skipped):")
  print(missing[, .(gsm, timepoint)])
}
manifest <- manifest[file.exists(watson_path) & file.exists(crick_path)]
stopifnot("No valid bigWig pairs found – check bw_dir." = nrow(manifest) > 0)

# Loading SLCR-PCG pairs
pairs_dt <- fread(pairs_bed)
colnames(pairs_dt) <- c("chrom","start","end","gene_id","strand","pair_id","gene_type")
# Convert to GRanges (BED 0-based start → 1-based)
pairs_gr <- GRanges(
  seqnames = pairs_dt$chrom,
  ranges   = IRanges(pairs_dt$start + 1L, pairs_dt$end),
  strand   = pairs_dt$strand,
  gene_id  = pairs_dt$gene_id,
  gene_type= pairs_dt$gene_type,
  pair_id  = pairs_dt$pair_id
)

# Strand-aware signal extraction
# Watson bigWig = plus-strand coverage  → sense signal for "+" strand genes
# Crick  bigWig = minus-strand coverage → sense signal for "-" strand genes
# Returns one mean-coverage value per region in gr.
extract_sense_signal <- function(gr, watson_path, crick_path) {
  w <- import(watson_path, which=gr, as="RleList")
  c <- import(crick_path,  which=gr, as="RleList")
  
  vapply(seq_along(gr), function(i) {
    chrom  <- as.character(seqnames(gr)[i])
    s      <- start(gr)[i]
    e      <- end(gr)[i]
    strand <- as.character(strand(gr)[i])
    rle    <- if (strand == "+") w else c
    if (!chrom %in% names(rle)) return(NA_real_)
    mean(as.numeric(rle[[chrom]][s:e]), na.rm=TRUE)
  }, numeric(1))
}

# Extracting signal across all timepoints
signal_list <- vector("list", nrow(manifest))

for (i in seq_len(nrow(manifest))) {
  row <- manifest[i]
  message("Extracting: ", row$gsm, " | ", row$timepoint, " min ...")
  
  sig <- extract_sense_signal(pairs_gr, row$watson_path, row$crick_path)
  
  signal_list[[i]] <- data.table(
    gene_id   = pairs_gr$gene_id,
    gene_type = pairs_gr$gene_type,
    pair_id   = pairs_gr$pair_id,
    timepoint = row$timepoint,
    signal    = sig
  )
}
signal_dt <- rbindlist(signal_list)
fwrite(signal_dt, file.path(out_dir, "raw_signal_long_all.csv"))
message("Saved: raw_signal_long.csv")

# ---- 6. Per-gene normalization -----------------------------------------------
# Scale each gene's signal to its own [0,1] range across the four timepoints.
# This puts SLCRs (low absolute signal) and PCGs (higher signal) on the same
# scale. Replace with spike-in factors here if you have them.
signal_dt <- fread("./Output/raw_signal_long.csv")
signal_dt <- fread("./Output/raw_signal_long_slcr.csv")


signal_dt[, max_signal  := max(signal, na.rm=TRUE), by = gene_id]
signal_dt[, norm_signal := fifelse(max_signal > 0, signal / max_signal, 0)]

## Added ---
# The distribution of normalized signal is plotted
library(ggplot2)

p <- ggplot(
  signal_dt[gene_type %in% c("lncRNA", "PCG")],
  aes(x = norm_signal,
      colour = gene_type,
      fill = gene_type)
) +
  geom_density(alpha = 0.3, linewidth = 1) +
  labs(
    x = "Normalized signal",
    y = "Density",
    colour = "Gene Type",
    fill = "Gene Type",
    title = "Distribution of normalized signal in lncRNA and target PCGs"
  ) +
  theme_classic()

# Display the plot
print(p)

# Save the plot
ggsave(
  filename = "lncRNA_PCG_norm_signal_density.pdf",
  plot = p,
  width = 6,
  height = 4,
  dpi = 300
)

# Alternatively, save as PNG
ggsave(
  filename = "lncRNA_PCG_norm_signal_density.png",
  plot = p,
  width = 6,
  height = 4,
  dpi = 300
)
# ---- 7. Expression calling ---------------------------------------------------
# A gene is called "expressed" at a timepoint if its normalized signal
# reaches at least expr_threshold of its own peak. Adjust as needed.
expr_threshold <- 0.5
signal_dt[, expressed := norm_signal >= expr_threshold]

# Pivot: one row per pair x timepoint, with SLCR and PCG columns side by side
lcr_exp <- signal_dt[gene_type == "lncRNA", .(pair_id, timepoint, slcr = expressed)]
pcg_exp  <- signal_dt[gene_type == "PCG",  .(pair_id, timepoint, pcg  = expressed)]

pair_status <- merge(lcr_exp, pcg_exp, by = c("pair_id","timepoint"), all = TRUE)
pair_status[is.na(slcr), slcr := FALSE]
pair_status[is.na(pcg),  pcg  := FALSE]

# Assign one of four mutually exclusive categories
pair_status[, category := fcase(
  slcr &  pcg,  "Both expressed",
  slcr & !pcg,  "lncRNA only",
  !slcr &  pcg,  "PCG only",
  !slcr & !pcg,  "Neither"
)]


fwrite(pair_status, file.path(out_dir, "lncRNA_pair_expression_categories.csv"))
message("Saved: pair_expression_categories.csv")

## DONE ON SYSTEM
## Using pheatmap to cluster
## ============================================================
## Clustered block heatmap using pheatmap
## ============================================================
## Collapses 4669 pairs into distinct expression PATTERNS across
## the 4 timepoints, then uses pheatmap's built-in hierarchical
## clustering to order and display the patterns as blocks -- with
## a side bar showing how many pairs each pattern represents.
## ============================================================

library(tidyverse)
library(pheatmap)

df <- read_csv("lncRNA_pair_expression_categories.csv")

## ------------------------------------------------------------
## 0. Adjust column names / reshape here if needed
## ------------------------------------------------------------
## Assumes LONG format: pair_id, timepoint, status
## If WIDE (pair_id, t0, t5, t10, t15), reshape first:
##
## df <- df %>%
##   pivot_longer(cols = -pair_id, names_to = "timepoint",
##                names_prefix = "t", values_to = "status") %>%
##   mutate(timepoint = as.numeric(timepoint))

status_levels <- c("Both expressed", "PCG only", "lncRNA only", "Neither")
timepoints <- sort(unique(df$timepoint))

df <- df %>%
  mutate(
    status = factor(category, levels = status_levels),
    timepoint = factor(timepoint, levels = timepoints,
                       labels = paste0(timepoints, " min"))
  )
## ------------------------------------------------------------
## 1. Remove duplicate pair_id/timepoint rows
## ------------------------------------------------------------
df_unique <- df %>%
  group_by(pair_id, timepoint) %>%
  summarise(
    status = first(status),
    .groups = "drop"
  )

## ------------------------------------------------------------
## 2. One row per pair
## ------------------------------------------------------------
wide <- df_unique %>%
  pivot_wider(
    id_cols = pair_id,
    names_from = timepoint,
    values_from = status
  )
tp_cols <- levels(df$timepoint)

# Only keep the time-lag flagged pairs 
## ============================================================
## Identify FIRST transition where SLCR(t-1) -> PCG(t) holds,
## then plot one pie chart per transition
## ============================================================

is_slcr_expressed <- function(x) x %in% c("lncRNA only","Both expressed")
is_pcg_expressed  <- function(x) x %in% c("PCG only",  "Both expressed")

## tp_cols must be chronologically ordered, e.g.:
## tp_cols <- c("0 min", "5 min", "10 min", "15 min")

transition_labels <- map_chr(seq_len(length(tp_cols) - 1), function(i) {
  paste0(tp_cols[i], " -> ", tp_cols[i + 1])
})

## ------------------------------------------------------------
## 1. Build one TRUE/FALSE lag column per transition
## ------------------------------------------------------------
lag_flags <- map_dfc(seq_len(length(tp_cols) - 1), function(i) {
  t_prev <- tp_cols[i]
  t_curr <- tp_cols[i + 1]
  tibble(!!transition_labels[i] :=
           is_slcr_expressed(wide[[t_prev]]) & is_pcg_expressed(wide[[t_curr]]))
})

wide_flagged <- bind_cols(wide, lag_flags)

## ------------------------------------------------------------
## 2. Column: which transition is the FIRST one where it holds
##    (NA / "None" if it never holds for that pair)
## ------------------------------------------------------------
wide_flagged <- wide_flagged %>%
  mutate(
    first_slcr_pcg_transition = pmap_chr(
      select(., all_of(transition_labels)),
      function(...) {
        vals <- c(...)
        hit <- which(vals)[1]
        if (is.na(hit)) "None" else transition_labels[hit]
      }
    ),
    first_slcr_pcg_transition = factor(
      first_slcr_pcg_transition,
      levels = c(transition_labels, "None")
    )
  )

## Quick summary
wide_flagged %>%
  count(first_slcr_pcg_transition) %>%
  mutate(pct = round(100 * n / sum(n), 1))

## ------------------------------------------------------------
## 3. One pie chart per transition: match (SLCR->PCG holds at
##    that specific transition) vs no-match, out of all pairs
## ------------------------------------------------------------
pie_df <- lag_flags %>%
  pivot_longer(everything(), names_to = "transition", values_to = "matches") %>%
  mutate(
    transition = factor(transition, levels = transition_labels),
    matches = ifelse(matches, "lncRNA(t-1) -> PCG(t)", "No")
  ) %>%
  count(transition, matches) %>%
  group_by(transition) %>%
  mutate(pct = n / sum(n)) %>%
  ungroup()

match_colors <- c("lncRNA(t-1) -> PCG(t)" = "#1B9E77", "No" = "#E5E8EC")

p_pies <- ggplot(pie_df, aes(x = "", y = pct, fill = matches)) +
  geom_col(width = 1, color = "white", linewidth = 0.5) +
  geom_text(aes(label = scales::percent(pct, accuracy = 0.1)),
            position = position_stack(vjust = 0.5), size = 3.2) +
  coord_polar(theta = "y") +
  facet_wrap(~ transition, nrow = 1) +
  scale_fill_manual(values = match_colors, name = NULL) +
  labs(title = "Number of Pairs: lncRNA expressed at t-1, PCG expressed at t -- by transition") +
  theme_void(base_size = 12) +
  theme(
    strip.text = element_text(face = "bold", size = 11),
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(color = "grey40", size = 10),
    legend.position = "bottom"
  )

print(p_pies)

ggsave("lncRNA_PCG_transition_pies.png", p_pies, width = 9, height = 4)

## SLCR only (at t-1)only to Both expressed/PCG only (at t)
## PCG at t-1 and SLCR/LCR at t
is_pcg_expressed  <- function(x) x %in% c("PCG only", "Both expressed")
is_slcr_expressed <- function(x) x %in% c("lncRNA only", "Both expressed")

## tp_cols must be chronologically ordered, e.g.:
## tp_cols <- c("0 min", "5 min", "10 min", "15 min")
transition_labels <- map_chr(seq_len(length(tp_cols) - 1), function(i) {
  paste0(tp_cols[i], " -> ", tp_cols[i + 1])
})

## ------------------------------------------------------------
## 1. Build one TRUE/FALSE lag column per transition
## ------------------------------------------------------------
lag_flags <- map_dfc(seq_len(length(tp_cols) - 1), function(i) {
  t_prev <- tp_cols[i]
  t_curr <- tp_cols[i + 1]
  tibble(!!transition_labels[i] :=
           is_pcg_expressed(wide[[t_prev]]) & is_slcr_expressed(wide[[t_curr]]))
})

wide_flagged <- bind_cols(wide, lag_flags)

## ------------------------------------------------------------
## 2. Column: which transition is the FIRST one where it holds
##    (NA / "None" if it never holds for that pair)
## ------------------------------------------------------------
wide_flagged <- wide_flagged %>%
  mutate(
    first_pcg_slcr_transition = pmap_chr(
      select(., all_of(transition_labels)),
      function(...) {
        vals <- c(...)
        hit <- which(vals)[1]
        if (is.na(hit)) "None" else transition_labels[hit]
      }
    ),
    first_pcg_slcr_transition = factor(
      first_pcg_slcr_transition,
      levels = c(transition_labels, "None")
    )
  )

## Quick summary
wide_flagged %>%
  count(first_pcg_slcr_transition) %>%
  mutate(pct = round(100 * n / sum(n), 1))

## ------------------------------------------------------------
## 3. One pie chart per transition: match (PCG->SLCR holds at
##    that specific transition) vs no-match, out of all pairs
## ------------------------------------------------------------
pie_df <- lag_flags %>%
  pivot_longer(everything(), names_to = "transition", values_to = "matches") %>%
  mutate(
    transition = factor(transition, levels = transition_labels),
    matches = ifelse(matches, "PCG(t-1) -> lncRNA(t)", "No")
  ) %>%
  count(transition, matches) %>%
  group_by(transition) %>%
  mutate(pct = n / sum(n)) %>%
  ungroup()

match_colors <- c("PCG(t-1) -> SLCR(t)" = "#8E44AD", "No" = "#E5E8EC")

p_pies <- ggplot(pie_df, aes(x = "", y = pct, fill = matches)) +
  geom_col(width = 1, color = "white", linewidth = 0.5) +
  geom_text(aes(label = scales::percent(pct, accuracy = 0.1)),
            position = position_stack(vjust = 0.5), size = 3.2) +
  coord_polar(theta = "y") +
  facet_wrap(~ transition, nrow = 1) +
  scale_fill_manual(values = match_colors, name = NULL) +
  labs(title = "PCG expressed at t-1, lncRNA expressed at t -- by transition",
       subtitle = paste0("n = ", nrow(wide), " pairs")) +
  theme_void(base_size = 12) +
  theme(
    strip.text = element_text(face = "bold", size = 11),
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(color = "grey40", size = 10),
    legend.position = "bottom"
  )

print(p_pies)

ggsave("PCG_only_lncRNA_transition_pies.pdf", p_pies, width = 9, height = 4)
#
pattern_counts <- wide %>%
  count(across(all_of(tp_cols)), name = "n_pairs") %>%
  arrange(desc(n_pairs)) %>%
  mutate(pattern_id = paste0("P", row_number()))


## ------------------------------------------------------------
## 1. One row per pair -> collapse into distinct patterns + counts
## ------------------------------------------------------------
#wide <- df %>%
  #pivot_wider(id_cols = pair_id, names_from = timepoint, values_from = status)

#pattern_counts <- wide %>%
  #count(across(all_of(tp_cols)), name = "n_pairs") %>%
  #arrange(desc(n_pairs)) %>%
  #mutate(pattern_id = paste0("P", row_number()))

#message("Total distinct patterns found: ", nrow(pattern_counts),
        #" (from ", nrow(wide), " pairs)")

## ------------------------------------------------------------
## 2. Keep only the top N most common patterns (for readability)
## ------------------------------------------------------------
top_n_patterns <- 30   # adjust as needed, or Inf to keep all
pattern_counts <- pattern_counts %>% slice_head(n = min(top_n_patterns, nrow(.)))

n_shown <- sum(pattern_counts$n_pairs)
message(n_shown, " of ", nrow(wide), " pairs (",
        round(100 * n_shown / nrow(wide), 1), "%) covered by displayed patterns")

## ------------------------------------------------------------
## ------------------------------------------------------------
## 3. Build numeric matrix (patterns x timepoints) for pheatmap
## ------------------------------------------------------------
status_levels <- c("Both expressed", "PCG only", "LCR only", "Neither")

mat <- pattern_counts %>%
  select(all_of(tp_cols)) %>%
  mutate(across(everything(), as.character)) %>%
  as.matrix()

mat <- matrix(
  match(mat, status_levels),
  nrow = nrow(mat),
  ncol = ncol(mat),
  dimnames = dimnames(mat)
)

rownames(mat) <- paste0(pattern_counts$pattern_id,
                        "  (n=", pattern_counts$n_pairs, ")")

## sanity check -- should be 0 now
sum(is.na(mat))
rownames(mat) <- paste0(pattern_counts$pattern_id,
                        "  (n=", pattern_counts$n_pairs, ")")

## ------------------------------------------------------------
## 4. Row annotation bar = pattern size (visual "weight")
## ------------------------------------------------------------
annot_row <- data.frame(n_pairs = pattern_counts$n_pairs)
rownames(annot_row) <- rownames(mat)

## ------------------------------------------------------------
## 5. Discrete color mapping for the 4 status categories
## ------------------------------------------------------------
status_colors <- c("#2ECC71", "#8E44AD", "#4F9FD3", "#E5E8EC")
breaks <- seq(0.5, length(status_levels) + 0.5, by = 1)

## ------------------------------------------------------------
## 6. Plot with pheatmap
## ------------------------------------------------------------
pheatmap(
  mat,
  color               = status_colors,
  breaks              = breaks,
  legend_breaks       = seq_along(status_levels),
  legend_labels       = status_levels,
  cluster_cols        = FALSE,               # keep timepoint order fixed
  cluster_rows        = TRUE,                # cluster patterns by similarity
  clustering_distance_rows = "euclidean",
  clustering_method   = "ward.D2",
  annotation_row      = annot_row,
  show_rownames       = TRUE,
  fontsize_row        = 8,
  border_color        = "white",
  main                = paste0("LCR-PCG expression patterns (top ",
                               nrow(pattern_counts), " clustered patterns, ",
                               round(100 * n_shown / nrow(wide), 1), "% of pairs)"),
  filename            = "LCR_PCG_pheatmap_clustered.pdf",
  width               = 7,
  height              = 0.25 * nrow(pattern_counts) + 2
)

# Extracting the pairIDs for each cluster
## ------------------------------------------------------------
## Assign each pair to a unique expression pattern
## ------------------------------------------------------------
pattern_lookup <- wide %>%
  group_by(across(all_of(tp_cols))) %>%
  mutate(
    pattern_id = paste0("P", cur_group_id())
  ) %>%
  ungroup()
pattern_lookup <- pattern_lookup %>%
  left_join(
    pattern_counts %>% select(pattern_id, n_pairs),
    by = "pattern_id"
  )


pattern_counts <- pattern_lookup %>%
  count(pattern_id, across(all_of(tp_cols)), name = "n_pairs") %>%
  arrange(desc(n_pairs))

hc <- hclust(
  dist(mat, method = "euclidean"),
  method = "ward.D2"
)

## Reorder matrix to match clustering
mat <- mat[hc$order, ]

pattern_counts <- pattern_counts[hc$order, ]

## Pair IDs in clustered order
pattern_pair_ids <- pattern_lookup %>%
  select(pair_id, pattern_id) %>%
  left_join(
    pattern_counts %>% select(pattern_id, n_pairs),
    by = "pattern_id"
  ) %>%
  group_by(pattern_id) %>%
  summarise(
    pair_ids = list(pair_id),
    n_pairs = n(),
    .groups = "drop"
  )

## Save as R object
saveRDS(pattern_pair_ids, "clustered_pattern_pair_ids_lcrs.rds")

## Or write to CSV (one row per pair)
pattern_lookup %>%
  select(pattern_id, pair_id, n_pairs) %>%
  write.csv("clustered_pattern_pair_ids_slcrs.csv", row.names = FALSE)


## Finding the mechanisms 
setwd("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/ttseq")
ttseq_lcrs <- fread("clustered_pattern_pair_ids_lcrs.csv")
ttseq_slcrs <- fread("clustered_pattern_pair_ids_slcrs.csv")


# creating pairid columns for orientation
lcr_orientations <- fread("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/mechanisms/lcr_orientations.csv")
slcr_orientations <- fread("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/mechanisms/slcr_orientations.csv")

lcr_orientations <- lcr_orientations %>%
  mutate(pairID = paste(ID_lncrna, ID_pcg, sep = "-"))
slcr_orientations <- slcr_orientations %>%
  mutate(pairID = paste(ID_lncrna, ID_pcg, sep = "-"))

# lncRNA expressed first
slcr_clusters <- c("P30", "P12", "P26", "P23", "P27")
lcr_clusters <- c("P24", "P15", "P23", "P28", "P8", "P20", "P13")

# Category division
transition_labels <- purrr::map_chr(seq_len(length(tp_cols) - 1), function(i) {
  paste0(tp_cols[i], " -> ", tp_cols[i + 1])
})

transition_states <- purrr::map_dfc(seq_len(length(tp_cols) - 1), function(i) {
  
  prev <- wide[[tp_cols[i]]]
  curr <- wide[[tp_cols[i + 1]]]
  
  state <- dplyr::case_when(
    prev == "Both expressed" & curr == "Both expressed" ~ "Both Expressed → Both Expressed",
    prev == "Both expressed" & curr == "PCG only"       ~ "Both Expressed → PCG only",
    prev == "lncRNA only"    & curr == "Both expressed" ~ "lncRNA only → Both Expressed",
    prev == "lncRNA only"    & curr == "PCG only"       ~ "lncRNA only → PCG only",
    TRUE                                                ~ NA_character_
  )
  
  tibble(!!transition_labels[i] := state)
})

wide_flagged <- bind_cols(wide, transition_states)

pie_df <- transition_states %>%
  pivot_longer(
    everything(),
    names_to = "transition",
    values_to = "state"
  ) %>%
  filter(!is.na(state)) %>%
  mutate(
    transition = factor(
      transition,
      levels = c("0 min -> 5 min",
                 "5 min -> 10 min",
                 "10 min -> 15 min")
    )
  ) %>%
  count(transition, state) %>%
  group_by(transition) %>%
  mutate(pct = n / sum(n)) %>%
  ungroup()

match_colors <- c(
  "Both Expressed → Both Expressed"            = "#7B3294",  # purple
  "Both Expressed → PCG only"        = "#C51B7D",  # magenta
  "lncRNA only → Both Expressed"     = "#A65628",  # brown
  "lncRNA only → PCG only" = "#F781BF"   # pink
)

p_pies <- ggplot(pie_df,
                 aes(x = "", y = pct, fill = state)) +
  geom_col(width = 1, color = "white", linewidth = 0.4) +
  geom_text(
    aes(label = scales::percent(pct, accuracy = 0.1)),
    position = position_stack(vjust = 0.5),
    size = 3
  ) +
  coord_polar(theta = "y") +
  facet_wrap(~transition, nrow = 1) +
  scale_fill_manual(values = match_colors, drop = FALSE) +
  labs(
    title = "Expression-state transitions between consecutive time points",
    fill = NULL
  ) +
  theme_void(base_size = 12) +
  theme(
    strip.text = element_text(face = "bold"),
    legend.position = "bottom"
  )

print(p_pies)

ggsave(
  "lncRNA_PCG_transition_pies_multistate.png",
  p_pies,
  width = 10,
  height = 4,
  dpi = 300
)

# Pcg to lncrna
transition_states <- purrr::map_dfc(seq_len(length(tp_cols) - 1), function(i) {
  
  prev <- wide[[tp_cols[i]]]
  curr <- wide[[tp_cols[i + 1]]]
  
  state <- dplyr::case_when(
    prev == "PCG only"       & curr == "Both expressed" ~ "PCG only → Both",
    prev == "PCG only"       & curr == "lncRNA only"    ~ "PCG only → lncRNA only",
    
    prev == "Both expressed" & curr == "Both expressed" ~ "Both → Both",
    prev == "Both expressed" & curr == "lncRNA only"    ~ "Both → lncRNA only",
    
    TRUE ~ NA_character_
  )
  
  tibble(!!transition_labels[i] := state)
})

match_colors <- c(
  "PCG only → Both"        = "#1B9E77",  # green
  "PCG only → lncRNA only" = "#E8893C",  # orange
  "Both → Both"            = "#8E44AD",  # purple
  "Both → lncRNA only"     = "#7570B3" # burnt orange
)

p_pies <- ggplot(
  pie_df,
  aes(x = "", y = pct, fill = state)
) +
  geom_col(width = 1, color = "white", linewidth = 0.5) +
  geom_text(
    aes(label = scales::percent(pct, accuracy = 0.1)),
    position = position_stack(vjust = 0.5),
    size = 3.2
  ) +
  coord_polar(theta = "y") +
  facet_wrap(~transition, nrow = 1) +
  scale_fill_manual(
    values = match_colors,
    drop = FALSE,
    name = NULL
  ) +
  labs(
    title = "Expression-state transitions for PCG → lncRNA pairs",
    subtitle = paste0("n = ", nrow(wide), " pairs")
  ) +
  theme_void(base_size = 12) +
  theme(
    strip.text = element_text(face = "bold", size = 11),
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(color = "grey40"),
    legend.position = "bottom"
  )

print(p_pies)

ggsave(
  "PCG_to_lncRNA_transition_pies.pdf",
  plot = p_pies,
  width = 9,
  height = 4,
  dpi = 300
)