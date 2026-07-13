# ============================================================
# TT-seq decay rate / half-life calculation  (CORRECTED)
# ============================================================
library(data.table)
library(rtracklayer)
library(GenomicRanges)
library(ggplot2)
library(ggpubr)
library(dplyr)

bw_dir  <- "./"
out_dir <- "Output"
#dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)   # FIX: make sure it exists

# ------------------------------------------------------------
# 1. Import GTF
# ------------------------------------------------------------
gtf <- import("./gencode.v32.primary_assembly.annotation.gtf")

# ------------------------------------------------------------
# 2. Keep only "gene" feature rows (one row per gene, not per
#    transcript/exon/CDS etc.)
# ------------------------------------------------------------
genes_gr <- gtf[gtf$type == "gene"]

# ------------------------------------------------------------
# 3. Build pairs_dt-style table: chrom, start, end, gene_id,
#    strand, gene_type  (no pair_id column)
# ------------------------------------------------------------
pairs_dt <- data.table(
  chrom     = as.character(seqnames(genes_gr)),
  start     = start(genes_gr) - 1L,      # convert back to BED 0-based
  end       = end(genes_gr),
  gene_id   = genes_gr$gene_id,
  strand    = as.character(strand(genes_gr)),
  gene_type = genes_gr$gene_type
)

# ------------------------------------------------------------
# 4. Strip Ensembl version suffix from gene_id
#    e.g. ENSG00000223972.5 -> ENSG00000223972
# ------------------------------------------------------------
pairs_dt[, gene_id := sub("\\.\\d+$", "", gene_id)]

# ------------------------------------------------------------
# 5. Save all genes to a BED file
# ------------------------------------------------------------
bed_path <- file.path(out_dir, "gencode_v32_all_genes.bed")

fwrite(
  pairs_dt,
  bed_path,
  sep = "\t",
  col.names = FALSE,
  quote = FALSE
)

message("Saved: ", bed_path, " (", nrow(pairs_dt), " genes)")

# ------------------------------------------------------------
# 1. Manifest of bigWig files
# ------------------------------------------------------------
manifest <- data.table(
  gsm       = c("GSM2260187", "GSM2260195"),
  data_type = c("ttseq", "rnaseq"),
  watson    = c(
    "GSM2260187_Jurkat_L_00min_1_AACCAG.bam_antisenseCorrectedCoverage_watson.bigWig",
    "GSM2260195_Jurkat_T_00min_1_AAGAGG.bam_antisenseCorrectedCoverage_watson.bigWig"
  ),
  crick     = c(
    "GSM2260187_Jurkat_L_00min_1_AACCAG.bam_antisenseCorrectedCoverage_crick.bigWig",
    "GSM2260195_Jurkat_T_00min_1_AAGAGG.bam_antisenseCorrectedCoverage_crick.bigWig"
  )
)

manifest[, watson_path := file.path(bw_dir, watson)]
manifest[, crick_path  := file.path(bw_dir, crick)]

missing <- manifest[!file.exists(watson_path) | !file.exists(crick_path)]
if (nrow(missing) > 0) {
  message("WARNING: missing files for the following samples (will be skipped):")
  print(missing[, .(gsm, data_type)])
}
manifest <- manifest[file.exists(watson_path) & file.exists(crick_path)]
stopifnot("No valid bigWig pairs found – check bw_dir." = nrow(manifest) > 0)

# ------------------------------------------------------------
# 2. Load SLCR-PCG and LCR-PCG pairs
# ------------------------------------------------------------
# FIX: names now match content (slcr file -> slcr var, lcr file -> lcr var)
#pairs_bed_slcr <- "slcrs.bed"
#pairs_bed_lcr  <- "lcrs.bed"

# FIX: header = FALSE, BED files have no header row
#pairs_dt_slcr <- fread(pairs_bed_slcr, header = FALSE)
#pairs_dt_lcr  <- fread(pairs_bed_lcr,  header = FALSE)

#pairs_dt <- bind_rows(pairs_dt_slcr, pairs_dt_lcr)
#colnames(pairs_dt) <- c("chrom", "start", "end", "gene_id", "strand", "pair_id", "gene_type")

pairs_gr <- GRanges(
  seqnames  = pairs_dt$chrom,
  ranges    = IRanges(pairs_dt$start + 1L, pairs_dt$end),  # BED 0-based -> 1-based
  strand    = pairs_dt$strand,
  gene_id   = pairs_dt$gene_id,
  gene_type = pairs_dt$gene_type #,
  #pair_id   = pairs_dt$pair_id
)

# ------------------------------------------------------------
# 3. Strand-aware signal extraction
# ------------------------------------------------------------
extract_sense_signal <- function(gr, watson_path, crick_path) {
  w <- import(watson_path, which = gr, as = "RleList")
  c <- import(crick_path,  which = gr, as = "RleList")

  vapply(seq_along(gr), function(i) {
    chrom  <- as.character(seqnames(gr)[i])
    s      <- start(gr)[i]
    e      <- end(gr)[i]
    strnd  <- as.character(strand(gr)[i])
    rle    <- if (strnd == "+") w else c   # "+" -> watson (sense), "-"/"*" -> crick
    if (!chrom %in% names(rle)) return(NA_real_)
    mean(as.numeric(rle[[chrom]][s:e]), na.rm = TRUE)
  }, numeric(1))
}

signal_list <- vector("list", nrow(manifest))
for (i in seq_len(nrow(manifest))) {
  row <- manifest[i]
  message("Extracting: ", row$gsm, " | ", row$data_type, " ...")
  sig <- extract_sense_signal(pairs_gr, row$watson_path, row$crick_path)
  signal_list[[i]] <- data.table(
    gene_id   = pairs_gr$gene_id,
    gene_type = pairs_gr$gene_type,
    pair_id   = pairs_gr$pair_id,
    data_type = row$data_type,
    signal    = sig
  )
}
signal_dt <- rbindlist(signal_list)

# FIX: keep this filename consistent with what gets read below
raw_signal_path <- file.path(out_dir, "rnaseq_ttseq_0min_raw_signal.csv")
fwrite(signal_dt, raw_signal_path)
message("Saved: ", raw_signal_path)


# ============================================================
# 4. Normalize + calculate decay rate / half-life
# ============================================================
raw_signal_path <- "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/ttseq/rnaseq_ttseq_0min_raw_signal.csv"
# FIX: read the exact file that was just written (no hardcoded setwd(), no filename drift)
signal_dt <- fread(raw_signal_path)

## ------------------------------------------------------------
## Normalize TT-seq and RNA-seq separately
## ------------------------------------------------------------
# FIX: DO NOT normalize each assay to its own median.
# That forces median(ttseq_norm)=1 and median(rnaseq_norm)=1, so
# fraction_new = ttseq/rnaseq is artificially centered at 1 --
# roughly half your genes fail the 0<fraction<1 filter for reasons
# that have nothing to do with biology.
#
# Use library-size (total signal / sequencing-depth) normalization
# instead, which rescales each assay's overall magnitude without
# forcing an arbitrary shared central value:
signal_dt[, norm_signal :=
            signal / sum(signal, na.rm = TRUE) * 1e6,   # CPM-style scaling
          by = data_type]

# NOTE: without spike-ins, ttseq/rnaseq is only a *relative* proxy for
# fraction of newly made RNA, not a true calibrated fraction. Rankings
# and group comparisons (LCR vs SLCR vs PCG) are still valid; treat
# absolute half-life numbers with appropriate caution, and use spike-in
# normalization factors here instead of sum() if you have them.

print(
  signal_dt[, .(
    total_signal = sum(norm_signal, na.rm = TRUE),
    median_signal = median(norm_signal, na.rm = TRUE),
    n = .N
  ), by = data_type]
)

## ------------------------------------------------------------
## Convert to wide format
## ------------------------------------------------------------
duplicates <- signal_dt[, .N, by = .(gene_id, gene_type, data_type)][N > 1]
if (nrow(duplicates) > 0) {
  message("Duplicate gene/sample combinations found: aggregating by mean")
}

signal_wide <- dcast(
  signal_dt,
  gene_id + gene_type ~ data_type,
  value.var = "norm_signal",
  fun.aggregate = mean
)

## ------------------------------------
## Obtain only the SLCRs, LCRs and PCGs
slcr <- fread("slcr_nearest_full.csv", select = c("ID_lncrna", "ID_pcg"))
lcr <- fread("lcr_nearest_full.csv", select = c("ID_lncrna", "ID_pcg"))

setnames(signal_wide, "gene_type", "original_gene_type")

# Define the ID lists
slcr_ids <- unique(slcr$ID_lncrna)
lcr_ids  <- unique(lcr$ID_lncrna)
pcg_ids  <- unique(c(slcr$ID_pcg, lcr$ID_pcg))

# Keep only genes in one of the three groups
signal_wide <- signal_wide[
  gene_id %in% c(slcr_ids, lcr_ids, pcg_ids)
]

# Create the new gene_type column
signal_wide[, gene_type := fifelse(
  gene_id %in% slcr_ids, "SLCRs",
  fifelse(
    gene_id %in% lcr_ids, "LCRs",
    "PCG"
  )
)]

# Make it an ordered factor
signal_wide[, gene_type := factor(
  gene_type,
  levels = c("LCRs", "SLCRs", "PCG")
)]

## ------------------------------------------------------------
## Calculate TT-seq/RNA-seq fraction
## ------------------------------------------------------------
signal_wide <- signal_wide %>%
  mutate(fraction_new = ttseq / rnaseq)

print(
  signal_wide %>%
    group_by(gene_type) %>%
    summarise(
      n = n(),
      median_fraction_new = median(fraction_new, na.rm = TRUE),
      mean_fraction_new = mean(fraction_new, na.rm = TRUE),
      percent_valid = mean(fraction_new > 0 & fraction_new < 1, na.rm = TRUE) * 100
    )
)

## ------------------------------------------------------------
## Calculate decay rate and half-life
## ------------------------------------------------------------
# duration (GEO sample metadata / associated publication) -- don't
# assume the generic TT-seq protocol value without verifying it.
t_L <- 5

signal_wide <- signal_wide %>%
  mutate(
    decay_rate = -log(1 - fraction_new) / t_L,
    half_life  = log(2) / decay_rate
  )

## Remove impossible values
signal_wide <- signal_wide %>%
  filter(
    rnaseq > 0,
    ttseq > 0,
    fraction_new > 0,
    fraction_new < 1,
    is.finite(decay_rate),
    is.finite(half_life)
  )
out_dir <- "./"
fwrite(signal_wide, file.path(out_dir, "gene_half_life_decay_rates.csv"))  # FIX: consistent out_dir


# ============================================================
# 5. Plots
# ============================================================
#signal_wide$gene_type <- factor(signal_wide$gene_type, levels = c("LCR", "SLCR", "PCG"))

category_colors <- c(
  "LCRs"  = "#4F9FD3",
  "SLCRs" = "#E8893C",
  "PCG"  = "grey70"
)

## RNA-seq levels by gene type
p_rna_box <- ggplot(signal_wide, aes(x = gene_type, y = rnaseq, fill = gene_type)) +
  geom_boxplot(width = 0.6, outlier.shape = NA) +
  scale_fill_manual(values = category_colors) +
  scale_y_log10() +
  labs(x = NULL, y = "RNA-seq signal (log10 scale)", title = "RNA-seq levels by gene type") +
  theme_classic(base_size = 13) +
  theme(legend.position = "none")

print(p_rna_box)
ggsave(file.path(out_dir, "rnaseq_levels_by_gene_type.png"), p_rna_box, width = 5, height = 5)
ggsave(file.path(out_dir, "rnaseq_levels_by_gene_type.svg"), p_rna_box, width = 5, height = 5, dpi = 300)

## Half-life by gene type
comparisons <- list(
  c("LCRs", "SLCRs"),
  c("LCRs", "PCG"),
  c("SLCRs", "PCG")
)

p_hl <- ggplot(signal_wide, aes(x = gene_type, y = fraction_new, fill = gene_type)) +
  geom_boxplot(width = 0.6, outlier.shape = NA) +
  scale_fill_manual(values = category_colors) +
  scale_y_log10() +
  stat_compare_means(comparisons = comparisons, method = "wilcox.test", label = "p.signif") +
  labs(x = NULL, y = "Fraction of TTseq/RNAseq", title = "Fraction") +
  theme_minimal(base_size = 13) +
  theme(legend.position = "none", panel.grid.minor = element_blank()) 
print(p_hl)
ggsave(file.path(out_dir, "fraction_by_gene_type.png"), p_hl, width = 5, height = 5)
ggsave(file.path(out_dir, "fraction_by_gene_type.svg"), p_hl, width = 5, height = 5, dpi = 300)
