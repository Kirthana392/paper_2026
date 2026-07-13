# Heatmaps for RNA pol2 occupancy 
## Importing libraries
library(GenomicRanges)
library(rtracklayer)
library(Rsamtools)
library(GenomicAlignments)

#BiocManager::install("EnrichedHeatmap")
library(EnrichedHeatmap)
library(ComplexHeatmap)
library(circlize)

setwd("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/rnapol2")
# Importing the SLCR and LCR gene coordinates
slcr <- fread("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/slcr_nearest_full.csv")
lcr <- fread("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/lcr_nearest_full.csv")
pcg_lncrna <- fread("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/pcg_lncrna_nearest.csv")
slcr <- slcr %>% 
  left_join(
    pcg_lncrna %>% 
      select(ID_lncrna, ID_pcg, strand_lncrna, strand_pcg) %>% 
      distinct(),
    by = c("ID_lncrna", "ID_pcg")
  )

lcr <- lcr %>% 
  left_join(
    pcg_lncrna %>% 
      select(ID_lncrna, ID_pcg, strand_lncrna, strand_pcg) %>% 
      distinct(),
    by = c("ID_lncrna", "ID_pcg")
  )

slcr <- slcr %>% select(chr_lncrna, start_lncrna, end_lncrna, strand_lncrna, ID_lncrna)
lcr <- lcr %>% select(chr_lncrna, start_lncrna, end_lncrna, strand_lncrna, ID_lncrna)

slcr <- slcr %>% distinct(ID_lncrna, .keep_all = T)
lcr <- lcr %>% distinct(ID_lncrna, .keep_all = T)

pcg_slcr <- slcr %>% select(chr_pcg, start_pcg, end_pcg, strand_pcg, ID_pcg)
pcg_lcr <- lcr %>% select(chr_pcg, start_pcg, end_pcg, strand_pcg, ID_pcg)
pcg_slcr <- pcg_slcr %>% distinct(ID_pcg, .keep_all = T)
pcg_lcr <- pcg_lcr %>% distinct(ID_pcg, .keep_all = T)

slcr <- slcr %>% distinct(ID_lncrna, .keep_all = T)
lcr <- lcr %>% distinct(ID_lncrna, .keep_all = T)

fwrite(slcr, "slcr_genes.bed")
fwrite(lcr, "lcr_genes.bed")

slcr_gr <- GRanges(
  seqnames = slcr$chr_lncrna,
  ranges = IRanges(slcr$start_lncrna, slcr$end_lncrna),
  strand = slcr$strand_lncrna,
  gene = slcr$ID_lncrna
)

lcr_gr <- GRanges(
  seqnames = lcr$chr_lncrna,
  ranges = IRanges(lcr$start_lncrna, lcr$end_lncrna),
  strand = lcr$strand_lncrna,
  gene = lcr$ID_lncrna
)

# for pcg
pcg_slcr_gr <- GRanges(
  seqnames = pcg_slcr$chr_pcg,
  ranges = IRanges(pcg_slcr$start_pcg, pcg_slcr$end_pcg),
  strand = pcg_slcr$strand_pcg,
  gene = pcg_slcr$ID_pcg
)

pcg_lcr_gr <- GRanges(
  seqnames = pcg_lcr$chr_pcg,
  ranges = IRanges(pcg_lcr$start_pcg, pcg_lcr$end_pcg),
  strand = pcg_lcr$strand_pcg,
  gene = pcg_lcr$ID_pcg
)
# Creating bam coverage files for each 
#bam_to_cov <- function(bam){
  
  gal <- readGAlignments(
    bam,
    use.names = FALSE
  )
  
  coverage(gal)
}

#cov_pol2 <- bam_to_cov("PolR2A.bam")
#cov_ser2p <- bam_to_cov("PolR2A_Ser2P.bam")
#cov_ser5p <- bam_to_cov("PolR2A_Ser5P.bam")

# Converting to bigwig files first 
# samtools index PolR2A.bam
# samtools index PolR2A_Ser2P.bam
# samtools index PolR2A_Ser5P.bam

#bamCoverage \
#-b PolR2A.bam \
#-o PolR2A.bw \
#--normalizeUsing CPM

#bamCoverage \
#-b PolR2A_Ser2P.bam \
#-o PolR2A_Ser2P.bw \
#--normalizeUsing CPM

#bamCoverage \
#-b PolR2A_Ser5P.bam \
#-o PolR2A_Ser5P.bw \
#--normalizeUsing CPM

pol2 <- import("PolR2A.bw")
ser2p <- import("PolR2A_Ser2P.bw")
ser5p <- import("PolR2A_Ser5P.bw")


# Normalize the matrix 
# SLCRs
pol2_slcr <- normalizeToMatrix(
  pol2,
  pcg_slcr_gr,
  extend = c(2000, 2000),
  target_ratio = 0.4,
  w = 50,
  mean_mode = "w0",
  value_column = "score"
)
ser2p_slcr <- normalizeToMatrix(
  ser2p,
  pcg_slcr_gr,
  extend = c(2000, 2000),
  target_ratio = 0.4,
  w = 50,
  mean_mode = "w0",
  value_column = "score"
)
ser5p_slcr <- normalizeToMatrix(
  ser5p,
  pcg_slcr_gr,
  extend = c(2000, 2000),
  target_ratio = 0.4,
  w = 50,
  mean_mode = "w0",
  value_column = "score"
)
# LCRs
lcr_pol2 <- normalizeToMatrix(
  pol2,
  pcg_lcr_gr,
  extend = c(2000, 2000),
  target_ratio = 0.4,
  w = 50,
  mean_mode = "w0",
  value_column = "score"
)

lcr_ser2p <- normalizeToMatrix(
  ser2p,
  pcg_lcr_gr,
  extend = c(2000, 2000),
  target_ratio = 0.4,
  w = 50,
  mean_mode = "w0",
  value_column = "score"
)

lcr_ser5p <- normalizeToMatrix(
  ser5p,
  pcg_lcr_gr,
  extend = c(2000, 2000),
  target_ratio = 0.4,
  w = 50,
  mean_mode = "w0",
  value_column = "score"
)

# Ordering the genes by signal
# Based on Ser2P- Productive elongation

ord_slcr <- order(
  rowMeans(ser2p_slcr, na.rm = TRUE),
  decreasing = TRUE
)

ord_lcr <- order(
  rowMeans(lcr_ser2p, na.rm = TRUE),
  decreasing = TRUE
)

quantile(as.vector(pol2_slcr),
         probs = c(0.5, 0.9, 0.95, 0.99),
         na.rm = TRUE)

# Heatmap pallette 
slcr_col_fun <- colorRamp2(
  c(0, 0.5, 1, 2),
  c("white", "#FBE7D7", "#F3B47E", "#E8893C")
)
lcr_col_fun <- colorRamp2(
  c(0, 0.5, 1, 2),
  c("white", "#DDEDF8", "#8CC0E5", "#4F9FD3")
)
pol2_col <- colorRamp2(
  c(0, 0.5, 1, 3, 6),
  c("white", "#E8F1FA", "#BFD9EF", "#7FB3D5", "#2E86C1")
)

ser5p_col <- colorRamp2(
  c(0, 0.25, 0.5, 1.5, 3.5),
  c("white", "#FDEDEC", "#F5B7B1", "#EC7063", "#C0392B")
)

ser2p_col <- colorRamp2(
  c(0, 0.15, 0.3, 1, 2.5),
  c("white", "#EAFAF1", "#ABEBC6", "#52BE80", "#1E8449")
)
ord <- order(
  rowMeans(ser2p_slcr, na.rm = TRUE),
  decreasing = TRUE
)

pol2_lcr  <- pol2_lcr[ord, ]
ser5p_lcr <- ser5p_lcr[ord, ]
ser2p_lcr <- ser2p_lcr[ord, ]
ht <- EnrichedHeatmap(
  pol2_lcr,
  name = "Pol2",
  col = pol2_col,
  top_annotation = HeatmapAnnotation(
    lines = anno_enriched(
      gp = gpar(col = "#2E86C1", lwd = 2)
    )
  )
) +
  EnrichedHeatmap(
    ser5p_lcr,
    name = "Ser5P",
    col = ser5p_col,
    top_annotation = HeatmapAnnotation(
      lines = anno_enriched(
        gp = gpar(col = "#C0392B", lwd = 2)
      )
    )
  ) +
  EnrichedHeatmap(
    ser2p_lcr,
    name = "Ser2P",
    col = ser2p_col,
    top_annotation = HeatmapAnnotation(
      lines = anno_enriched(
        gp = gpar(col = "#1E8449", lwd = 2)
      )
    )
  )

draw(ht)
# Plotting the heatmaps
ht_lcr <-
  EnrichedHeatmap(
    lcr_pol2[ord_lcr, ],
    name = "Pol2",
    col = lcr_col_fun
  ) +
  EnrichedHeatmap(
    lcr_ser5p[ord_lcr, ],
    name = "Ser5P",
    col = lcr_col_fun
  ) +
  EnrichedHeatmap(
    lcr_ser2p[ord_lcr, ],
    name = "Ser2P",
    col = lcr_col_fun
  )
print(ht_lcr)
ht_slcr <-
  EnrichedHeatmap(
    pol2_slcr[ord_slcr, ],
    name = "Pol2",
    col = slcr_col_fun
  ) +
  EnrichedHeatmap(
    ser5p_slcr[ord_slcr, ],
    name = "Ser5P",
    col = slcr_col_fun
  ) +
  EnrichedHeatmap(
    ser2p_slcr[ord_slcr, ],
    name = "Ser2P",
    col = slcr_col_fun
  )
