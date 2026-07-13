lcr_pos <- lcr %>% filter(expression_category == "LCR_POS")
slcr_pos <- slcr %>% filter(expression_category == "SLCR_POS")

lcr_up <- lcr_pos %>% 
  filter(
    (strand_lncrna == strand_pcg) &
      (chr_lncrna == chr_pcg) &
      ((start_lncrna < start_pcg & end_lncrna < start_pcg) | #non-overlapping 
         (start_pcg >= start_lncrna & start_pcg < end_lncrna) | #overlapping start site
         (start_pcg > start_lncrna & end_pcg < end_lncrna)) #embedded pcg 
  )

slcr_up <- slcr_pos %>% 
  filter(
    (strand_lncrna == strand_pcg) &
      (chr_lncrna == chr_pcg) &
      ((start_lncrna < start_pcg & end_lncrna < start_pcg) | #non-overlapping 
         (start_pcg >= start_lncrna & start_pcg < end_lncrna) | #overlapping start site
         (start_pcg > start_lncrna & end_pcg < end_lncrna)) #embedded pcg 
  )
slcr_up <- slcr_up %>% filter(Log_dist != "-Inf")
lcr_up <- lcr_up %>% filter(Log_dist != "-Inf")

# Arrange the distance in ascending order
slcr_up <- slcr_up %>% arrange(-desc(Log_dist))
lcr_up <- lcr_up %>% arrange(-desc(Log_dist))

slcr_up <- slcr_up %>%
  distinct(ID_lncrna, ID_pcg, .keep_all = TRUE)
lcr_up <- lcr_up %>%
  distinct(ID_lncrna, ID_pcg, .keep_all = TRUE)

# Keeping the top 10 
slcr_up <- slcr_up[1:10, ]
lcr_up <- lcr_up[1:10, ]
fwrite(slcr_up, "SLCRs_IGV.csv")
fwrite(lcr_up, "LCRs_IGV.csv")
# wget -c https://s3-us-west-2.amazonaws.com/10x.files/samples/cell-arc/2.0.0/10k_PBMC_Multiome_nextgem_Chromium_X/10k_PBMC_Multiome_nextgem_Chromium_X_gex_possorted_bam.bam
# wget -c https://s3-us-west-2.amazonaws.com/10x.files/samples/cell-arc/2.0.0/10k_PBMC_Multiome_nextgem_Chromium_X/10k_PBMC_Multiome_nextgem_Chromium_X_atac_possorted_bam.bam

# Create BED data

make_bed <- function(df) {
  
  # lncRNA entries
  lnc_bed <- df %>%
    transmute(
      chr = chr_lncrna,
      start = start_lncrna,
      end = end_lncrna,
      name = paste0("lncRNA_", ID_lncrna),
      score = 0,
      strand = strand_lncrna,
      thickStart = start_lncrna,
      thickEnd = end_lncrna,
      itemRgb = "0,0,255"   # blue
    )
  
  # PCG entries
  pcg_bed <- df %>%
    transmute(
      chr = chr_pcg,
      start = start_pcg,
      end = end_pcg,
      name = paste0("PCG_", ID_pcg),
      score = 0,
      strand = strand_pcg,
      thickStart = start_pcg,
      thickEnd = end_pcg,
      itemRgb = "255,0,0"   # red
    )
  
  # Optional: gap between lncRNA and PCG
  gap_bed <- df %>%
    transmute(
      chr = chr_lncrna,
      start = pmin(end_lncrna, end_pcg),
      end = pmax(start_lncrna, start_pcg),
      name = "Gap",
      score = 0,
      strand = ".",
      thickStart = start,
      thickEnd = end,
      itemRgb = "128,128,128"  # grey
    ) %>%
    filter(end > start)  # keep only valid gaps
  
  # Combine all
  bind_rows(lnc_bed, gap_bed, pcg_bed)
}

slcr_bed <- make_bed(slcr_up)
lcr_bed  <- make_bed(lcr_up)

fwrite(slcr_bed, "SLCRs_IGV.bed", sep = "\t", col.names = FALSE)
fwrite(lcr_bed,  "LCRs_IGV.bed",  sep = "\t", col.names = FALSE)

# Getting the IGV ranges 
generate_igv_ranges <- function(df, buffer = 5000) {
  
  get_upstream <- function(start, end, strand) {
    ifelse(strand == "+", start, end)
  }
  
  igv_ranges <- apply(df, 1, function(row) {
    
    # Extract values
    chr1 <- row["chr_lncrna"]
    chr2 <- row["chr_pcg"]
    
    # Skip if chromosomes differ (important for IGV)
    if (chr1 != chr2) return(NA)
    
    # Convert numeric safely
    start1 <- as.numeric(row["start_lncrna"])
    end1   <- as.numeric(row["end_lncrna"])
    strand1 <- row["strand_lncrna"]
    
    start2 <- as.numeric(row["start_pcg"])
    end2   <- as.numeric(row["end_pcg"])
    strand2 <- row["strand_pcg"]
    
    # Get upstream positions (TSS)
    up1 <- get_upstream(start1, end1, strand1)
    up2 <- get_upstream(start2, end2, strand2)
    
    # Combined range with buffer
    range_start <- max(1, min(up1, up2) - buffer)
    range_end   <- max(up1, up2) + buffer
    
    paste0(chr1, ":", range_start, "-", range_end)
  })
  
  df$IGV_range <- igv_ranges
  return(df)
}

slcr_up_new <- generate_igv_ranges(slcr_up, buffer = 5000)
lcr_up_new  <- generate_igv_ranges(lcr_up, buffer = 5000)

# samtools view -b gex_possorted_bam.bam > gex_pseudobulk.bam
# bamCoverage -b gex_possorted_bam.bam -o gex.bw --binSize 10 -p 8
# samtools view -b atac_possorted_bam.bam > atac_pseudobulk.bam
# samtools sort -@ 8 -o PROcap_4.sorted.bam PROcap_4.bam 
# samtools merge -@ 8 procap_merged_1.bam PROcap_1.sorted.bam PROcap_2.sorted.bam PROcap_3.sorted.bam PROcap_4.sorted.bam
# samtools sort -@ 8 -o procap_merged.sorted.bam procap_merged_1.bam
# samtools index procap_merged.sorted.bam
# bamCoverage -b procap_merged.sorted.bam -o PRO_cap.bw --binSize 50 -p 10

# samtools merge -@ 10 H3K4me3_merged.bam ENCFF162UDQ.bam ENCFF230HPG.bam ENCFF513BFG.bam ENCFF881WEL.bam
# samtools sort -@ 10 -o H3K4me3_merged.sorted.bam H3K4me3_merged.bam
# samtools index H3K4me3_merged.sorted.bam
# bamCoverage -b H3K4me3_merged.sorted.bam -o H3K4me3.bw --binSize 50 -p 10
# bamCoverage -b H3K36me3_merged.sorted.bam -o H3K36me3.bw --binSize 50 -p 10
# bamCoverage -b H3K27me3_merged.sorted.bam -o H3K27me3.bw --binSize 50 -p 10

# bamCoverage -b atac_possorted_bam.bam -o atac.bw --binSize 10 -p 8

# samtools index -@ 16 10k_PBMC_Multiome_nextgem_Chromium_X_atac_possorted_bam.bam
# bamCoverage -b 10k_PBMC_Multiome_nextgem_Chromium_X_atac_possorted_bam.bam -o atac_10k.bw --binSize 10 -p 16

# samtools -@ 16 index 10k_PBMC_Multiome_nextgem_Chromium_X_gex_possorted_bam.bam
# bamCoverage -b 10k_PBMC_Multiome_nextgem_Chromium_X_gex_possorted_bam.bam -o gex_10k.bw --binSize 10 -p 16

slcr_up_h <- slcr_up_new %>% filter(exp_pcg == "high")
lcr_up_h <- lcr_up_new %>% filter(exp_lncrna == "low" & exp_pcg == "medium")

# LCRs 
lcr_1 <-lcr_up_h %>% filter(chr_lncrna == "chr14" & ID_lncrna == "ENSG00000288044")
slcr_1 <- slcr_up_h %>% filter(chr_lncrna == "chr19" & ID_lncrna == "ENSG00000267898")
slcr_1 <- slcr_1[1,]

library(rtracklayer)
library(dplyr)

gtf <- import("gencode.v32.primary_assembly.annotation.gtf")

gene_annot <- as.data.frame(gtf) %>%
  filter(type == "gene") %>%
  dplyr::select(
    gene_id,
    gene_name
  ) %>%
  distinct()

clean_id <- function(x) sub("\\..*", "", x)
gene <- gene_annot %>% filter(gene_id == "ENSG00000087086")

lcr_1 <- lcr_1 %>% 
  mutate(lncrna_name = "AL096870.8",
         pcg_name = "LTB4R2")
slcr_1 <- slcr_1 %>% 
  mutate(lncrna_name = "AC026803.2",
         pcg_name = "FTL")


make_bed <- function(df) {
  
  # lncRNA entries
  lnc_bed <- df %>%
    transmute(
      chr = chr_lncrna,
      start = start_lncrna,
      end = end_lncrna,
      name = paste0("lncRNA_", lncrna_name),  # FIXED
      score = 0,
      strand = strand_lncrna,
      thickStart = start_lncrna,
      thickEnd = end_lncrna,
      itemRgb = "0,0,255"
    )
  
  # PCG entries
  pcg_bed <- df %>%
    transmute(
      chr = chr_pcg,
      start = start_pcg,
      end = end_pcg,
      name = paste0("PCG_", pcg_name),  # FIXED
      score = 0,
      strand = strand_pcg,
      thickStart = start_pcg,
      thickEnd = end_pcg,
      itemRgb = "255,0,0"
    )
  
  # Gap
  gap_bed <- df %>%
    transmute(
      chr = chr_lncrna,
      start = pmin(end_lncrna, end_pcg),
      end = pmax(start_lncrna, start_pcg),
      name = "Gap",
      score = 0,
      strand = ".",
      thickStart = start,
      thickEnd = end,
      itemRgb = "128,128,128"
    ) %>%
    filter(end > start)
  
  bind_rows(lnc_bed, gap_bed, pcg_bed)
}
lcr_bed  <- make_bed(lcr_1)
slcr_bed <- make_bed(slcr_1)

write.table(lcr_bed, "lcr_1.bed",
            sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = FALSE)

write.table(slcr_bed, "slcr_1.bed",
            sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = FALSE)

setwd("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/IGV_stuff")
slcr <- fread("SLCRs_IGV.bed")
lcr <- fread("LCRs_IGV.bed")




chr_order <- c(paste0("chr", 1:22), "chrX", "chrY", "chrM")

# Convert to ordered factor
slcr$V1 <- factor(slcr$V1, levels = chr_order, ordered = TRUE)

# Sort
slcr <- slcr[order(slcr$V1), ]
