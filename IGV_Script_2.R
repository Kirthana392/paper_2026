# Making IGV Plot neccessary bed files 
setwd("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/IGV_stuff")

# Ensembl ID to Gene Symbol 
gtf <- import("gencode.v32.primary_assembly.annotation.gtf")
genes <- gtf[gtf$type == "gene"]

gene_table <- data.frame(
  gene_id = sub("\\..*", "", genes$gene_id),
  gene_name = genes$gene_name,
  stringsAsFactors = FALSE
) %>%
  distinct(gene_id, .keep_all = TRUE)

# Importing SLCR and LCR files 
slcr <- fread("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/slcr_nearest_full.csv")
lcr <- fread("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/lcr_nearest_full.csv")

# Adding gene names
slcr <- slcr %>%
  left_join(gene_table, by = c("ID_lncrna" = "gene_id")) %>%
  rename(lncRNA_name = gene_name)

slcr <- slcr %>%
  left_join(gene_table, by = c("ID_pcg" = "gene_id")) %>%
  rename(PCG_name = gene_name)

lcr <- lcr %>%
  left_join(gene_table, by = c("ID_lncrna" = "gene_id")) %>%
  rename(lncRNA_name = gene_name)

lcr <- lcr %>%
  left_join(gene_table, by = c("ID_pcg" = "gene_id")) %>%
  rename(PCG_name = gene_name)



# Creating IGV Bed tracks
category_colors <- c(
  "SLCRs" = "232,137,60",   # #E8893C
  "LCRs"  = "79,159,211"    # #4F9FD3
)

pcg_color <- "120,120,120"

# For lncRNAs
slcr_bed <- data.frame(
  chr = slcr$chr_lncrna,
  start = slcr$start_lncrna - 1,
  end = slcr$end_lncrna,
  name = paste0(slcr$lncRNA_name),
  score = 0,
  strand = ".",
  thickStart = slcr$start_lncrna - 1,
  thickEnd = slcr$end_lncrna,
  itemRgb = category_colors["SLCRs"],
  expression_cat = slcr$expression_category,
  pair_name = paste0(slcr$lncRNA_name, "|", slcr$PCG_name)
)

lcr_bed <- data.frame(
  chr = lcr$chr_lncrna,
  start = lcr$start_lncrna - 1,
  end = lcr$end_lncrna,
  name = paste0(lcr$lncRNA_name),
  score = 0,
  strand = ".",
  thickStart = lcr$start_lncrna - 1,
  thickEnd = lcr$end_lncrna,
  itemRgb = category_colors["LCRs"],
  expression_cat = lcr$expression_category,
  pair_name = paste0(lcr$lncRNA_name, "|", lcr$PCG_name)
)

# PCGs
pcg_slcr <- data.frame(
  chr = slcr$chr_pcg,
  start = slcr$start_pcg - 1,
  end = slcr$end_pcg,
  name = slcr$PCG_name,
  score = 0,
  strand = ".",
  thickStart = slcr$start_pcg - 1,
  thickEnd = slcr$end_pcg,
  itemRgb = pcg_color,
  expression_cat = slcr$expression_category,
  pair_name = paste0(slcr$lncRNA_name, "|", slcr$PCG_name)
)

pcg_lcr <- data.frame(
  chr = lcr$chr_pcg,
  start = lcr$start_pcg - 1,
  end = lcr$end_pcg,
  name = lcr$PCG_name,
  score = 0,
  strand = ".",
  thickStart = lcr$start_pcg - 1,
  thickEnd = lcr$end_pcg,
  itemRgb = pcg_color,
  expression_cat = lcr$expression_category,
  pair_name = paste0(lcr$lncRNA_name, "|", lcr$PCG_name)
)

# Combining into a single track
igv_track <- bind_rows(
  slcr_bed,
  lcr_bed,
  pcg_slcr,
  pcg_lcr
)

chr_order <- c(paste0("chr",1:22),"chrX","chrY","chrM")

igv_track$chr <- factor(igv_track$chr,
                        levels = chr_order,
                        ordered = TRUE)

igv_track <- igv_track[order(igv_track$chr,
                             igv_track$start), ]

write.table(
  igv_track,
  file = "SLCR_LCR_IGV_track.bed",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

SLCR_POS <- igv_track %>% filter(expression_cat == "SLCR_POS")
LCR_POS <- igv_track %>% filter(expression_cat == "LCR_POS")
