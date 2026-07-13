
library(GenomicRanges)
library(rtracklayer)
library(tidyverse)
library(GenomicFeatures)
library(dplyr)
library(ggplot2)
library(data.table)

# Preparing the mouse file for bedtools closest
# Finding the closest pairs for mouse 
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

# Mapping the human IDs to mouse using Syntenic Liftover 
# For lncRNA then PCG
mouse_nearest_pairs <- fread("mouse_nearest_pairs.csv")
human_nearest_pairs <- fread("pcg_lncrna_nearest_human.csv")

## Preparing the human file
human_nearest_pairs <- human_nearest_pairs %>% 
  mutate(score_pcg = 0, score_lncrna = 0) %>% 
  dplyr::select(chr_pcg, start_pcg, end_pcg, ID_pcg, score_pcg, strand_pcg,
                chr_lncrna, start_lncrna, end_lncrna, ID_lncrna, score_lncrna,
                strand_lncrna, distance, Log_dist)

# Loading the Chain file
hg38_to_mm39 <- import.chain("hg38ToMm39.over.chain")

# Preparing the unique tables for lncRNA and PCG
# Human files
lncrna <- human_nearest_pairs %>% 
  dplyr::select(chr_lncrna, start_lncrna, end_lncrna, ID_lncrna, score_lncrna, strand_lncrna) %>% 
  distinct(ID_lncrna, .keep_all = T) %>% 
  mutate(chr_lncrna = ifelse(!grepl("^chr", chr_lncrna),
                             paste0("chr", chr_lncrna), chr_lncrna))

pcg <- human_nearest_pairs %>%
  dplyr::select(chr_pcg, start_pcg, end_pcg,
                ID_pcg, score_pcg, strand_pcg) %>%
  distinct(ID_pcg, .keep_all = T) %>%
  mutate(chr_pcg = ifelse(!grepl("^chr", chr_pcg),
                          paste0("chr", chr_pcg), chr_pcg))

# Building GRanges object 
## Neccessary for liftover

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

# Performing Liftover
# Human to Mouse
lncrna_lifted <- liftOver(lncrna_gr, hg38_to_mm39)
pcg_lifted    <- liftOver(pcg_gr,    hg38_to_mm39)

# IDs that have successfully lifted
lncrna_lifted_ids <- names(lncrna_lifted)[lengths(lncrna_lifted) > 0]
pcg_lifted_ids    <- names(pcg_lifted)[lengths(pcg_lifted) > 0]

# Converting to a dataframe
# Getting IDs and the Mouse info lifted
lncrna_unlisted <- unlist(lncrna_lifted)
pcg_unlisted <- unlist(pcg_lifted)

# Loading Mouse GTF to get IDs for lifted coordinates
mouse_gtf <- import("gencode.vM33.primary_assembly.annotation.gtf")
mouse_genes <- mouse_gtf[mouse_gtf$type == "gene"]
names(mouse_genes) <- sub("\\..*$", "", mouse_genes$gene_id)
hits_lncrna <- findOverlaps(lncrna_unlisted, mouse_genes, ignore.strand = T)

lncrna_mouse_ids <- data.frame(
  human_lncRNA_id = names(lncrna_unlisted)[queryHits(hits_lncrna)],
  mouse_lncrna_id   = names(mouse_genes)[subjectHits(hits_lncrna)]
) %>% distinct()

hits_pcg <- findOverlaps(pcg_unlisted, mouse_genes, ignore.strand = T)
pcg_mouse_ids <- data.frame(
  human_pcg_id = names(pcg_unlisted)[queryHits(hits_pcg)],
  mouse_pcg_id   = names(mouse_genes)[subjectHits(hits_pcg)]
) %>% distinct()

write.table(lncrna_mouse_ids, "lncrna_human_to_mouse_ids.txt",
            sep = "\t", row.names = FALSE, quote = FALSE)

write.table(pcg_mouse_ids, "pcg_human_to_mouse_ids.txt",
            sep = "\t", row.names = FALSE, quote = FALSE)

## The human to mouse ID mapping has been made

## Now joining the human IDs back to the original 
## human nearest file and adding mouse_lncrna_id and
## mouse_pcg_id for each pair

human_liftover_nearest_pairs <- human_nearest_pairs %>%
  left_join(lncrna_mouse_ids, by = c("ID_lncrna" = "human_lncRNA_id")) %>%
  left_join(pcg_mouse_ids,    by = c("ID_pcg"    = "human_pcg_id")) %>%
  distinct(ID_lncrna, ID_pcg, .keep_all = TRUE)

human_liftover_nearest_pairs <- human_liftover_nearest_pairs %>%
  filter(!is.na(mouse_lncrna_id) & !is.na(mouse_pcg_id))

fwrite(human_liftover_nearest_pairs, "human_liftover_nearest_pairs.csv")

human_liftover_nearest_pairs <- human_liftover_nearest_pairs %>%
  filter(mouse_lncrna_id != mouse_pcg_id)

conserved_pairs <- human_liftover_nearest_pairs %>%
  inner_join(mouse_nearest_pairs,
             by = c("mouse_lncrna_id" = "ID_lncrna",   # mouse lncRNA id
                    "mouse_pcg_id" = "ID_pcg"))      # mouse PCG id

conserved_pairs <- conserved_pairs %>% 
  distinct(ID_lncrna, ID_pcg, .keep_all = T)

slcr <- fread("slcr_nearest_full.csv", select = c("ID_lncrna", "ID_pcg"))
lcr <- fread("lcr_nearest_full.csv", select = c("ID_lncrna", "ID_pcg"))

conserved_slcr <- slcr %>%
  filter(
    ID_lncrna %in% conserved_pairs$ID_lncrna,
    ID_pcg %in% conserved_pairs$ID_pcg
  ) 

conserved_slcr <- conserved_pairs %>%
  filter(
    ID_lncrna %in% slcr$ID_lncrna,
    ID_pcg %in% slcr$ID_pcg
  ) %>%
  dplyr::select(ID_lncrna, ID_pcg, mouse_lncrna_id, mouse_pcg_id)

conserved_lcr <- lcr %>%
  filter(
    ID_lncrna %in% conserved_pairs$ID_lncrna,
    ID_pcg %in% conserved_pairs$ID_pcg
  ) %>%
  dplyr::select(mouse_lncrna_id, mouse_pcg_id)

conserved_lcr <- conserved_pairs %>%
  filter(
    ID_lncrna %in% lcr$ID_lncrna,
    ID_pcg %in% lcr$ID_pcg
  ) %>%
  dplyr::select(ID_lncrna, ID_pcg, mouse_lncrna_id, mouse_pcg_id)

(nrow(conserved_slcr)/nrow(conserved_pairs))*100
(nrow(conserved_lcr)/nrow(conserved_pairs))*100
  
# Distinct pairs
library(ggrepel)
slcr_distinct <- slcr %>% distinct(ID_lncrna, ID_pcg)
lcr_distinct  <- lcr  %>% distinct(ID_lncrna, ID_pcg)

conserved_slcr_distinct <- conserved_slcr %>% distinct(ID_lncrna, ID_pcg)
conserved_lcr_distinct  <- conserved_lcr  %>% distinct(ID_lncrna, ID_pcg)

total_conserved_distinct <- conserved_pairs %>% distinct(ID_lncrna, ID_pcg) %>% nrow()

n_cons_slcr <- nrow(conserved_slcr_distinct)
n_cons_lcr  <- nrow(conserved_lcr_distinct)
n_not_cons  <- total_conserved_distinct - n_cons_slcr - n_cons_lcr

# --- Plot 1 ---
pie1_df <- data.frame(
  Category = c("SLCRs", "LCRs", "Not conserved"),
  Count    = c(n_cons_slcr, n_cons_lcr, n_not_cons)
) %>%
  mutate(
    Pct   = round(Count / total_conserved_distinct * 100, 1),
    label = paste0(Count, "\n(", Pct, "%)")
  )

p1 <- ggplot(pie1_df, aes(x = "", y = Count, fill = Category)) +
  geom_bar(stat = "identity", width = 1,
           color = "white", linewidth = 0.6) +
  coord_polar(theta = "y") +
  scale_fill_manual(
    values = c("SLCRs"         = "#E8893C",
               "LCRs"          = "#4F9FD3",
               "Not conserved" = "grey75"),
    labels = c("SLCRs"         = "SLCRs",
               "LCRs"          = "LCRs",
               "Not conserved" = "Not conserved")
  ) +
  geom_text(aes(label = label),
            position = position_stack(vjust = 0.5),
            size = 3.5, color = "white", fontface = "bold") +
  labs(title    = "Conserved pairs out of total conserved",
       subtitle = paste0("Total conserved = ", total_conserved_distinct),
       fill     = NULL) +
  theme_void(base_size = 12) +
  theme(
    plot.title      = element_text(hjust = 0.5, size = 12, face = "bold"),
    plot.subtitle   = element_text(hjust = 0.5, size = 10, color = "grey50"),
    legend.position = "right",
    legend.text     = element_text(size = 10),
    legend.key.size = unit(0.8, "lines")
  )

# --- Plot 2 ---
pie2_df <- data.frame(
  Category = c("SLCRs conserved", "LCRs conserved", "Not conserved"),
  Count    = c(n_cons_slcr,
               n_cons_lcr,
               (nrow(slcr_distinct) + nrow(lcr_distinct)) - n_cons_slcr - n_cons_lcr)
) %>%
  mutate(
    total = nrow(slcr_distinct) + nrow(lcr_distinct),
    Pct   = round(Count / total * 100, 1),
    label = paste0(Count, "\n(", Pct, "%)")
  ) %>%
  arrange(desc(Category)) %>%                        # match coord_polar stacking order
  mutate(pos = cumsum(Count) - Count / 2)

p2 <- ggplot(pie2_df, aes(x = "", y = Count, fill = Category)) +
  geom_bar(stat = "identity", width = 1,
           color = "white", linewidth = 0.6) +
  coord_polar(theta = "y") +
  scale_fill_manual(
    values = c("SLCRs conserved" = "#E8893C",
               "LCRs conserved"  = "#4F9FD3",
               "Not conserved"   = "grey75")
  ) +
  geom_label_repel(
    aes(y = pos, label = label),
    nudge_x       = 0.6,
    size          = 3.5,
    show.legend   = FALSE,
    segment.size  = 0.4,
    segment.color = "grey40",
    color         = "black",
    fill          = "white",
    fontface      = "bold"
  ) +
  labs(title    = "Conserved vs total unique pairs",
       subtitle = paste0("Total unique pairs = ",
                         nrow(slcr_distinct) + nrow(lcr_distinct)),
       fill     = NULL) +
  theme_void(base_size = 12) +
  theme(
    plot.title      = element_text(hjust = 0.5, size = 12, face = "bold"),
    plot.subtitle   = element_text(hjust = 0.5, size = 10, color = "grey50"),
    legend.position = "right",
    legend.text     = element_text(size = 10),
    legend.key.size = unit(0.8, "lines")
  )


# --- Combine ---
combined_plot <- p1 + p2 +
  plot_annotation(
    title = "Syntenic Conservation of lncRNA–PCG Pairs",
    theme = theme(plot.title = element_text(hjust = 0.5, size = 14,
                                            face = "bold"))
  )

ggsave("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/local_syntenic_pairs_conservation_pies.svg",
       plot   = combined_plot,
       device = "svg",
       width  = 14,
       height = 7,
       units  = "in")

## Looking at distance 
mouse_nearest_pairs_dist <- mouse_nearest_pairs %>%
  filter(ID_lncrna %in% conserved_pairs$mouse_lncrna_id,
         ID_pcg    %in% conserved_pairs$mouse_pcg_id)

p <- ggplot(mouse_nearest_pairs_dist, aes(x = Log_dist)) +
  geom_density(fill = "#8E44AD", alpha = 0.5) +
  labs(
    x = "Log10 Distance",
    y = "Density",
    title = "Density Distribution of Pairwise Distances only conserved pairs"
  ) +
  theme_classic()
print(p)