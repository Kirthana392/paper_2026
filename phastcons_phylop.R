## Evolutionary Conservation scores between SLCRs and LCRs
## PhastCons
## Using PhastCons100way - For 100 vertebrates
library(GenomicRanges)
library(GenomicFeatures)
library(rtracklayer)
library(ggplot2)
library(ggpubr)
library(GenomicScores)
library(phastCons100way.UCSC.hg38)
library(dplyr)
library(data.table)
library(BiocParallel)
# Installing GenomicScores and phastcons
BiocManager::install("GenomicScores")
BiocManager::install("phastCons100way.UCSC.hg38")

setwd("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/phastcons_phylop")
# Reading the gtf file and building txdb
# Makes a gtf into a GRanges object
gtf <- makeTxDbFromGFF("gencode.v32.primary_assembly.annotation.gtf", format = "gtf")

# Extracting exons grouped by gene
exons_by_gene <- exonsBy(gtf, by = "gene")
names(exons_by_gene) <- sub("\\.\\d+$", "", names(exons_by_gene))

# Obtaining the SLCR and LCR files
slcr <- fread("slcr_nearest_full.csv")
lcr <- fread("lcr_nearest_full.csv")

slcr_ids <- unique(slcr$ID_lncrna)
length(slcr_ids)
lcr_ids <- unique(lcr$ID_lncrna)
length(lcr_ids)

rm(slcr)
rm(lcr)

slcr_exons <- exons_by_gene[names(exons_by_gene) %in% slcr_ids]
lcr_exons <- exons_by_gene[names(exons_by_gene) %in% lcr_ids]

# Flatenning exons per gene (exons are not double-counted)
slcr_exons_flat <-lapply(slcr_exons, reduce)
lcr_exons_flat <-lapply(lcr_exons, reduce)

# Query phastcons on exons
phast_100 <- phastCons100way.UCSC.hg38


get_exon_phastcons <- function(exons_flat_list, phast_db) {
  exons_flat_list <- as.list(exons_flat_list)
  
  sapply(exons_flat_list, function(gene_exons) {
    gene_exons <- GRanges(gene_exons)
    
    if (length(gene_exons) == 0) return(NA)
    
    result <- tryCatch(
      gscores(phast_db, gene_exons),
      error = function(e) return(NULL)
    )
    
    if (is.null(result)) return(NA)
    
    all_scores <- result$default
    
    if (length(all_scores) == 0 || all(is.na(all_scores))) return(NA)
    mean(all_scores, na.rm = TRUE)
  })
}

slcr_scores <- get_exon_phastcons(slcr_exons_flat, phast_100)
lcr_scores  <- get_exon_phastcons(lcr_exons_flat,  phast_100)


# Set up parallel backend
register(MulticoreParam(workers = parallel::detectCores() - 1))

get_exon_phastcons_parallel <- function(exons_flat_list, phast_db) {
  exons_flat_list <- as.list(exons_flat_list)
  
  bplapply(exons_flat_list, function(gene_exons) {
    gene_exons <- GRanges(gene_exons)
    
    if (length(gene_exons) == 0) return(NA)
    
    result <- tryCatch(
      gscores(phast_db, gene_exons),
      error = function(e) return(NULL)
    )
    
    if (is.null(result)) return(NA)
    
    all_scores <- result$default
    if (length(all_scores) == 0 || all(is.na(all_scores))) return(NA)
    mean(all_scores, na.rm = TRUE)
    
  }, BPPARAM = bpparam()) |> unlist()
}

slcr_scores <- get_exon_phastcons_parallel(slcr_exons_flat, phast_100)
lcr_scores  <- get_exon_phastcons_parallel(lcr_exons_flat,  phast_100)
# Plotting the scores between SLCRs and LCRs

df_plot <- data.frame(
  PhastCons_Score = c(slcr_scores, lcr_scores),
  Group = factor(
    c(rep("SLCRs", length(slcr_scores)),
      rep("LCRs",  length(lcr_scores))),
    levels = c("LCRs", "SLCRs")
  )
) |> na.omit()

setwd("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/phastcons_phylop")
df_plot <- fread("PhastCons_Score_df.csv")
category_colors <- c("SLCRs" = "#E8893C", "LCRs" = "#4F9FD3")

p <- ggplot(df_plot, aes(x = Group, y = PhastCons_Score, fill = Group)) +
  geom_boxplot(
    outlier.shape = NA, width = 0.4, linewidth = 0.7
  ) +
  #geom_jitter(width = 0.15, size = 0.8, alpha = 0.3, color = "grey30") +
  stat_compare_means(
    method      = "wilcox.test",
    comparisons = list(c("LCRs", "SLCRs")),
    label       = "p.signif",
    tip.length  = 0.02,
    
  ) +
  scale_fill_manual(values = category_colors) +
  labs(
    title    = "Exonic PhastCons Conservation",
    #subtitle = "Mean PhastCons score over reduced exonic nucleotides | hg38 100-way",
    x        = "lncRNA Category",
    y        = "Mean Exon PhastCons Score",
    #caption  = "Wilcoxon rank-sum test | Exons reduced to avoid overlap double-counting"
  ) +
  theme_classic(base_size = 13) +
  theme(
    legend.position = "none",
    # Title
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    
    # Axis titles
    axis.title.x = element_text(size = 18, face = "bold"),
    axis.title.y = element_text(size = 18, face = "bold"),
    
    # Axis tick labels
    axis.text.x = element_text(size = 16, face = "bold"),
    axis.text.y = element_text(size = 16, face = "bold")
  )
print(p)

ggsave(
  filename = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/phastcons.png",
  plot = p,
  width = 5,
  height = 5,
  dpi = 300
)
ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/phastcons.svg",
  p,
  width = 5,
  height = 5
)

# ECDF PLOT
library(ggplot2)
library(ggpubr)

p <- ggplot(
  df_plot,
  aes(x = PhastCons_Score,
      color = Group)
) +
  stat_ecdf(
    linewidth = 1.2
  ) +
  scale_color_manual(values = category_colors) +
  labs(
    title = "Exonic PhastCons Conservation",
    x = "Mean Exon PhastCons Score",
    y = "Cumulative Fraction"
  ) +
  theme_classic(base_size = 13) +
  theme(
    legend.title = element_blank(),
    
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

pval <- wilcox.test(
  PhastCons_Score ~ Group,
  data = df_plot
)$p.value

sig_label <- ifelse(
  pval < 0.001, "***",
  ifelse(
    pval < 0.01, "**",
    ifelse(
      pval < 0.05, "*", "ns"
    )
  )
)

p <- p +
  annotate(
    "text",
    x = 0.35,
    y = 0.75,
    label = sig_label,
    size = 10#,
    #fontface = "bold"
  )
print(p)
ggsave(
  filename = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/phastcons_ecdf.png",
  plot = p,
  width = 7,
  height = 5,
  dpi = 300
)
ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/phastcons_ecdf.svg",
  p,
  width = 7,
  height = 5
)