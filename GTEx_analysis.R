# Trial: To see how many of my SLCRs are expressed in human tissues
# GTEx trial
GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm <- read.delim("~/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/global_synt/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct", header=FALSE, comment.char="#")
gtex <- GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm

gtex <- gtex[-1, ]
colnames(gtex) <- gtex[1,]
gtex <- gtex[-1, ]
gtex <- gtex[, -2]
gtex <- gtex %>%
  mutate(Name = sub("\\..*$", "", Name)) %>%  distinct(Name, .keep_all = T)

slcr <- fread("slcr_nearest_full.csv")
lcr <- fread("lcr_nearest_full.csv")

slcr_genes <- unique(slcr$ID_lncrna)
lcr_genes <- unique(lcr$ID_lncrna)

slcr_gtex <- gtex %>% filter(Name %in% slcr_genes)
lcr_gtex <- gtex %>% filter(Name %in% lcr_genes)

expr_cols <- 2:69

slcr_gtex[, expr_cols] <- lapply(slcr_gtex[, expr_cols], as.numeric)
lcr_gtex[, expr_cols] <- lapply(lcr_gtex[, expr_cols], as.numeric)
slcr_gtex$mean_expr <- rowMeans(slcr_gtex[, expr_cols], na.rm = TRUE)
lcr_gtex$mean_expr  <- rowMeans(lcr_gtex[, expr_cols], na.rm = TRUE)
category_colors <- c("LCRs" = "#4F9FD3", "SLCRs" = "#E8893C")
upper <- quantile(
  c(lcr_gtex$mean_expr, slcr_gtex$mean_expr),
  0.95,
  na.rm = TRUE
)

upper
plot_df <- rbind(
  data.frame(
    Group = "SLCRs",
    MeanExpression = slcr_gtex$mean_expr
  ),
  data.frame(
    Group = "LCRs",
    MeanExpression = lcr_gtex$mean_expr
  )
)

library(ggpubr)

p <- ggplot(plot_df,
            aes(Group,
                MeanExpression,
                fill = Group)) +
  geom_boxplot(
    width = 0.5,
    outlier.shape = NA,
    linewidth = 0.5
  ) +
  stat_compare_means(
    comparisons = list(c("LCRs", "SLCRs")),
    method = "wilcox.test",
    label = "p.signif",
    tip.length = 0.02,
    bracket.size = 0.8,
    size = 6,
    label.y = 4.0
  ) +
  labs(
    title = "Mean Expression",
    x = "lncRNA Category",
    y = "Mean Reads (TPM)"
  ) +
  scale_fill_manual(values = category_colors) +
  coord_cartesian(ylim = c(0, upper)) +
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
library(ggsignif)

p1 <- p +
  annotate("segment",
           x = 1, xend = 2,
           y = 4.5, yend = 4.5,
           linewidth = 0.8) +
  annotate("segment",
           x = 1, xend = 1,
           y = 4.5, yend = 4.3,
           linewidth = 0.8) +
  annotate("segment",
           x = 2, xend = 2,
           y = 4.5, yend = 4.3,
           linewidth = 0.8) +
  annotate("text",
           x = 1.5,
           y = 4.7,
           label = "****",
           size = 8,
           fontface = "bold") +
  coord_cartesian(ylim = c(0, 5))
ggsave(
    filename = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/gtex_exp.png",
    plot = p1,
    width = 5,
    height = 5,
    dpi = 300
  )
ggsave(
    "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/gtex_exp.svg",
    p1,
    width = 5,
    height = 5
  )
plot(p1)

# 
# Columns containing GTEx tissue expression values
expr_cols <- 2:69

# Number of tissues with TPM > 0 for each lncRNA
slcr_gtex$n_tissues_expr <- rowSums(slcr_gtex[, expr_cols] > 0, na.rm = TRUE)
lcr_gtex$n_tissues_expr  <- rowSums(lcr_gtex[, expr_cols] > 0, na.rm = TRUE)

# Average number of tissues expressed in
mean_slcr <- mean(slcr_gtex$n_tissues_expr, na.rm = TRUE)
mean_lcr  <- mean(lcr_gtex$n_tissues_expr, na.rm = TRUE)

cat("Average tissues expressed (TPM > 0)\n")
cat("SLCRs:", round(mean_slcr, 2), "\n")
cat("LCRs :", round(mean_lcr, 2), "\n")

wilcox.test(
  slcr_gtex$n_tissues_expr,
  lcr_gtex$n_tissues_expr
)

plot_df <- bind_rows(
  data.frame(
    Group = "SLCRs",
    Tissues_Expressed = slcr_gtex$n_tissues_expr
  ),
  data.frame(
    Group = "LCRs",
    Tissues_Expressed = lcr_gtex$n_tissues_expr
  )
)

# Count tissues with TPM > 0
lncrna_gtex <- bind_rows(slcr_gtex, lcr_gtex)

med <- median(unlist(lncrna_gtex[, 2:69]), na.rm = TRUE)
slcr_gtex$n_tissues_expr <- rowSums(slcr_gtex[, expr_cols] > med, na.rm = TRUE)
lcr_gtex$n_tissues_expr  <- rowSums(lcr_gtex[, expr_cols] > med, na.rm = TRUE)

plot_df <- bind_rows(
  data.frame(
    Group = "SLCRs",
    Tissues_Expressed = slcr_gtex$n_tissues_expr
  ),
  data.frame(
    Group = "LCRs",
    Tissues_Expressed = lcr_gtex$n_tissues_expr
  )
)

category_colors <- c(
  "LCRs" = "#4F9FD3",
  "SLCRs" = "#E8893C"
)

# Calculate p-value
pval <- wilcox.test(Tissues_Expressed ~ Group, data = plot_df)$p.value

upper <- max(plot_df$Tissues_Expressed, na.rm = TRUE)

p <- ggplot(
  plot_df,
  aes(
    Group,
    Tissues_Expressed,
    fill = Group
  )
) +
  geom_boxplot(
    width = 0.5,
    outlier.shape = NA,
    linewidth = 0.5
  ) +
  labs(
    title = "Number of GTEx tissues with TPM > Total Median",
    x = "lncRNA Category",
    y = "Number of GTEx tissues"
  ) +
  scale_fill_manual(values = category_colors) +
  coord_cartesian(ylim = c(0, upper + 8)) +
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
    )
  )

# Add significance bracket manually
p1 <- p +
  annotate(
    "segment",
    x = 1, xend = 2,
    y = upper + 2, yend = upper + 2,
    linewidth = 0.8
  ) +
  annotate(
    "segment",
    x = 1, xend = 1,
    y = upper + 2, yend = upper + 0.5,
    linewidth = 0.8
  ) +
  annotate(
    "segment",
    x = 2, xend = 2,
    y = upper + 2, yend = upper + 0.5,
    linewidth = 0.8
  ) +
  annotate(
    "text",
    x = 1.5,
    y = upper + 3.5,
    label = ifelse(
      pval < 1e-4, "****",
      ifelse(
        pval < 1e-3, "***",
        ifelse(
          pval < 1e-2, "**",
          ifelse(pval < 0.05, "*", "ns")
        )
      )
    ),
    size = 8,
    fontface = "bold"
  )

ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/gtex_tissue_breadth.png",
  p1,
  width = 6,
  height = 5,
  dpi = 300
)

ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/gtex_tissue_breadth.svg",
  p1,
  width = 6,
  height = 5
)

plot(p1)

# Getting the gene names 
library(gprofiler2)
slcr <- fread("slcr_nearest_full.csv")
lcr <- fread("lcr_nearest_full.csv")

slcr_genes <- unique(slcr$ID_lncrna)
lcr_genes <- unique(lcr$ID_lncrna)

# Convert IDs
slcr_names <- gconvert(
  query = slcr_genes,
  organism = "hsapiens"
)
slcr_names <- slcr_names %>% filter(name != "None")
slcr_names <- slcr_names$name
print(slcr_names)
well_studied_lncrnas <- c(
  "HOTAIR",
  "CDKN2A-AS1",   # ANRIL
  "PACERR",
  "TARID",
  "PLUT",
  "FLICR",
  "PANCR",
  "HOXA11-AS",
  "HOXA10-AS",
  "DLX6-AS1",
  "FOXD2-AS1",
  "LINC00973",
  "UCA1-AS1",
  "CCAT2",
  "GAPLINC",
  "PCAT6",
  "GHET1",
  "HOXB-AS3",
  "HAGLR",
  "LNCPRESS1",
  "MIR137HG",
  "MIR124-1HG",
  "MIR106AHG",
  "MIR130AHG",
  "MIR497HG",
  "GRASLND",
  "GATA3-AS1",
  "WT1-AS"
)
slcrs_ws <- as.data.frame(intersect(well_studied_lncrnas, slcr_names))
print(slcrs_ws)
lcr_names <- gconvert(
  query = lcr_genes,
  organism = "hsapiens"
)
lcr_names <- lcr_names %>% filter(name != "None")
lcr_names <- as.data.frame(lcr_names$name)
print(lcr_names)

fwrite(slcrs_ws, "well_studies_slcrs.csv")
fwrite(lcr_names, "lcrs_list.csv")
