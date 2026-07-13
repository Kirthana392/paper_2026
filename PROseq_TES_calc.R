# For PRO-Seq termination index calculations
library(data.table)
library(dplyr)

### LCRs ###
df <- fread("/home/msc/Kirthana_2024/post-thesis/epi_multiome_results/lncrna_pcg_closeby/lcr_nearest_full.csv")
lncrna_pairs <- df %>% select("chr_lncrna", "start_lncrna", "end_lncrna", "ID_lncrna")
pcg_pairs <- df %>% select("chr_pcg", "start_pcg", "end_pcg", "ID_pcg")
lncrna_pairs <- unique(lncrna_pairs)
pcg_pairs <- unique(pcg_pairs)

window_func <- function(df, start_col, end_col) {
  df %>%
    mutate(
      win_start = .data[[end_col]] - 500,
      win_end   = .data[[end_col]] + 500
    )
}

lncrna_pairs <- window_func(lncrna_pairs, start_col = "start_lncrna", end_col = "end_lncrna")
pcg_pairs    <- window_func(pcg_pairs, start_col = "start_pcg", end_col = "end_pcg")

lncrna_bed <- lncrna_pairs %>%
  select(chr_lncrna, win_start, win_end, ID_lncrna)

write.table(
  lncrna_bed,
  file = "lncrna_tes_lcr.bed",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

pcg_bed <- pcg_pairs %>%
  select(chr_pcg, win_start, win_end, ID_pcg)

write.table(
  pcg_bed,
  file = "pcg_tes_lcr.bed",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

# Annotation of PRO-seq reads around the TES site 

homer_path <- "/home/msc/Kirthana_2024/post-thesis/groseq/homer/bin"
annotatepeaks <- file.path(homer_path, "annotatePeaks.pl")

system(
  paste(
    "export PATH=$PATH:/home/msc/Kirthana_2024/post-thesis/groseq/homer/bin &&",
    annotatepeaks,
    "/home/msc/Kirthana_2024/post-thesis/epi_multiome_results/lncrna_pcg_closeby/proseq_results/lncrna_tes_lcr.bed",
    "hg38",
    "-size given",
    "-noadj -noann -nogene",
    "-d",
    "./SRR6727862_TagDir",
    "./SRR6727864_TagDir",
    "./SRR6727866_TagDir",
    "./SRR6727868_TagDir",
    "./SRR6727870_TagDir",
    "./SRR6727872_TagDir",
    "./SRR6727874_TagDir",
    "./SRR6727876_TagDir",
    "./SRR6727878_TagDir",
    "./SRR6727880_TagDir",
    "./SRR6727882_TagDir",
    "> lncrna_tes_lcr_proseq_raw_counts.csv"
  )
)

### SLCRs ###

df <- fread("/home/msc/Kirthana_2024/post-thesis/eTI_multiome_results/lncrna_pcg_closeby/slcr_nearest_full.csv")
lncrna_pairs <- df %>% select("chr_lncrna", "start_lncrna", "end_lncrna", "ID_lncrna")
pcg_pairs <- df %>% select("chr_pcg", "start_pcg", "end_pcg", "ID_pcg")
lncrna_pairs <- unique(lncrna_pairs)
pcg_pairs <- unique(pcg_pairs)

window_func <- function(df, start_col, end_col) {
  df %>%
    mutate(
      win_start = .data[[end_col]] - 500,
      win_end   = .data[[end_col]] + 500
    )
}

lncrna_pairs <- window_func(lncrna_pairs, start_col = "start_lncrna", end_col = "end_lncrna")
pcg_pairs    <- window_func(pcg_pairs, start_col = "start_pcg", end_col = "end_pcg")

lncrna_bed <- lncrna_pairs %>%
  select(chr_lncrna, win_start, win_end, ID_lncrna)

write.table(
  lncrna_bed,
  file = "lncrna_tes_slcr.bed",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

pcg_bed <- pcg_pairs %>%
  select(chr_pcg, win_start, win_end, ID_pcg)

write.table(
  pcg_bed,
  file = "pcg_tes_slcr.bed",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

# Annotation of PRO-seq reads around the TES site 

homer_path <- "/home/msc/Kirthana_2024/post-thesis/groseq/homer/bin"
annotatepeaks <- file.path(homer_path, "annotatePeaks.pl")

system(
  paste(
    "export PATH=$PATH:/home/msc/Kirthana_2024/post-thesis/groseq/homer/bin &&",
    annotatepeaks,
    "/home/msc/Kirthana_2024/post-thesis/eTI_multiome_results/lncrna_pcg_closeby/proseq_results/pcg_tes_slcr.bed",
    "hg38",
    "-size given",
    "-noadj -noann -nogene",
    "-d",
    "./SRR6727862_TagDir",
    "./SRR6727864_TagDir",
    "./SRR6727866_TagDir",
    "./SRR6727868_TagDir",
    "./SRR6727870_TagDir",
    "./SRR6727872_TagDir",
    "./SRR6727874_TagDir",
    "./SRR6727876_TagDir",
    "./SRR6727878_TagDir",
    "./SRR6727880_TagDir",
    "./SRR6727882_TagDir",
    "> pcg_tes_slcr_proseq_raw_counts.csv"
  )
)

# PRO-SEQ calculations
setwd("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/proseq")
# TES reads
l <- fread("lncrna_tes_lcr_proseq_raw_counts.csv")
p <- fread("pcg_tes_lcr_proseq_raw_counts.csv")
# Renaming columns 
colnames(l) <- c("ID_lncrna","chr_lncrna","start_lncrna","end_lncrna","Strand","Peak_score","R_size",paste0("RC", 1:11, "_l"))
colnames(p) <- c("ID_pcg","chr_pcg","start_pcg","end_pcg","Strand","Peak_score","R_size",paste0("RC", 1:11, "_p"))

# Performing RPM normalization
dge_l <- DGEList(counts = l)
dge_p <- DGEList(counts = p)
# Normalization factor calculation
dge_l <- calcNormFactors(dge_l)
dge_p <- calcNormFactors(dge_p)

# Getting Reads per million normalization
#    Using log=TRUE gives you CPM, which is still interpretable. 
normalized_rpm_l <- cpm(dge_l, normalized.lib.sizes = TRUE, log = FALSE)
colnames(normalized_rpm_l) <- paste0("RPM_", colnames(normalized_rpm_l))

normalized_rpm_p <- cpm(dge_p, normalized.lib.sizes = TRUE, log = FALSE)
colnames(normalized_rpm_p) <- paste0("RPM_", colnames(normalized_rpm_p))

# 5. Create the final data frame 
final_df_l <- data.frame(
  ID_lncrna = dge_l$genes$ID_lncrna,
  chr_lncrna = dge_l$genes$chr_lncrna,        # Get Chr from original DGE object
  start_lncrna = dge_l$genes$start_lncrna,    # Get Start from original DGE object
  end_lncrna = dge_l$genes$end_lncrna,        # Get End from original DGE object
  normalized_rpm_l
)

final_df_p <- data.frame(
  ID_pcg = dge_p$genes$ID_pcg,
  chr_pcg = dge_p$genes$chr_pcg,        # Get Chr from original DGE object
  start_pcg = dge_p$genes$start_pcg,    # Get Start from original DGE object
  end_pcg = dge_p$genes$end_pcg,        # Get End from original DGE object
  normalized_rpm_p
)

df <- fread("lcr_nearest_full.csv")
df <- df %>%
  left_join(
    final_df_l %>% select(ID_lncrna, starts_with("RPM_")),
    by = c("ID_lncrna" = "ID_lncrna")
  )
df <- df %>%
  left_join(
    final_df_p %>% select(ID_pcg, starts_with("RPM_")),
    by = c("ID_pcg" = "ID_pcg")
  ) 

fwrite(df, "lcr_tes_nearest_proseq_rpm.csv")

# Calculation steps

gb_slcr <- fread("slcr_gb_nearest_proseq_rpm.csv")
tes_slcr <- fread("slcr_tes_nearest_proseq_rpm.csv")
gb_lcr <- fread("lcr_gb_nearest_proseq_rpm.csv")
tes_lcr <- fread("lcr_tes_nearest_proseq_rpm.csv")
gb_slcr$Type <- c("SLCRs")
tes_slcr$Type <- c("SLCRs")
gb_lcr$Type <- c("LCRs")
tes_lcr$Type <- c("LCRs")

gb <- bind_rows(gb_slcr, gb_lcr)
tes <- bind_rows(tes_slcr, tes_lcr)

gb_lncrna <- gb %>% select(ID_lncrna, chr_lncrna, start_lncrna, end_lncrna, expression_category, Type, starts_with("RPM") & ends_with("_l"))
gb_pcg <- gb %>% select(ID_pcg,chr_pcg,start_pcg,end_pcg,expression_category, Type, starts_with("RPM") & ends_with("_p"))
tes_lncrna <- tes %>% select(ID_lncrna,chr_lncrna,start_lncrna,end_lncrna,expression_category, Type, starts_with("RPM") & ends_with("_l"))
tes_pcg <- tes %>% select(ID_pcg,chr_pcg,start_pcg,end_pcg,expression_category, Type, starts_with("RPM") & ends_with("_p"))

gb_lncrna <- gb_lncrna %>% mutate(Gene_Length_l = abs(end_lncrna - (start_lncrna + 500)))
gb_pcg <- gb_pcg %>% mutate(Gene_Length_p = abs(end_pcg - (start_pcg + 500)))
tes_lncrna <- tes_lncrna %>% mutate(Gene_Length_l = 1000)
tes_pcg <- tes_pcg %>% mutate(Gene_Length_p = 1000)

gb_tes_lncrna <- gb_lncrna %>%
  inner_join(
    tes_lncrna,
    by = c("ID_lncrna", "expression_category"),
    suffix = c("_gb", "_tes")
  ) %>%
  distinct(ID_lncrna, expression_category, .keep_all = TRUE)

gb_tes_pcg <- gb_pcg %>%
  inner_join(
    tes_pcg,
    by = c("ID_pcg", "expression_category"),
    suffix = c("_gb", "_tes")
  ) %>%
  distinct(ID_pcg, expression_category, .keep_all = TRUE)

gb_tes_lncrna <- gb_tes_lncrna %>%
  mutate(
    TI_RC1 = (RPM_RC1_l_tes * Gene_Length_l_gb) / (RPM_RC1_l_gb * Gene_Length_l_tes),
    TI_RC2 = (RPM_RC2_l_tes * Gene_Length_l_gb) / (RPM_RC2_l_gb * Gene_Length_l_tes),
    TI_RC3 = (RPM_RC3_l_tes * Gene_Length_l_gb) / (RPM_RC3_l_gb * Gene_Length_l_tes),
    TI_RC4 = (RPM_RC4_l_tes * Gene_Length_l_gb) / (RPM_RC4_l_gb * Gene_Length_l_tes),
    TI_RC5 = (RPM_RC5_l_tes * Gene_Length_l_gb) / (RPM_RC5_l_gb * Gene_Length_l_tes),
    TI_RC6 = (RPM_RC6_l_tes * Gene_Length_l_gb) / (RPM_RC6_l_gb * Gene_Length_l_tes),
    TI_RC7 = (RPM_RC7_l_tes * Gene_Length_l_gb) / (RPM_RC7_l_gb * Gene_Length_l_tes),
    TI_RC8 = (RPM_RC8_l_tes * Gene_Length_l_gb) / (RPM_RC8_l_gb * Gene_Length_l_tes),
    TI_RC9 = (RPM_RC9_l_tes * Gene_Length_l_gb) / (RPM_RC9_l_gb * Gene_Length_l_tes),
    TI_RC10 = (RPM_RC10_l_tes * Gene_Length_l_gb) / (RPM_RC10_l_gb * Gene_Length_l_tes),
    TI_RC11 = (RPM_RC11_l_tes * Gene_Length_l_gb) / (RPM_RC11_l_gb * Gene_Length_l_tes)
  )

gb_tes_pcg <- gb_tes_pcg %>%
  mutate(
    TI_RC1 = (RPM_RC1_p_tes * Gene_Length_p_gb) / (RPM_RC1_p_gb * Gene_Length_p_tes),
    TI_RC2 = (RPM_RC2_p_tes * Gene_Length_p_gb) / (RPM_RC2_p_gb * Gene_Length_p_tes),
    TI_RC3 = (RPM_RC3_p_tes * Gene_Length_p_gb) / (RPM_RC3_p_gb * Gene_Length_p_tes),
    TI_RC4 = (RPM_RC4_p_tes * Gene_Length_p_gb) / (RPM_RC4_p_gb * Gene_Length_p_tes),
    TI_RC5 = (RPM_RC5_p_tes * Gene_Length_p_gb) / (RPM_RC5_p_gb * Gene_Length_p_tes),
    TI_RC6 = (RPM_RC6_p_tes * Gene_Length_p_gb) / (RPM_RC6_p_gb * Gene_Length_p_tes),
    TI_RC7 = (RPM_RC7_p_tes * Gene_Length_p_gb) / (RPM_RC7_p_gb * Gene_Length_p_tes),
    TI_RC8 = (RPM_RC8_p_tes * Gene_Length_p_gb) / (RPM_RC8_p_gb * Gene_Length_p_tes),
    TI_RC9 = (RPM_RC9_p_tes * Gene_Length_p_gb) / (RPM_RC9_p_gb * Gene_Length_p_tes),
    TI_RC10 = (RPM_RC10_p_tes * Gene_Length_p_gb) / (RPM_RC10_p_gb * Gene_Length_p_tes),
    TI_RC11 = (RPM_RC11_p_tes * Gene_Length_p_gb) / (RPM_RC11_p_gb * Gene_Length_p_tes)
  )
# Taking the median TI across all samples 
gb_tes_lncrna <- gb_tes_lncrna %>%
  rowwise() %>%
  mutate(
    median_TI = median(c_across(TI_RC1:TI_RC11), na.rm = FALSE)
  ) %>%
  ungroup()
gb_tes_pcg <- gb_tes_pcg %>%
  rowwise() %>%
  mutate(
    median_TI = median(c_across(TI_RC1:TI_RC11), na.rm = FALSE)
  ) %>%
  ungroup()

gb_tes_lncrna$Type_gb <- factor(
  gb_tes_lncrna$Type_gb,
  levels = c("LCRs", "SLCRs")
)

category_colors <- c("SLCRs" = "#E8893C", 
                     "LCRs" = "#4F9FD3") 

# Adding significance stars
comparisons <- list(
  c("LCRs", "SLCRs")
)

p <- ggplot(
  gb_tes_lncrna,
  aes(
    x = Type_gb,
    y = log2(median_TI),
    fill = Type_gb
  )
) +
  geom_boxplot(outlier.shape = NA, width = 0.6) +
  
  scale_fill_manual(values = category_colors) +
  
  stat_compare_means(
    comparisons = comparisons,
    method = "wilcox.test",
    label = "p.signif"
  ) +
  
  labs(
    x = "Expression Category",
    y = "Median Termination Index",
    title = "Median Termination Index of lncRNAs"
  ) +
  
  theme_minimal(base_size = 14) +
  
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.6),
    axis.title.x = element_text(size = 12, face = "bold"),
    axis.title.y = element_text(size = 12, face = "bold"),
    axis.text.x  = element_text(size = 10, face = "bold", angle = 45, hjust = 1),
    axis.text.y  = element_text(size = 10, face = "bold"),
    legend.position = "none"
  ) +
  ylim(c(-10, 20))

print(p)

ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/Proseq_TI_lncRNAs.svg",
  plot = p,
  width = 5,
  height = 4
)

combined_data <- bind_rows(
  gb_tes_lncrna %>%
    select(expression_category, median_TI) %>%
    mutate(gene_type = "lncRNA"),
  gb_tes_pcg %>%
    select(expression_category, median_TI) %>%
    mutate(gene_type = "PCG")
)

category_colors <- c(
  "SLCR_POS" = "#D55E00",  # Nature-style vermillion (warm strong)
  "SLCR_NEG" = "#F4B183",  # soft peach (warm light)
  "LCR_POS"  = "#0072B2",  # Nature-style deep blue (cool strong)
  "LCR_NEG"  = "#9CCAE2"   # light sky blue (cool light)
)

combined_data$expression_category <- factor(
  combined_data$expression_category,
  levels = c("LCR_POS", "LCR_NEG", "SLCR_POS", "SLCR_NEG")
)

comparisons <- list(
  c("lncRNA", "PCG")
)

panel_data <- data.frame(
  xmin = c(1.00, 2.00, 3.00, 4.00),
  xmax = c(1.35, 2.35, 3.35, 4.35),
  ymin = -Inf,
  ymax = Inf,
  region = "PCG"
)

# Add a dummy lncRNA background for legend
panel_data_lnc <- data.frame(
  xmin = c(0.6, 1.6, 2.6, 3.6),
  xmax = c(1.0, 2.0, 3.0, 4.0),
  ymin = -Inf,
  ymax = Inf,
  region = "lncRNA"
)

all_panel_data <- rbind(panel_data, panel_data_lnc)

combined_data <- combined_data %>%
  dplyr::mutate(log_TI = log2(median_TI)) %>%
  dplyr::filter(
    !is.na(log_TI),
    is.finite(log_TI)
  )
combined_data <- combined_data %>%
  dplyr::group_by(expression_category) %>%
  dplyr::filter(dplyr::n_distinct(gene_type) == 2) %>%
  dplyr::ungroup()

stat_df <- combined_data %>%
  group_by(expression_category) %>%
  wilcox_test(log_TI ~ gene_type) %>%  # or t_test depending on your preference
  adjust_pvalue(method = "bonferroni") %>%
  add_significance() %>%
  add_xy_position(x = "expression_category", dodge = 0.7)  # dodge should match your plot

p <- ggplot(
  combined_data,
  aes(
    x = expression_category,
    y = log2(median_TI),
    group = interaction(expression_category, gene_type)
  )
) +
  # Grey/white panels with legend
  geom_rect(
    data = all_panel_data,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = region),
    inherit.aes = FALSE,
    alpha = 0.4
  ) +
  scale_fill_manual(values = c("PCG" = "grey70", "lncRNA" = "white"), name = "Gene Type") +
  guides(fill = guide_legend(override.aes = list(color = "black"))) + 
  # Allow a new fill scale for boxplots
  ggnewscale::new_scale_fill() +
  
  # Boxplots with category colors, no legend
  geom_boxplot(
    aes(fill = expression_category, group = interaction(expression_category, gene_type)),
    position = position_dodge(width = 0.7),
    width = 0.6,
    outlier.shape = NA,
    alpha = 0.7,
    show.legend = FALSE
  ) +
  scale_fill_manual(values = category_colors) +
  
  # Significance brackets
  stat_pvalue_manual(
    stat_df,
    label = "p.adj.signif",
    tip.length = 0.01,
    bracket.size = 0.4,
    size = 5,
    position = position_dodge(width = 0.7)
  ) +
  
  scale_shape_manual(values = c("lncRNA" = 16, "PCG" = 17)) +
  
  # X-axis order
  scale_x_discrete(limits = c("LCR_POS", "LCR_NEG", "SLCR_POS", "SLCR_NEG")) +
  
  theme_minimal(base_size = 16) +
  labs(
    x = "Expression category",
    y = "Median Termination Index",
    title = "Median Termination Index: lncRNAs and PCGs",
    shape = "Gene type"
  ) +
  theme(
    plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
    axis.title.x = element_text(size = 18, face = "bold"),
    axis.title.y = element_text(size = 18, face = "bold"),
    axis.text.x  = element_text(size = 18, face = "bold", angle = 45, hjust = 1),
    axis.text.y  = element_text(size = 18, face = "bold"),
    legend.position = "right",
    panel.grid.major = element_line(color = "white"),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, size = 1),
    axis.line = element_line(color = "black"),
    legend.text = element_text(size = 16, face = "bold")
  ) +
  ylim(c(-10, 20))

print(p)

ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/Proseq_TI_lncRNAs_PCG.svg",
  plot = p,
  width = 8,
  height = 6
)