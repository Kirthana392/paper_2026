# PROSEQ PRE-PROCESSING (FASTQ to RPM COUNTS)
# The output is stored in /home/msc/Kirthana_2024/post-thesis/epi_multiome_results/lncrna_pcg_closeby/proseq_results
library(data.table)
library(dplyr)
library(edgeR)
library(tidyr)
library(rstatix)
library(ggplot2)
library(ggpubr)
library(rstatix)
library(ggnewscale)

setwd("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/proseq/data_to_use")

# GB reads
l <- fread("lncrna_gb_slcr_raw_counts.csv")
p <- fread("pcg_gb_slcr_raw_counts.csv")

l <- fread("lncrna_gb_lcr_raw_counts.csv")
p <- fread("pcg_gb_lcr_raw_counts.csv")

# TSS reads
l <- fread("lncrna_tss_slcr_raw_counts.csv")
p <- fread("pcg_tss_slcr_raw_counts.csv")

l <- fread("lncrna_tss_lcr_raw_counts.csv")
p <- fread("pcg_tss_lcr_raw_counts.csv")

# Renaming columns 
colnames(l) <- c("ID_lncrna","chr_lncrna","start_lncrna","end_lncrna","strand_lncrna","Peak_score","R_size",paste0("RC", 1:11, "_l"))
colnames(p) <- c("ID_pcg","chr_pcg","start_pcg","end_pcg","strand_pcg","Peak_score","R_size",paste0("RC", 1:11, "_p"))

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

df <- fread("slcr_nearest_full.csv")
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

fwrite(df, "slcr_gb_nearest_proseq_rpm.csv")
fwrite(df, "lcr_gb_nearest_proseq_rpm.csv")
fwrite(df, "slcr_tss_nearest_proseq_rpm.csv")
fwrite(df, "lcr_tss_nearest_proseq_rpm.csv")

# Calculation steps follow here :

gb_slcr <- fread("slcr_gb_nearest_proseq_rpm.csv")
tss_slcr <- fread("slcr_tss_nearest_proseq_rpm.csv")
gb_lcr <- fread("lcr_gb_nearest_proseq_rpm.csv")
tss_lcr <- fread("lcr_tss_nearest_proseq_rpm.csv")
gb_slcr$Type <- c("SLCRs")
tss_slcr$Type <- c("SLCRs")
gb_lcr$Type <- c("LCRs")
tss_lcr$Type <- c("LCRs")

gb <- bind_rows(gb_slcr, gb_lcr)
tss <- bind_rows(tss_slcr, tss_lcr)

gb_lncrna <- gb %>% select(ID_lncrna, chr_lncrna, start_lncrna, end_lncrna, strand_lncrna, expression_category, Type, starts_with("RPM") & ends_with("_l"))
gb_pcg <- gb %>% select(ID_pcg,chr_pcg,start_pcg,end_pcg,strand_pcg, expression_category, Type, starts_with("RPM") & ends_with("_p"))
tss_lncrna <- tss %>% select(ID_lncrna,chr_lncrna,start_lncrna,end_lncrna,strand_lncrna,expression_category, Type, starts_with("RPM") & ends_with("_l"))
tss_pcg <- tss %>% select(ID_pcg,chr_pcg,start_pcg,end_pcg,strand_pcg,expression_category, Type, starts_with("RPM") & ends_with("_p"))

# Getting gene length
gb_lncrna <- gb_lncrna %>%
  mutate(
    Gene_Length_l = ifelse(
      strand_lncrna == "+",
      end_lncrna - (start_lncrna + 500),
      (end_lncrna - 500) - start_lncrna
    )
  )

gb_pcg <- gb_pcg %>%
  mutate(
    Gene_Length_p = ifelse(
      strand_pcg == "+",
      end_pcg - (start_pcg + 500),
      (end_pcg - 500) - start_pcg
    )
  )
tss_lncrna <- tss_lncrna %>% mutate(Gene_Length_l = 1000)
tss_pcg <- tss_pcg %>% mutate(Gene_Length_p = 1000)

gb_tss_lncrna <- gb_lncrna %>%
  inner_join(
    tss_lncrna,
    by = c("ID_lncrna", "expression_category"),
    suffix = c("_gb", "_tss")
  ) %>%
  distinct(ID_lncrna, expression_category, .keep_all = TRUE)

gb_tss_pcg <- gb_pcg %>%
  inner_join(
    tss_pcg,
    by = c("ID_pcg", "expression_category"),
    suffix = c("_gb", "_tss")
  ) %>%
  distinct(ID_pcg, expression_category, .keep_all = TRUE)

gb_tss_lncrna <- gb_tss_lncrna %>%
  mutate(
    PI_RC1 = (RPM_RC1_l_tss * Gene_Length_l_gb) / (RPM_RC1_l_gb * Gene_Length_l_tss),
    PI_RC2 = (RPM_RC2_l_tss * Gene_Length_l_gb) / (RPM_RC2_l_gb * Gene_Length_l_tss),
    PI_RC3 = (RPM_RC3_l_tss * Gene_Length_l_gb) / (RPM_RC3_l_gb * Gene_Length_l_tss),
    PI_RC4 = (RPM_RC4_l_tss * Gene_Length_l_gb) / (RPM_RC4_l_gb * Gene_Length_l_tss),
    PI_RC5 = (RPM_RC5_l_tss * Gene_Length_l_gb) / (RPM_RC5_l_gb * Gene_Length_l_tss),
    PI_RC6 = (RPM_RC6_l_tss * Gene_Length_l_gb) / (RPM_RC6_l_gb * Gene_Length_l_tss),
    PI_RC7 = (RPM_RC7_l_tss * Gene_Length_l_gb) / (RPM_RC7_l_gb * Gene_Length_l_tss),
    PI_RC8 = (RPM_RC8_l_tss * Gene_Length_l_gb) / (RPM_RC8_l_gb * Gene_Length_l_tss),
    PI_RC9 = (RPM_RC9_l_tss * Gene_Length_l_gb) / (RPM_RC9_l_gb * Gene_Length_l_tss),
    PI_RC10 = (RPM_RC10_l_tss * Gene_Length_l_gb) / (RPM_RC10_l_gb * Gene_Length_l_tss),
    PI_RC11 = (RPM_RC11_l_tss * Gene_Length_l_gb) / (RPM_RC11_l_gb * Gene_Length_l_tss)
  )

gb_tss_pcg <- gb_tss_pcg %>%
  mutate(
    PI_RC1 = (RPM_RC1_p_tss * Gene_Length_p_gb) / (RPM_RC1_p_gb * Gene_Length_p_tss),
    PI_RC2 = (RPM_RC2_p_tss * Gene_Length_p_gb) / (RPM_RC2_p_gb * Gene_Length_p_tss),
    PI_RC3 = (RPM_RC3_p_tss * Gene_Length_p_gb) / (RPM_RC3_p_gb * Gene_Length_p_tss),
    PI_RC4 = (RPM_RC4_p_tss * Gene_Length_p_gb) / (RPM_RC4_p_gb * Gene_Length_p_tss),
    PI_RC5 = (RPM_RC5_p_tss * Gene_Length_p_gb) / (RPM_RC5_p_gb * Gene_Length_p_tss),
    PI_RC6 = (RPM_RC6_p_tss * Gene_Length_p_gb) / (RPM_RC6_p_gb * Gene_Length_p_tss),
    PI_RC7 = (RPM_RC7_p_tss * Gene_Length_p_gb) / (RPM_RC7_p_gb * Gene_Length_p_tss),
    PI_RC8 = (RPM_RC8_p_tss * Gene_Length_p_gb) / (RPM_RC8_p_gb * Gene_Length_p_tss),
    PI_RC9 = (RPM_RC9_p_tss * Gene_Length_p_gb) / (RPM_RC9_p_gb * Gene_Length_p_tss),
    PI_RC10 = (RPM_RC10_p_tss * Gene_Length_p_gb) / (RPM_RC10_p_gb * Gene_Length_p_tss),
    PI_RC11 = (RPM_RC11_p_tss * Gene_Length_p_gb) / (RPM_RC11_p_gb * Gene_Length_p_tss)
  )
# Taking the median PI across all samples 
gb_tss_lncrna <- gb_tss_lncrna %>%
  rowwise() %>%
  mutate(
    median_PI = median(c_across(PI_RC1:PI_RC11), na.rm = FALSE)
  ) %>%
  ungroup()
gb_tss_pcg <- gb_tss_pcg %>%
  rowwise() %>%
  mutate(
    median_PI = median(c_across(PI_RC1:PI_RC11), na.rm = FALSE)
  ) %>%
  ungroup()

gb_tss_lncrna$Type_gb <- factor(
  gb_tss_lncrna$Type_gb,
  levels = c("LCRs", "SLCRs")
)

category_colors <- c("SLCRs" = "#E8893C", 
                      "LCRs" = "#4F9FD3") 

# Adding significance stars
comparisons <- list(
  c("LCRs", "SLCRs")
)

p <- ggplot(
  gb_tss_lncrna,
  aes(
    x = Type_gb,
    y = log2(median_PI),
    fill = Type_gb
  )
) +
  geom_boxplot(outlier.shape = NA, width = 0.4) +
  
  scale_fill_manual(values = category_colors) +
  
  stat_compare_means(
    comparisons = comparisons,
    method = "wilcox.test",
    label = "p.signif"
  ) +
  
  labs(
    x = "lncRNA Category",
    y = "Median Pausing Index",
    title = "Promoter Pausing Index: lncRNAs"
  ) +
  
  theme_minimal(base_size = 14) +
  
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.6),
    axis.title.x = element_text(size = 12, face = "bold"),
    axis.title.y = element_text(size = 12, face = "bold"),
    axis.text.x  = element_text(size = 10, face = "bold", angle = 45, hjust = 1),
    axis.text.y  = element_text(size = 10, face = "bold"),
    legend.position = "none"
  ) + ylim(c(-10, 20))

print(p)

#ggsave(
  #"/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/Proseq_PI_lncRNAs.svg",
  #plot = p,
  #width = 5,
  #height = 4
#)
ggsave(
  filename = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/promoter_pausing_lncrnas.png",
  plot = p,
  width = 4,
  height = 4,
  dpi = 300
)
ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/promoter_pausing_lncrnas.svg",
  p,
  width = 4,
  height = 4
)


## DENSITY GRAPH
# Remove invalid values before log2
plot_df <- gb_tss_lncrna %>%
  filter(median_PI > 0) %>%
  mutate(log2_PI = log2(median_PI))

# Calculate medians
median_df <- plot_df %>%
  group_by(Type_gb) %>%
  summarise(median_val = median(log2_PI, na.rm = TRUE))

p <- ggplot(
  plot_df,
  aes(
    x = log2_PI,
    fill = Type_gb,
    color = Type_gb
  )
) +
  geom_density(
    alpha = 0.3,
    linewidth = 1.2
  ) +
  
  geom_vline(
    data = median_df,
    aes(
      xintercept = median_val,
      color = Type_gb
    ),
    linetype = "dotted",
    linewidth = 1.2,
    show.legend = FALSE
  ) +
  
  scale_fill_manual(values = category_colors) +
  scale_color_manual(values = category_colors) +
  
  labs(
    x = "Log2 Median Pausing Index",
    y = "Density",
    title = "Promoter Pausing Index in lncRNAs"
  ) +
  
  theme_minimal(base_size = 14) +
  
  theme(
    plot.title = element_text(
      size = 14,
      face = "bold",
      hjust = 0.6
    ),
    axis.title.x = element_text(
      size = 12,
      face = "bold"
    ),
    axis.title.y = element_text(
      size = 12,
      face = "bold"
    ),
    axis.text.x = element_text(
      size = 10,
      face = "bold"
    ),
    axis.text.y = element_text(
      size = 10,
      face = "bold"
    ),
    legend.title = element_blank(),
    legend.text = element_text(
      size = 10,
      face = "bold"
    ),
    legend.position = "right"
  )

print(p)

ggsave(
  filename = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/promoter_pausing_density_lncrnas.png",
  plot = p,
  width = 8,
  height = 6,
  dpi = 300
)

ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/promoter_pausing_density_lncrnas.svg",
  p,
  width = 8,
  height = 6
)
# First, combine both datasets with a column indicating the gene type
combined_data <- bind_rows(
  gb_tss_lncrna %>%
    select(expression_category, median_PI) %>%
    mutate(gene_type = "lncRNA"),
  gb_tss_pcg %>%
    select(expression_category, median_PI) %>%
    mutate(gene_type = "PCG")
)


## Merging the SLCR_POS and SLCR_NEG into SLCR
## Merging LCR_POS and LCR_NEG into LCR

combined_data <- bind_rows(
  gb_tss_lncrna %>%
    select(expression_category, median_PI) %>%
    mutate(gene_type = "lncRNA"),
  
  gb_tss_pcg %>%
    select(expression_category, median_PI) %>%
    mutate(gene_type = "PCG")
) %>%
  mutate(
    expression_category = case_when(
      expression_category %in% c("LCR_POS", "LCR_NEG") ~ "LCRs",
      expression_category %in% c("SLCR_POS", "SLCR_NEG") ~ "SLCRs",
      TRUE ~ expression_category
    ),
    log_PI = log2(median_PI)
  ) %>%
  filter(is.finite(log_PI)) %>%
  mutate(
    expression_category = factor(
      expression_category,
      levels = c("LCRs", "SLCRs")
    )
  )
category_colors <- c(
  "SLCRs" = "#D55E00",
  "LCRs"  = "#0072B2"
)
panel_data <- bind_rows(
  
  data.frame(
    xmin = c(1.00, 2.00),
    xmax = c(1.35, 2.35),
    ymin = -Inf,
    ymax = Inf,
    region = "PCG"
  ),
  
  data.frame(
    xmin = c(0.65, 1.65),
    xmax = c(1.00, 2.00),
    ymin = -Inf,
    ymax = Inf,
    region = "lncRNA"
  )
)
## Manually adding the stat brackets
stat_df1 <- combined_data %>%
  group_by(expression_category) %>%
  wilcox_test(log_PI ~ gene_type) %>%
  adjust_pvalue(method = "bonferroni") %>%
  add_significance() %>%
  add_xy_position(x = "expression_category", dodge = 0.7)

# Manually set bracket height
stat_df1$y.position <- 15

stat_df2_lncrna <- combined_data %>%
  filter(gene_type == "lncRNA") %>%
  wilcox_test(log_PI ~ expression_category) %>%
  adjust_pvalue(method = "bonferroni") %>%
  add_significance() %>%
  mutate(
    xmin       = 0.825,
    xmax       = 1.825,
    x          = 1.325,
    y.position = 18,
    gene_type  = "lncRNA"
  )

stat_df2_pcg <- combined_data %>%
  filter(gene_type == "PCG") %>%
  wilcox_test(log_PI ~ expression_category) %>%
  adjust_pvalue(method = "bonferroni") %>%
  add_significance() %>%
  mutate(
    xmin       = 1.175,
    xmax       = 2.175,
    x          = 1.675,
    y.position = 20,
    gene_type  = "PCG"
  )
p <- ggplot(
  combined_data,
  aes(
    x = expression_category,
    y = log_PI,
    group = interaction(expression_category, gene_type)
  )
) +
  
  # Background panels
  geom_rect(
    data = panel_data,
    aes(
      xmin = xmin,
      xmax = xmax,
      ymin = ymin,
      ymax = ymax,
      fill = region
    ),
    inherit.aes = FALSE,
    alpha = 0.4
  ) +
  
  scale_fill_manual(
    values = c(
      "PCG" = "grey70",
      "lncRNA" = "white"
    ),
    name = "Gene Type",
    guide = guide_legend(
      override.aes = list(
        color = "black",
        linewidth = 1,
        alpha = 0.6
      )
    )
  ) +
  
  ggnewscale::new_scale_fill() +
  
  # Boxplots
  geom_boxplot(
    aes(
      fill = expression_category,
      group = interaction(expression_category, gene_type)
    ),
    position = position_dodge(width = 0.7),
    width = 0.6,
    outlier.shape = NA,
    alpha = 0.7,
    show.legend = FALSE
  ) +
  
  scale_fill_manual(values = category_colors) +
  
  # lncRNA vs PCG within category
  stat_pvalue_manual(
    stat_df1,
    label = "p.adj.signif",
    tip.length = 0.01,
    bracket.size = 0.4,
    size = 5,
    color = "black",
    position = position_dodge(width = 0.7)
  ) +
  
  # LCR vs SLCR in lncRNA
  stat_pvalue_manual(
    stat_df2_lncrna,
    label = "p.adj.signif",
    tip.length = 0.01,
    bracket.size = 0.4,
    size = 5,
    color = "#0072B2"
  ) +
  
  # LCR vs SLCR in PCG
  stat_pvalue_manual(
    stat_df2_pcg,
    label = "p.adj.signif",
    tip.length = 0.01,
    bracket.size = 0.4,
    size = 5,
    color = "grey40"
  ) +
  
  scale_x_discrete(
    limits = c("LCRs", "SLCRs")
  ) +
  
  labs(
    x = "Expression Category",
    y = "log2(Median Pausing Index)",
    title = "Median Promoter Pausing Index: lncRNAs and PCGs"
  ) +
  
  coord_cartesian(
    ylim = c(-10, 25)
  ) +
  
  theme_minimal(base_size = 16) +
  
  theme(
    plot.title = element_text(
      size = 20,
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
      size = 18,
      face = "bold",
      angle = 45,
      hjust = 1
    ),
    
    axis.text.y = element_text(
      size = 18,
      face = "bold"
    ),
    
    legend.position = "right",
    
    legend.title = element_text(
      size = 16,
      face = "bold"
    ),
    
    legend.text = element_text(
      size = 16,
      face = "bold"
    ),
    
    panel.grid.major = element_line(color = "white"),
    
    panel.grid.minor = element_blank(),
    
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 1
    ),
    
    axis.line = element_line(
      color = "black"
    )
  )

print(p)

ggsave(
  filename = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/promoter_pausing_density_lncrnas_pcgs.png",
  plot = p,
  width = 8,
  height = 6,
  dpi = 300
)

ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/promoter_pausing_density_lncrnas_pcgs.svg",
  p,
  width = 8,
  height = 6
)