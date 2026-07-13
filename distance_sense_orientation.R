setwd("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby")
slcr <- fread("slcr_nearest_full.csv")
lcr <- fread("lcr_nearest_full.csv")
colnames(slcr)
pcg_lncrna <- fread("pcg_lncrna_nearest.csv")

# Adding the actual distance for each 
slcr_w_dist <- slcr %>% 
  left_join(
    pcg_lncrna %>% select(ID_lncrna, ID_pcg, distance),
    by = c("ID_lncrna" = "ID_lncrna", 
           "ID_pcg" = "ID_pcg")
  )
lcr_w_dist <- lcr %>% 
  left_join(
    pcg_lncrna %>% select(ID_lncrna, ID_pcg, distance),
    by = c("ID_lncrna" = "ID_lncrna", 
           "ID_pcg" = "ID_pcg")
  )
# TSS to TSS absolute distance
slcr_w_dist <- slcr_w_dist %>% 
  mutate(tss_tss_dist = abs(start_lncrna - start_pcg))
lcr_w_dist <- lcr_w_dist %>% 
  mutate(tss_tss_dist = abs(start_lncrna - start_pcg))

slcr_w_dist <- slcr_w_dist %>% mutate(type = "SLCRs")
lcr_w_dist  <- lcr_w_dist  %>% mutate(type = "LCRs")

category_colors <- c("SLCRs" = "#E8893C", 
                     "LCRs" = "#4F9FD3") 

#category_colors <- c(
  #"SLCR_POS" = "#D55E00",  # Nature-style vermillion (warm strong)
  #"SLCR_NEG" = "#F4B183",  # soft peach (warm light)
  #"LCR_POS"  = "#0072B2",  # Nature-style deep blue (cool strong)
  #"LCR_NEG"  = "#9CCAE2"   # light sky blue (cool light)
#)
# Combine + clean
combined_df <- bind_rows(slcr_w_dist, lcr_w_dist) %>%
  filter(!is.na(distance))

library(ggplot2)
library(ggpubr)
library(dplyr)

# ensure log column exists
combined_df <- combined_df %>%
  mutate(Log_dist_1 = log10(tss_tss_dist))
combined_df$expression_category <- factor(
  combined_df$expression_category,
  levels = c("LCR_POS", "LCR_NEG",
             "SLCR_POS", "SLCR_NEG")
)

# Count number of pairs in each category
counts <- combined_df %>%
  count(type)

# Create x-axis labels with counts
label_vec <- setNames(
  paste0(counts$type,
         "\n(n = ", counts$n, ")"),
  counts$type
)
combined_df <- combined_df %>% 
  distinct(ID_lncrna, ID_pcg, .keep_all = T)
p <- ggplot(combined_df,
            aes(x = type,
                y = Log_dist_1,
                fill = type)) +
  
  geom_boxplot(outlier.shape = NA, width = 0.4) +
  
  scale_fill_manual(values = category_colors) +
  
  #scale_x_discrete(labels = label_vec) +
  
  stat_compare_means(
    comparisons = list(
      c("LCRs", "SLCRs")
    ),
    method = "wilcox.test",
    label = "p.signif"
  ) +
  
  labs(
    x = "lncRNA Category",
    y = "log10(Distance)",
    title = "TSS Distance",
    fill = "Category"
  ) +
  
  theme_minimal() +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 16
    ),
    
    axis.title.x = element_text(
      face = "bold",
      size = 14
    ),
    
    axis.title.y = element_text(
      face = "bold",
      size = 14
    ),
    
    axis.text.x = element_text(
      face = "bold",
      size = 12
    ),
    
    axis.text.y = element_text(
      face = "bold",
      size = 12
    ),
    legend.position = "none"
    ) 

print(p)

ggsave(
  filename = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/tss_distance.png",
  plot = p,
  width = 3,
  height = 4,
  dpi = 300
)
ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/tss_distance.svg",
  p,
  width = 3,
  height = 4
)


#ggsave("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/lncrna_pcg_distance_categ.svg", plot = p,
       #width = 8, height = 8, dpi = 600)

# Gene length between the two sets
slcr_w_dist <- slcr_w_dist %>% 
  mutate(gl = abs(start_lncrna - end_lncrna)) %>% 
  distinct(ID_lncrna, .keep_all = T)
lcr_w_dist <- lcr_w_dist %>% 
  mutate(gl = abs(start_lncrna - end_lncrna)) %>% 
  distinct(ID_lncrna, .keep_all = T)
combined_df <- bind_rows(slcr_w_dist, lcr_w_dist)
combined_df <- combined_df %>%
  mutate(Log_dist_1 = log10(gl))
p <- ggplot(combined_df,
            aes(x = type,
                y = Log_dist_1,
                fill = type)) +
  
  geom_boxplot(outlier.shape = NA, width = 0.4) +
  
  scale_fill_manual(values = category_colors) +
  
  #scale_x_discrete(labels = label_vec) +
  
  stat_compare_means(
    comparisons = list(
      c("LCRs", "SLCRs")
    ),
    method = "wilcox.test",
    label = "p.signif"
  ) +
  
  labs(
    x = "lncRNA Category",
    y = "log10(Distance)",
    title = "Gene Length",
    fill = "lncRNA Category"
  ) +
  
  theme_minimal() +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 16
    ),
    
    axis.title.x = element_text(
      face = "bold",
      size = 14
    ),
    
    axis.title.y = element_text(
      face = "bold",
      size = 14
    ),
    
    axis.text.x = element_text(
      face = "bold",
      size = 12
    ),
    
    axis.text.y = element_text(
      face = "bold",
      size = 12
    ),
    legend.position = "none"
  ) 

print(p)

ggsave(
  filename = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/Gene_length.png",
  plot = p,
  width = 3,
  height = 4,
  dpi = 300
)
ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/Gene_length.svg",
  p,
  width = 3,
  height = 4
)

ggsave("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/lncrna_pcg_gl.svg", plot = p,
       width = 8, height = 8, dpi = 600)

# Number of exons
setwd("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby")
gencode.v32.primary_assembly.annotation <- read.delim("~/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/gencode.v32.primary_assembly.annotation.gtf", header=FALSE, comment.char="#")
annotation <- gencode.v32.primary_assembly.annotation %>%
  filter(V3 %in% c("exon"))

## splitting the last column 
library(stringr)
library(tidyr)
annotation_split <- annotation %>% separate(V9, into = c("V10", "V11", "V12"), sep = ";")

annotation_split$V10 <- gsub(
  "gene_id",
  "",
  annotation_split$V10
)
annotation_split$V10 <- sub("\\..*", "", annotation_split$V10)
annotation_split$V10 <- trimws(annotation_split$V10)
# importing the SLCR and LCR files
library(data.table)
slcr <- fread("slcr_nearest_full.csv")
lcr <- fread("lcr_nearest_full.csv")
length(intersect(slcr$ID_lncrna, annotation_split$V10))
length(intersect(lcr$ID_lncrna, annotation_split$V10))

slcr_annot <- annotation_split %>% 
  filter(annotation_split$V10 %in% slcr$ID_lncrna)
lcr_annot <- annotation_split %>% 
  filter(annotation_split$V10 %in% lcr$ID_lncrna)
# Calculating the number of exons per lncRNA
slcr_exon <- slcr_annot %>% group_by(V10) %>% count("exon")
lcr_exon <- lcr_annot %>% group_by(V10) %>% count("exon")

# Distribution graph
slcr_exon <- slcr_exon %>% mutate(type = "SLCRs")
lcr_exon  <- lcr_exon  %>% mutate(type = "LCRs")

category_colors <- c("SLCRs" = "#E8893C", 
                     "LCRs" = "#4F9FD3") 
combined_df <- bind_rows(slcr_exon, lcr_exon)
combined_df <- combined_df %>% mutate(Log_exon_num = log10(n))
p <- ggplot(combined_df,
            aes(x = type,
                y = Log_exon_num,
                fill = type)) +
  geom_boxplot(width = 0.4,outlier.shape = NA) +
  
  scale_fill_manual(values = category_colors) +
  
  #scale_x_discrete(labels = label_vec) +
  
  stat_compare_means(
    comparisons = list(
      c("LCRs", "SLCRs")
    ),
    method = "wilcox.test",
    label = "p.signif"
  ) +
  
  labs(
    x = "lncRNA Category",
    y = "log10(Number of Exons)",
    title = "Exon Count/lncRNA",
    fill = "Category"
  ) +
  
  theme_minimal() +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 16
    ),
    
    axis.title.x = element_text(
      face = "bold",
      size = 14
    ),
    
    axis.title.y = element_text(
      face = "bold",
      size = 14
    ),
    
    axis.text.x = element_text(
      face = "bold",
      size = 12
    ),
    
    axis.text.y = element_text(
      face = "bold",
      size = 12
    ),
    legend.position = "none"
  ) 

print(p)

ggsave(
  filename = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/Exon_Count.png",
  plot = p,
  width = 3,
  height = 4,
  dpi = 300
)
ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/Exon_Count.svg",
  p,
  width = 3,
  height = 4
)
ggsave("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/lncrna_pcg_num_exon.svg", plot = p,
       width = 8, height = 8, dpi = 600)

## Average exon length
# Exon length
slcr_annot$exon_length <- slcr_annot$V5 - slcr_annot$V4 + 1
lcr_annot$exon_length  <- lcr_annot$V5 - lcr_annot$V4 + 1

# Average exon length per lncRNA
slcr_avg_exon <- slcr_annot %>%
  group_by(V10) %>%
  summarise(avg_exon_length = mean(exon_length)) %>%
  mutate(type = "SLCRs")

lcr_avg_exon <- lcr_annot %>%
  group_by(V10) %>%
  summarise(avg_exon_length = mean(exon_length)) %>%
  mutate(type = "LCRs")

# Combine
combined_exon <- bind_rows(slcr_avg_exon, lcr_avg_exon)
combined_exon <- combined_exon %>% mutate(Log_el = log10(avg_exon_length))
p <- ggplot(combined_exon,
            aes(x = type,
                y = Log_el,
                fill = type)) +
  geom_boxplot(width = 0.4,outlier.shape = NA) +
  
  scale_fill_manual(values = category_colors) +
  
  #scale_x_discrete(labels = label_vec) +
  
  stat_compare_means(
    comparisons = list(
      c("LCRs", "SLCRs")
    ),
    method = "wilcox.test",
    label = "p.signif"
  ) +
  
  labs(
    x = "lncRNA Category",
    y = "log10(Number of Exons)",
    title = "Average Exon Length",
    fill = "Category"
  ) +
  
  theme_minimal() +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.6,
      size = 16
    ),
    
    axis.title.x = element_text(
      face = "bold",
      size = 14
    ),
    
    axis.title.y = element_text(
      face = "bold",
      size = 14
    ),
    
    axis.text.x = element_text(
      face = "bold",
      size = 12
    ),
    
    axis.text.y = element_text(
      face = "bold",
      size = 12
    ),
    legend.position = "none"
  ) 

print(p)

ggsave(
  filename = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/Exon_length.png",
  plot = p,
  width = 3,
  height = 4,
  dpi = 300
)
ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/Exon_length.svg",
  p,
  width = 3,
  height = 4
)

## Median PRO-seq expression
setwd("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/proseq/data_to_use")

# GB reads (Strand aware --> TSS + 500)
slcr <- fread("slcr_gb_nearest_proseq_rpm.csv")
lcr <- fread("lcr_gb_nearest_proseq_rpm.csv")
slcr <- slcr %>% distinct(ID_lncrna, .keep_all = T)
lcr <- lcr %>% distinct(ID_lncrna, .keep_all = T)

slcr <- slcr %>%
  mutate(
    mean_exp = rowMeans(
      select(., starts_with("RPM_RC") & ends_with("_l")),
      na.rm = TRUE
    )
  )
lcr <- lcr %>%
  mutate(
    mean_exp = rowMeans(
      select(., starts_with("RPM_RC") & ends_with("_l")),
      na.rm = TRUE
    )
  )
slcr <- slcr %>% mutate(type = "SLCRs")
lcr <- lcr %>% mutate(type = "LCRs")
combined <- bind_rows(slcr, lcr)
category_colors <- c("SLCRs" = "#E8893C", 
                     "LCRs" = "#4F9FD3") 
p <- ggplot(combined,
            aes(x = type,
                y = mean_exp,
                fill = type)) +
  geom_boxplot(width = 0.6,outlier.shape = NA) +
  
  scale_fill_manual(values = category_colors) +
  
  #scale_x_discrete(labels = label_vec) +
  
  stat_compare_means(
    comparisons = list(c("LCRs", "SLCRs")),
    method = "wilcox.test",
    label = "p.signif",
    label.y = 1800
  ) +
  stat_summary(
    fun = median,
    geom = "text",
    aes(label = sprintf("%.1f", after_stat(y))),
    vjust = -0.5,
    size = 4,
    fontface = "bold"
  ) +
  
  labs(
    x = "lncRNA Category",
    y = "Mean Expression",
    title = "Mean Nascent Expression",
    fill = "Category"
  ) +
  
  theme_minimal() +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.6,
      size = 16
    ),
    
    axis.title.x = element_text(
      face = "bold",
      size = 14
    ),
    
    axis.title.y = element_text(
      face = "bold",
      size = 14
    ),
    
    axis.text.x = element_text(
      face = "bold",
      size = 12
    ),
    
    axis.text.y = element_text(
      face = "bold",
      size = 12
    ),
    legend.position = "none"
  )  +
  
  coord_cartesian(ylim = c(0, 3000))

print(p)

ggsave(
  filename = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/mean_nascent_expression.png",
  plot = p,
  width = 4,
  height = 4,
  dpi = 300
)
ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/mean_nascent_expression.svg",
  p,
  width = 4,
  height = 4
)

# Pairwise differences
# Are they on the same strand on different strand?
# Fraction of antisense and sense pairs in SLCRs and LCR
setwd("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby")
slcr <- fread("slcr_nearest_full.csv")
lcr <- fread("lcr_nearest_full.csv")
colnames(slcr)
pcg_lncrna <- fread("pcg_lncrna_nearest.csv")
slcr_w_std <- slcr %>% 
  left_join(
    pcg_lncrna %>% 
      select(ID_lncrna, ID_pcg, strand_lncrna, strand_pcg) %>% 
      distinct(),
    by = c("ID_lncrna", "ID_pcg")
  )

lcr_w_std <- lcr %>% 
  left_join(
    pcg_lncrna %>% 
      select(ID_lncrna, ID_pcg, strand_lncrna, strand_pcg) %>% 
      distinct(),
    by = c("ID_lncrna", "ID_pcg")
  )

s_as_fn <- function(df){
  df %>%
    mutate(
      sense_type = case_when(
        strand_lncrna == strand_pcg ~ "Sense",
        strand_lncrna != strand_pcg ~ "Antisense"
      )
    )
}
slcr_w_std <- s_as_fn(slcr_w_std) %>% mutate(type = "SLCRs")
lcr_w_std  <- s_as_fn(lcr_w_std)  %>% mutate(type = "LCRs")

combined_std <- bind_rows(slcr_w_std, lcr_w_std)


# odds ratio

combined_std <- combined_std %>%
  mutate(
    sense_binary = ifelse(sense_type == "Sense", 1, 0),
    type = factor(type, levels = c("LCRs", "SLCRs"))
  )
tab <- table(combined_std$type, combined_std$sense_type)

# chisqaure test
chi_res <- chisq.test(tab)
pval <- chi_res$p.value
pval
label <- paste0("Chi-square p = ", signif(pval, 3))
model <- glm(sense_binary ~ type, data = combined_std, family = binomial)

summary(model)

fraction_df <- combined_std %>%
  group_by(type, sense_type) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(type) %>%
  mutate(
    fraction = n / sum(n),
    se = sqrt((fraction * (1 - fraction)) / sum(n)),
    lower = fraction - 1.96 * se,
    upper = fraction + 1.96 * se
  )
fraction_df_plot <- fraction_df %>%
  group_by(sense_type) %>%
  arrange(fraction, .by_group = TRUE) %>%
  ungroup() %>%
  mutate(
    x = c(0.92, 1.08, 1.92, 2.08)  # slight horizontal offset
  )
p <- ggplot() +
  geom_col(
    data = fraction_df_plot,
    aes(x = x, y = fraction, fill = type),
    width = 0.45,
    color = "black"
  ) +
  geom_errorbar(
    data = fraction_df_plot,
    aes(
      x = x,
      ymin = lower,
      ymax = upper
    ),
    width = 0.06,
    linewidth = 0.5
  )  +
  scale_x_continuous(
    breaks = c(1, 2),
    labels = c("Antisense", "Sense")
  ) +
  scale_fill_manual(values = category_colors) +
  labs(
    x = "Strand Category",
    y = "Fraction of Pairs",
    fill = "lncRNA Category",
    title = "Strand-wise Fractions"
  ) +
  coord_cartesian(ylim = c(0, 1.1)) +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  )

p1 <- p +
  annotate(
    "text",
    x = 1.5,
    y = 1.05,
    label = label,
    fontface = "bold",
    size = 4
  )

print(p1)
ggsave(
  filename = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/strand_barplot.png",
  plot = p1,
  width = 6,
  height = 5,
  dpi = 300
)
ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/strand_barplot.svg",
  p1,
  width = 6,
  height = 5
)

# Overlap vs Non-Overlap
slcr <- fread("slcr_nearest_full.csv")
lcr <- fread("lcr_nearest_full.csv")
colnames(slcr)
pcg_lncrna <- fread("pcg_lncrna_nearest.csv")

# Adding the actual distance for each 
slcr_w_dist <- slcr %>% 
  left_join(
    pcg_lncrna %>% select(ID_lncrna, ID_pcg, distance),
    by = c("ID_lncrna" = "ID_lncrna", 
           "ID_pcg" = "ID_pcg")
  ) %>% distinct(ID_lncrna, ID_pcg, .keep_all = T)
lcr_w_dist <- lcr %>% 
  left_join(
    pcg_lncrna %>% select(ID_lncrna, ID_pcg, distance),
    by = c("ID_lncrna" = "ID_lncrna", 
           "ID_pcg" = "ID_pcg") 
  ) %>% distinct(ID_lncrna, ID_pcg, .keep_all = T)
slcr_w_dist <- slcr_w_dist %>% mutate(type = "SLCRs")
lcr_w_dist <- lcr_w_dist %>% mutate(type = "LCRs")

combined <- bind_rows(slcr_w_dist, lcr_w_dist)
overlap <- function(df){
  df %>%
    mutate(
      Overlap_Type = case_when(
        distance == 0 ~ "Overlap",
        distance != 0 ~ "Non-Overlap"
      )
    )
}
combined <- overlap(combined)

combined$Overlap_Type <- ifelse(
  combined$distance == 0,
  "Overlap",
  "Non-Overlap"
)

combined$Overlap_Type <- factor(
  combined$Overlap_Type,
  levels = c("Overlap", "Non-Overlap")
)

combined$type <- factor(
  combined$type,
  levels = c("LCRs", "SLCRs")
)
combined <- combined %>%
  mutate(
    overlap_binary = ifelse(Overlap_Type == "Overlap", 1, 0)
  )
tab <- table(combined$type, combined$Overlap_Type)

# chisqaure test
chi_res <- chisq.test(tab)
pval <- chi_res$p.value
pval
label <- paste0("Chi-square p = ", signif(pval, 3))
model <- glm(
  overlap_binary ~ type,
  data = combined,
  family = binomial
)

summary(model)


fraction_df <- combined %>%
  group_by(type, Overlap_Type) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(type) %>%
  mutate(
    fraction = n / sum(n),
    se = sqrt((fraction * (1 - fraction)) / sum(n)),
    lower = pmax(0, fraction - 1.96 * se),
    upper = pmin(1, fraction + 1.96 * se)
  )

category_colors <- c(
  "SLCRs" = "#E8893C",
  "LCRs"  = "#4F9FD3"
)

p <- ggplot(
  fraction_df,
  aes(
    x = Overlap_Type,
    y = fraction,
    fill = type
  )
) +
  geom_col(
    position = position_dodge(width = 0.4),
    width = 0.6,
    color = "black"
  ) +
  geom_errorbar(
    aes(ymin = lower, ymax = upper),
    position = position_dodge(width = 0.4),
    width = 0.2
  ) +
  scale_fill_manual(values = category_colors) +
  labs(
    x = "Distance Category",
    y = "Fraction of Pairs",
    fill = "lncRNA Category",
    title = "Overlap Status"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  ) +
  coord_cartesian(ylim = c(0, 1))
p1 <- p +
  annotate(
    "text",
    x = 1.5,
    y = 0.9,
    label = label,
    fontface = "bold",
    size = 4
  )
print(p1)
ggsave(
  filename = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/overlap_barplot.png",
  plot = p1,
  width = 6,
  height = 5,
  dpi = 300
)
ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/overlap_barplot.svg",
  p1,
  width = 6,
  height = 5
)

# Gene Orientation plot
setwd("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby")
slcr <- fread("slcr_nearest_full.csv")
lcr <- fread("lcr_nearest_full.csv")

cisnats <- fread("./mechanisms/cisnats_input.csv")

# Upstream and Downstream 
lcr_up <- lcr %>% 
  filter(
    (strand_lncrna == strand_pcg) &
      (chr_lncrna == chr_pcg) &
      ((start_lncrna < start_pcg & end_lncrna < start_pcg) | #non-overlapping 
         (start_pcg >= start_lncrna & start_pcg < end_lncrna) | #overlapping start site
         (start_pcg > start_lncrna & end_pcg < end_lncrna)) #embedded pcg 
  )

lcr_down <- lcr %>% 
  filter(
    (strand_lncrna == strand_pcg) &
      (chr_lncrna == chr_pcg) &
      ((start_lncrna > start_pcg & end_pcg < start_lncrna) |#non-overlapping 
         (start_lncrna>=start_pcg & start_lncrna<end_pcg) |#overlapping end site
         (start_lncrna > start_pcg & end_lncrna < end_pcg))#embedded lncrna
  ) 
slcr_up <- slcr %>% 
  filter(
    (strand_lncrna == strand_pcg) &
      (chr_lncrna == chr_pcg) &
      ((start_lncrna < start_pcg & end_lncrna < start_pcg) | #non-overlapping 
         (start_pcg >= start_lncrna & start_pcg < end_lncrna) | #overlapping start site
         (start_pcg > start_lncrna & end_pcg < end_lncrna)) #embedded pcg 
  )

slcr_down <- slcr %>% 
  filter(
    (strand_lncrna == strand_pcg) &
      (chr_lncrna == chr_pcg) &
      ((start_lncrna > start_pcg & end_pcg < start_lncrna) |#non-overlapping 
         (start_lncrna>=start_pcg & start_lncrna<end_pcg) |#overlapping end site
         (start_lncrna > start_pcg & end_lncrna < end_pcg))#embedded lncrna
  ) 
overlap_path <- "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/mechanisms/cisnats_nearest_OVERLAP/ccivr_output_mode1"
non_overlap_path <- "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/mechanisms/cisnats_nearest_NONOVERLAP/ccivr_output_mode2_(-1000000,+10000000)"

overlap_path <- file.path(overlap_path, "Table.csv")
non_overlap_path <- file.path(non_overlap_path, "Table.csv")

cisnats_overlap <- fread(overlap_path)
cisnats_nonoverlap <- fread(non_overlap_path)

#cisnats_nonoverlap %>% group_by(Type) %>% summarize()
cisnats_nonoverlap <- cisnats_nonoverlap %>% select("id", "_id", "Type")
cisnats_lcrs <- merge(
  lcr,
  cisnats_nonoverlap,
  by.x = c("ID_lncrna", "ID_pcg"),
  by.y = c("id", "_id"),  # Matching lcr columns to cisnats columns
  all.x = TRUE  # Keep all rows from lcr
)

cisnats_slcrs <- merge(
  slcr,
  cisnats_nonoverlap,
  by.x = c("ID_lncrna", "ID_pcg"),
  by.y = c("id", "_id"),  # Matching lcr columns to cisnats columns
  all.x = TRUE  # Keep all rows from lcr
) 
# Removing the rows with same strand (they wont be cisnats)
cisnats_lcrs <- cisnats_lcrs %>% filter(strand_lncrna != strand_pcg)
cisnats_lcrs %>% group_by(Type) %>% summarise()
cisnats_slcrs <- cisnats_slcrs %>% filter(strand_lncrna != strand_pcg)

# Merged cisnats done 
lcr_down$Type <- c("Downstream")
lcr_up$Type <- c("Upstream")
slcr_down$Type <- c("Downstream")
slcr_up$Type <- c("Upstream")

cisnats_lcrs <- rbind(cisnats_lcrs, lcr_up, lcr_down)
cisnats_slcrs <- rbind(cisnats_slcrs, slcr_up, slcr_down)
cisnats_lcrs$identity <- c("LCRs")
cisnats_slcrs$identity <- c("SLCRs")

cisnats_lcrs <- cisnats_lcrs %>% 
  mutate(
    group = case_when(
      Type == "FO" | Type == "EB" ~ "Full_Overlap_AS",
      Type == "TT" | Type == "nTT" | Type == "fTT" ~ "Convergent",
      Type == "HH" | Type == "nHH" | Type == "fHH" ~ "Divergent",
      Type == "Downstream" ~ "Downstream",
      Type == "Upstream" ~ "Upstream"
    )
  )
cisnats_slcrs <- cisnats_slcrs %>% 
  mutate(
    group = case_when(
      Type == "FO" | Type == "EB" ~ "Full_Overlap_AS",
      Type == "TT" | Type == "nTT" | Type == "fTT" ~ "Convergent",
      Type == "HH" | Type == "nHH" | Type == "fHH" ~ "Divergent",
      Type == "Downstream" ~ "Downstream",
      Type == "Upstream" ~ "Upstream"
    )
  )
cisnats_lcrs <- cisnats_lcrs %>% distinct(ID_lncrna, ID_pcg, .keep_all = T)
cisnats_slcrs <- cisnats_slcrs %>% distinct(ID_lncrna, ID_pcg, .keep_all = T)

fwrite(cisnats_lcrs, "./mechanisms/lcr_orientations.csv")
fwrite(cisnats_slcrs, "./mechanisms/slcr_orientations.csv")


groups <- rbind(cisnats_lcrs, cisnats_slcrs)
plot_data <- groups %>%
  group_by(identity, group) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(identity) %>%
  mutate(
    total_in_identity = sum(count),
    fraction = count / total_in_identity,
    percent = fraction * 100,
    label = paste0(count, "\n(", round(percent, 1), "%)")
  ) %>%
  ungroup() %>%
  # Ensure proper ordering of groups
  mutate(
    group = factor(group, levels = c("Full_Overlap_AS", "Convergent", "Divergent", 
                                     "Downstream", "Upstream")),
    identity = factor(identity, levels = c("LCRs", "SLCRs"))
  )

library(dplyr)
library(ggplot2)
library(scales)

plot_data <- groups %>%
  group_by(identity, group) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(identity) %>%
  mutate(
    fraction = count / sum(count)
  )

plot_data$group <- factor(
  plot_data$group,
  levels = c(
    "Full_Overlap_AS",
    "Convergent",
    "Divergent",
    "Downstream",
    "Upstream"
  )
)

category_colors <- c(
  "LCRs"  = "#4F9FD3",
  "SLCRs" = "#E8893C"
)

p <- ggplot(
  plot_data,
  aes(
    x = group,
    y = fraction,
    fill = identity
  )
) +
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.7,
    colour = "black",
    linewidth = 0.6
  ) +
  
  scale_fill_manual(values = category_colors) +
  
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0.02))
  ) +
  
  labs(
    title = "Fraction of Pairs by Group Type",
    x = "Group Type",
    y = "Fraction within lncRNA type",
    fill = "lncRNA Category"
  ) +
  
  theme_minimal(base_size = 14) +
  
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 18
    ),
    
    axis.title.x = element_text(
      face = "bold",
      size = 16
    ),
    
    axis.title.y = element_text(
      face = "bold",
      size = 16
    ),
    
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      face = "bold",
      size = 12
    ),
    
    axis.text.y = element_text(
      face = "bold",
      size = 12
    ),
    
    legend.title = element_text(
      face = "bold",
      size = 14
    ),
    
    legend.text = element_text(size = 12),
    
    panel.grid.major.x = element_blank()
  )

print(p)
ggsave(
  filename = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/orientation_barplot.png",
  plot = p,
  width = 8,
  height = 6,
  dpi = 300
)
ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/orientation_barplot.svg",
  p,
  width = 8,
  height = 6
)

group_levels <- c("Convergent", "Divergent", "Full_Overlap_AS", "Downstream", "Upstream")

plot_data$group <- factor(plot_data$group, levels = group_levels)
test_df <- groups %>%
  group_by(group) %>%
  summarise(
    tab = list(table(identity)),
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(
    test = list(chisq.test(tab)),
    p_value = test$p.value,
    p_label = case_when(
      p_value < 0.001 ~ "***",
      p_value < 0.01  ~ "**",
      p_value < 0.05  ~ "*",
      TRUE ~ "ns"
    )
  ) %>%
  ungroup() %>%
  mutate(
    group = factor(group, levels = group_levels),
    x_pos = as.numeric(group)
  )
y_pos_df <- plot_data %>%
  group_by(group) %>%
  summarise(y_max = max(fraction * 100), .groups = "drop")

test_df <- test_df %>%
  left_join(y_pos_df, by = "group") %>%
  mutate(y_pos = pmin(y_max + 5, 98))  # keep inside plot area
# LINE PLOT 
library(ggplot2)
library(scales)

p <- ggplot(
  plot_data,
  aes(
    x = as.numeric(group),
    y = fraction * 100,
    color = identity,
    group = identity
  )
) +
  
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  
  # grey dotted separators
  geom_vline(
    xintercept = seq(1.5, length(group_levels) - 0.5, by = 1),
    linetype = "dotted",
    color = "grey70",
    linewidth = 0.8
  ) +
  
  # FIXED significance stars (correct alignment)
  geom_text(
    data = test_df,
    aes(
      x = x_pos,
      y = y_pos,
      label = p_label
    ),
    inherit.aes = FALSE,
    size = 6,
    fontface = "bold"
  ) +
  
  scale_color_manual(values = category_colors) +
  
  scale_y_continuous(
    limits = c(0, 75),
    labels = function(x) paste0(x, "%"),
    expand = expansion(mult = c(0, 0.02))
  ) +
  
  scale_x_continuous(
    breaks = 1:length(group_levels),
    labels = group_levels
  ) +
  
  labs(
    title = "SLCR vs LCR Proportions Across Orientation Groups",
    x = "Orientation Group",
    y = "Fraction (%)",
    color = "lncRNA Category"
  ) +
  theme_minimal(base_size = 14) +
  
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 18
    ),
    
    axis.title.x = element_text(
      face = "bold",
      size = 16
    ),
    
    axis.title.y = element_text(
      face = "bold",
      size = 16
    ),
    
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      face = "bold",
      size = 12
    ),
    
    axis.text.y = element_text(
      face = "bold",
      size = 12
    ),
    
    legend.title = element_text(
      face = "bold",
      size = 14
    ),
    
    legend.text = element_text(size = 12),
    
    panel.grid.major.x = element_blank()
  )

print(p)

ggsave(
  filename = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/orientation_lineplot.png",
  plot = p,
  width = 8,
  height = 6,
  dpi = 300
)

ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/orientation_lineplot.svg",
  p,
  width = 8,
  height = 6
)

category_colors <- c(
  "SLCRs" = "#E8893C",
  "LCRs"  = "#4F9FD3"
)

# Prepare SLCR
slcr_chr <- slcr %>%
  distinct(ID_lncrna, .keep_all = TRUE) %>%
  transmute(
    Chromosome = chr_lncrna,
    Category = "SLCRs"
  )

# Prepare LCR
lcr_chr <- lcr %>%
  distinct(ID_lncrna, .keep_all = TRUE) %>%
  transmute(
    Chromosome = chr_lncrna,
    Category = "LCRs"
  )

plot_df <- bind_rows(slcr_chr, lcr_chr)

# Clean chromosome ordering
chr_levels <- c(paste0("chr", 1:22), "chrX", "chrY", "chrM")
plot_df$Chromosome <- factor(plot_df$Chromosome, levels = chr_levels)

# Fraction plot (within-group normalization)
p <- ggplot(plot_df,
            aes(x = Chromosome, fill = Category)) +
  geom_bar(
    aes(y = after_stat(count / sum(count))),
    position = position_dodge(width = 0.8),
    width = 0.75,
    colour = "black",
    linewidth = 0.3
  ) +
  scale_fill_manual(values = category_colors) +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(
    x = "Chromosome",
    y = "Fraction within group",
    fill = NULL
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "top"
  )

ggsave(
  filename = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/chr_dist.png",
  plot = p,
  width = 10,
  height = 6,
  dpi = 300
)
ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/chr_dist.svg",
  p,
  width = 10,
  height = 6
)

# Clustering on a chromosome
library(GenomicRanges)
library(dplyr)
library(spatstat.geom)
library(purrr)
library(spatstat.explore)

# Preparing the midpoint 
slcr_gr <- GRanges(
  seqnames = slcr$chr_lncrna,
  ranges = IRanges(
    start = floor((slcr$start_lncrna + slcr$end_lncrna)/2),
    end   = floor((slcr$start_lncrna + slcr$end_lncrna)/2)
  )
)

lcr_gr <- GRanges(
  seqnames = lcr$chr_lncrna,
  ranges = IRanges(
    start = floor((lcr$start_lncrna + lcr$end_lncrna)/2),
    end   = floor((lcr$start_lncrna + lcr$end_lncrna)/2)
  )
)

slcr_gr <- unique(slcr_gr)
lcr_gr  <- unique(lcr_gr)

# Converting chromosome into a point pattern
# Each chromosome is treated independently

library(dplyr)

spacing_df <- bind_rows(
  slcr %>% mutate(group = "SLCRs"),
  lcr %>% mutate(group = "LCRs")
) %>%
  group_by(group, chr_lncrna) %>%
  arrange(start_lncrna, .by_group = TRUE) %>%
  mutate(spacing = lead(start_lncrna) - start_lncrna) %>%
  ungroup() %>%
  filter(!is.na(spacing) & spacing > 0)

# Chromosome aware spacing 
spacing_df <- spacing_df %>%
  group_by(chr_lncrna) %>%
  mutate(norm_spacing = spacing / max(spacing)) %>%
  ungroup()
ggplot(spacing_df, aes(x = group, y = norm_spacing, fill = group)) +
  geom_boxplot(outlier.shape = NA) +
  scale_fill_manual(values = c("SLCRs"="#E8893C", "LCRs"="#4F9FD3")) +
  stat_compare_means(method = "wilcox.test", label = "p.signif") +
  theme_classic() +
  labs(
    y = "Normalized inter-gene spacing",
    x = NULL
  ) + ylim(0, 0.5)
