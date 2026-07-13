# Rerunning all scripts with bedtools nearest function pairs
library(dplyr)
library(data.table)
library(ggplot2)

setwd("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby")
system(paste("bedtools closest -a pcg_gencode.bed -b lncrna_gencode.bed -d> pcg_lncrna_nearest.bed"))
lp_nearest <- fread("pcg_lncrna_nearest.bed")
lp_nearest <- fread("pcg_lncrna_nearest.csv")
colnames(lp_nearest) <- c("chr_pcg", "start_pcg", "end_pcg", "strand_pcg", "ID_pcg", "chr_lncrna", "start_lncrna", "end_lncrna", "strand_lncrna", "ID_lncrna", "distance", "Log_dist")
lp_nearest <- lp_nearest %>% select("chr_lncrna", "start_lncrna", "end_lncrna", "strand_lncrna", "ID_lncrna","chr_pcg", "start_pcg", "end_pcg", "strand_pcg", "ID_pcg", "distance", "Log_dist")
lp_nearest <- lp_nearest %>% mutate(Log_dist = log10(distance))
fwrite(lp_nearest, "pcg_lncrna_nearest.csv")

# Plotting a density graph for lp_nearest pairs distance 

p <- ggplot(lp_nearest, aes(x = Log_dist)) +
  geom_density(fill = "gray", alpha = 0.5) +
  labs(
    x = "Log10 Distance",
    y = "Density",
    title = "Density Distribution of Pairwise Distances"
  ) +
  theme_minimal()+
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    axis.title.x = element_text(size = 12, face = "bold"),
    axis.title.y = element_text(size = 12, face = "bold"),
    axis.text.x  = element_text(size = 10, face = "bold", hjust = 1),
    axis.text.y  = element_text(size = 10, face = "bold"),
    legend.position = "none"
  ) 

ggsave(
  filename = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/lncrna_pcg_nearest_dist_density.png",
  plot = p,
  width = 6,
  height = 4,
  dpi = 300
)
ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/lncrna_pcg_nearest_dist_density.svg",
  p,
  width = 4,
  height = 4
)
print(p)

# Plotting for lcrs and slcrs distance distribution
setwd("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby")
slcr <- fread("slcr_nearest_full.csv")
lcr <- fread("lcr_nearest_full.csv")
lp_nearest <- bind_rows(slcr, lcr)
p <- ggplot(lp_nearest, aes(x = Log_dist)) +
  geom_density(fill = "gray", alpha = 0.5) +
  labs(
    x = "Log10 Distance",
    y = "Density",
    title = "Density Distribution of Pairwise Distances (Significant)"
  ) +
  theme_minimal()+
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    axis.title.x = element_text(size = 12, face = "bold"),
    axis.title.y = element_text(size = 12, face = "bold"),
    axis.text.x  = element_text(size = 10, face = "bold", hjust = 1),
    axis.text.y  = element_text(size = 10, face = "bold"),
    legend.position = "none"
  ) 

ggsave(
  filename = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/lncrna_pcg_nearest_dist_density_sig_only.png",
  plot = p,
  width = 6,
  height = 4,
  dpi = 300
)
ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/lncrna_pcg_nearest_dist_density_sig_only.svg",
  p,
  width = 4,
  height = 4
)
print(p)
# fwrite(lp_nearest, "pcg_lncrna_nearest.csv")

# Running the scATAC functions to get MI first 
source("/home/dell/Desktop/Kirthana/post-thesis/Scripts/scATAC_MACS2_Annotate.R")
lncrna_pcg_distance_dir <- "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby"
lncrna_pcg_filename <- "pcg_lncrna_nearest.csv"
output_lncrna_file <- "lncrna_peaks_genes_annotation.csv"
output_pcg_file <- "pcg_peaks_genes_annotation.csv"
generate_peaks(lncrna_pcg_distance_dir, lncrna_pcg_filename, output_lncrna_file, output_pcg_file)

# Getting ATAC peak counts - to be run on server (scATAC_peak_to_counts.R)
source("/home/msc/Kirthana_2024/post-thesis/Functions/scATAC_peaks_to_counts_stringent_bed.R")
atac_counts_dir <- "/home/msc/Kirthana_2024/post-thesis/epi_multiome_10x_data/pbmc_10k_cells/processed_data/"
atac_counts_filename <- "scATAC_peak_counts_multiome_pbmc.csv"
#lncrna_pcg_dir <- "/home/msc/Kirthana_2024/post-thesis/epi_multiome_results/lncrna_pcg_closeby"
lncrna_pcg_dir <- "./"
lncrna_pcg_filename <- "pcg_lncrna_nearest.csv"
lncrna_peaks_genes_file <- "lncrna_peaks_genes_annotation.csv"
pcg_peaks_genes_file <- "pcg_peaks_genes_annotation.csv"
output_peaks_counts_file <- "lncrna_pcg_nearest_peaks_counts.csv"
distance_peaks_to_counts(atac_counts_dir, atac_counts_filename,
                         lncrna_pcg_dir, lncrna_pcg_filename,lncrna_peaks_genes_file, pcg_peaks_genes_file,
                         output_peaks_counts_file)
# Now performing MI calculation and permutations for p-value
source("/home/msc/Kirthana_2024/post-thesis/Functions/scATAC_mi_calc.R")
peak_counts_dir <-"/home/msc/Kirthana_2024/post-thesis/epi_multiome_results/lncrna_pcg_closeby"
peak_counts_dir <-"./"

peak_counts_filename <- "lncrna_pcg_nearest_peaks_counts.csv"
mi_output <- "lncrna_pcg_nearest_peaks_mi.csv"
mi_calculation(peak_counts_dir,peak_counts_filename,mi_output, workers = 20, n_perms=100)

# Taking only significant MI pairs
mi_file <- fread("lncrna_pcg_nearest_peaks_mi.csv")
mi_file_filt <- mi_file %>% filter(pval < 0.05)
fwrite(mi_file_filt, "lncrna_pcg_nearest_peaks_mi_sig.csv")

# Now moving on to dividing them into SLCRs and LCRs using scGEX disc values
# setwd("/home/msc/Kirthana_2024/post-thesis/epi_multiome_results/lncrna_pcg_closeby")
scgex <- fread("scrnaseq_gex_disc_pbmc_10k_scgenexpress_maj.csv")
lp <- fread("lncrna_pcg_nearest_peaks_mi_sig.csv")

lp <- lp %>%
  inner_join(scgex, by = c("ID_lncrna" = "gene")) %>%
  rename(exp_lncrna = majority_value) %>%
  inner_join(scgex, by = c("ID_pcg" = "gene")) %>%
  rename(exp_pcg = majority_value)

#categorizing expression
categorize_expression <- function(df) {
  df %>%
    mutate(expression_category = case_when(
      exp_lncrna != "absent" & exp_pcg != "absent" ~ "LCR_POS",
      exp_lncrna != "absent" & exp_pcg == "absent" ~ "LCR_NEG", 
      exp_lncrna == "absent" & exp_pcg != "absent" ~ "SLCR_POS",
      exp_lncrna == "absent" & exp_pcg == "absent" ~ "SLCR_NEG",
      TRUE ~ "Unknown"
    ))
}
lp <- categorize_expression(lp)
fwrite(lp, "lncrna_pcg_nearest_peaks_mi_sig_scgex.csv")

# PLOTTING 
# This part onwards will be on system only
setwd("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby")
lp <- fread("lncrna_pcg_nearest_peaks_mi_sig_scgex.csv")
category_colors <- c(
  "SLCR_POS" = "#D55E00",  # Nature-style vermillion (warm strong)
  "SLCR_NEG" = "#F4B183",  # soft peach (warm light)
  
  "LCR_POS"  = "#0072B2",  # Nature-style deep blue (cool strong)
  "LCR_NEG"  = "#9CCAE2"   # light sky blue (cool light)
)
category_counts <- lp %>%
  count(expression_category, name = "count")

# Define the desired order
desired_order <- c("LCR Positive", "LCR Negative", "SLCR Positive", "SLCR Negative")

# Reorder the factor levels
category_counts <- category_counts %>%
  mutate(expression_category = factor(expression_category, levels = desired_order)) %>%
  arrange(expression_category)

# Barplot of number of pairs in each expression category
p <- ggplot(category_counts, aes(x = expression_category, y = count, fill = expression_category)) +
  geom_bar(stat = "identity", color = "black", linewidth = 0.6) +
  scale_fill_manual(values = category_colors) +
  geom_text(aes(label = count), 
            vjust = -0.5, 
            size = 5, 
            fontface = "bold") +
  labs(
    title = "Barplot: lncRNA-PCG Pairs by Expression Category",
    x = "Expression Category",
    y = "Number of Pairs"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    axis.title.x = element_text(size = 12, face = "bold"),
    axis.title.y = element_text(size = 12, face = "bold"),
    axis.text.x  = element_text(size = 10, face = "bold", angle = 45, hjust = 1),
    axis.text.y  = element_text(size = 10, face = "bold"),
    legend.position = "none"
  ) +
  ylim(c(0, 5500))

ggsave("./remade_plots/nearest_pbmcs_scgex_pair_counts_barplot.svg", plot = p, width = 7, height = 4, dpi = 300)
print(p)

## Stacked barplot instead
category_counts <- data.frame(
  Pair_Class = c("LCRs", "LCRs", "SLCRs", "SLCRs"),
  Direction  = c("POS", "NEG", "POS", "NEG"),
  Count      = c(4830, 621, 4457, 1232)
)

category_colors <- c(
  "SLCRs_POS" = "#D55E00",
  "SLCRs_NEG" = "#F4B183",
  "LCRs_POS"  = "#0072B2",
  "LCRs_NEG"  = "#9CCAE2"
)

category_counts$FillGroup <- paste(
  category_counts$Pair_Class,
  category_counts$Direction,
  sep = "_"
)

p <- ggplot(category_counts,
       aes(x = Pair_Class,
           y = Count,
           fill = FillGroup)) +
  
  geom_bar(
    stat = "identity",
    color = "black",
    linewidth = 0.6
  ) +
  
  scale_fill_manual(
    values = category_colors,
    labels = c(
      "LCR Negative",
      "LCR Positive",
      "SLCR Negative",
      "SLCR Positive"
    ),
    name = "Pair Class"
  ) +
  
  geom_text(
    aes(label = Count),
    position = position_stack(vjust = 0.5),
    color = "white",
    fontface = "bold",
    size = 5
  ) +
  
  labs(
    title = "lncRNA-PCG Pairs by Expression Category",
    x = "lncRNA Category",
    y = "Number of Pairs"
  ) +
  
  theme_minimal(base_size = 14) + 
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    axis.title.x = element_text(size = 12, face = "bold"),
    axis.title.y = element_text(size = 12, face = "bold"),
    axis.text.x  = element_text(size = 10, face = "bold", angle = 45, hjust = 1),
    axis.text.y  = element_text(size = 10, face = "bold")) + ylim(0, 7000)
print(p)
ggsave(
  filename = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/nearest_pbmcs_pairs_stacked.png",
  plot = p,
  width = 6,
  height = 6,
  dpi = 300
)
ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/nearest_pbmcs_pairs_stacked.svg",
  p,
  width = 6,
  height = 6
)


lp <- lp %>%
  mutate(expression_category = factor(expression_category, levels = desired_order))
# Boxplot of Mutual information 
#categorizing expression
categorize_expression <- function(df) {
  df %>%
    mutate(expression_category = case_when(
      exp_lncrna != "absent" & exp_pcg != "absent" ~ "LCR Positive",
      exp_lncrna != "absent" & exp_pcg == "absent" ~ "LCR Negative", 
      exp_lncrna == "absent" & exp_pcg != "absent" ~ "SLCR Positive",
      exp_lncrna == "absent" & exp_pcg == "absent" ~ "SLCR Negative",
      TRUE ~ "Unknown"
    ))
}
lp <- categorize_expression(lp)
category_colors <- c(
  "SLCR Positive" = "#D55E00",
  "SLCR Negative" = "#F4B183",
  "LCR Positive"  = "#0072B2",
  "LCR Negative"  = "#9CCAE2"
)
lp$expression_category <- factor(
  lp$expression_category,
  levels = c(
    "LCR Positive",
    "LCR Negative",
    "SLCR Positive",
    "SLCR Negative"
  )
)
p <- ggplot(lp, aes(x = expression_category, y = MI, fill = expression_category)) +
  geom_boxplot(outlier.shape = NA) +
  scale_fill_manual(values = category_colors) +
  
  # Add text showing the median value for each category
  stat_summary(
    fun = median,
    geom = "text",
    aes(label = round(..y.., 4)),  
    vjust = -0.5,
    size = 5,
    position = position_dodge(width = 0.75)
  ) +
  
  labs(
    title = "Boxplot: Mutual Information of lncRNA-PCG Pairs",
    x = "Expression Category",
    y = "Mutual Information"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    axis.title.x = element_text(size = 12, face = "bold"),
    axis.title.y = element_text(size = 12, face = "bold"),
    axis.text.x  = element_text(size = 10, face = "bold", angle = 45, hjust = 1),
    axis.text.y  = element_text(size = 10, face = "bold"),
    legend.position = "none"
  ) + coord_cartesian(ylim = c(0, 0.05))
# Save the plot
print(p)
ggsave(
  filename = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/nearest_pbmcs_pairs_mi_boxplot.png",
  plot = p,
  width = 6,
  height = 6,
  dpi = 300
)
ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/nearest_pbmcs_pairs_mi_boxplot.svg",
  p,
  width = 6,
  height = 6
)