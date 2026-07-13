# For PRO-Seq termination index calculations
library(data.table)
library(dplyr)

# Tag directories
tagdirs <- c(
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
  "./SRR6727882_TagDir"
)

# ── TES window function (strand-aware) ────────────────────────────────────────
# TES = end of gene on + strand, start of gene on - strand
window_func <- function(df,
                        chr_col,
                        start_col,
                        end_col,
                        strand_col,
                        upstream   = 500,
                        downstream = 500) {
  df %>%
    mutate(
      # Define TES based on strand
      TES = ifelse(
        .data[[strand_col]] == "+",
        .data[[end_col]],        # + strand: TES is at gene end
        .data[[start_col]]       # - strand: TES is at gene start
      ),
      
      # Create strand-aware TES window
      TES_start = pmax(TES - upstream, 0),
      TES_end   = TES + downstream
    )
}

# ── Main TIpeline function ─────────────────────────────────────────────────────
run_homer_TIpeline_tes <- function(
    input_csv,
    prefix,                  # "slcr" or "lcr"
    tagdirs,
    genome     = "hg38",
    homer_path = "/home/msc/Kirthana_2024/post-thesis/groseq/homer/bin"
) {
  
  # Read dataframe
  df <- fread(input_csv)
  
  # ── lncRNA BED ──
  lncrna_pairs <- df %>%
    select(
      chr_lncrna,
      start_lncrna,
      end_lncrna,
      strand_lncrna,
      ID_lncrna
    ) %>%
    unique()
  
  lncrna_pairs <- window_func(
    lncrna_pairs,
    chr_col    = "chr_lncrna",
    start_col  = "start_lncrna",
    end_col    = "end_lncrna",
    strand_col = "strand_lncrna"
  )
  
  lncrna_bed <- lncrna_pairs %>%
    select(chr_lncrna,
           TES_start,
           TES_end,
           ID_lncrna)
  
  lncrna_bed_file <- paste0("lncrna_tes_", prefix, ".bed")
  
  write.table(
    lncrna_bed,
    file      = lncrna_bed_file,
    sep       = "\t",
    quote     = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )
  
  # ── PCG BED ──
  pcg_pairs <- df %>%
    select(
      chr_pcg,
      start_pcg,
      end_pcg,
      strand_pcg,
      ID_pcg
    ) %>%
    unique()
  
  pcg_pairs <- window_func(
    pcg_pairs,
    chr_col    = "chr_pcg",
    start_col  = "start_pcg",
    end_col    = "end_pcg",
    strand_col = "strand_pcg"
  )
  
  pcg_bed <- pcg_pairs %>%
    select(chr_pcg,
           TES_start,
           TES_end,
           ID_pcg)
  
  pcg_bed_file <- paste0("pcg_tes_", prefix, ".bed")
  
  write.table(
    pcg_bed,
    file      = pcg_bed_file,
    sep       = "\t",
    quote     = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )
  
  # ── HOMER annotatePeaks ──
  annotatepeaks <- file.path(homer_path, "annotatePeaks.pl")
  
  lncrna_out <- paste0("lncrna_tes_", prefix, "_raw_counts.csv")
  pcg_out    <- paste0("pcg_tes_",    prefix, "_raw_counts.csv")
  
  tagdir_string <- paste(tagdirs, collapse = " ")
  
  # lncRNA command
  lncrna_cmd <- paste(
    "export PATH=$PATH:/home/msc/Kirthana_2024/post-thesis/groseq/homer/bin &&",
    annotatepeaks,
    lncrna_bed_file,
    genome,
    "-size given",
    "-noadj -noann -nogene",
    "-d",
    tagdir_string,
    ">",
    lncrna_out
  )
  
  # PCG command
  pcg_cmd <- paste(
    "export PATH=$PATH:/home/msc/Kirthana_2024/post-thesis/groseq/homer/bin &&",
    annotatepeaks,
    pcg_bed_file,
    genome,
    "-size given",
    "-noadj -noann -nogene",
    "-d",
    tagdir_string,
    ">",
    pcg_out
  )
  
  # Run commands
  system(lncrna_cmd)
  system(pcg_cmd)
  
  cat("TES TIpeline completed for:", prefix, "\n")
}

# ── Run for SLCR ───────────────────────────────────────────────────────────────
run_homer_TIpeline_tes(
  input_csv = "slcr_nearest_full.csv",
  prefix    = "slcr",
  tagdirs   = tagdirs
)

# ── Run for LCR ────────────────────────────────────────────────────────────────
run_homer_TIpeline_tes(
  input_csv = "lcr_nearest_full.csv",
  prefix    = "lcr",
  tagdirs   = tagdirs
)

## Gene body Reads

window_func_tes <- function(df,
                            start_col,
                            end_col,
                            strand_col) {
  df %>%
    mutate(
      
      # Strand-aware TES body window:
      # + strand : tes → TES-500  (exclude last 500bp at TES end)
      # - strand : tes+500 → TES  (exclude last 500bp at TES start)
      
      win_start = ifelse(
        .data[[strand_col]] == "+",
        .data[[start_col]],          # + strand: begin at tes
        .data[[start_col]] + 500     # - strand: skip 500bp from tes end
      ),
      
      win_end = ifelse(
        .data[[strand_col]] == "+",
        .data[[end_col]] - 500,      # + strand: stop 500bp before TES
        .data[[end_col]]             # - strand: end at TES
      )
    )
}

run_homer_TIpeline_tes <- function(
    input_csv,
    prefix,                  # "slcr" or "lcr"
    tagdirs,
    genome     = "hg38",
    homer_path = "/home/msc/Kirthana_2024/post-thesis/groseq/homer/bin"
) {
  
  # Read dataframe
  df <- fread(input_csv)
  
  # ── lncRNA BED ──
  lncrna_pairs <- df %>%
    select(
      chr_lncrna,
      start_lncrna,
      end_lncrna,
      strand_lncrna,
      ID_lncrna
    ) %>%
    unique()
  
  lncrna_pairs <- window_func(
    lncrna_pairs,
    chr_col    = "chr_lncrna",
    start_col  = "start_lncrna",
    end_col    = "end_lncrna",
    strand_col = "strand_lncrna"
  )
  
  lncrna_bed <- lncrna_pairs %>%
    select(chr_lncrna,
           TES_start,
           TES_end,
           ID_lncrna)
  
  lncrna_bed_file <- paste0("lncrna_tes_", prefix, ".bed")
  
  write.table(
    lncrna_bed,
    file      = lncrna_bed_file,
    sep       = "\t",
    quote     = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )
  
  # ── PCG BED ──
  pcg_pairs <- df %>%
    select(
      chr_pcg,
      start_pcg,
      end_pcg,
      strand_pcg,
      ID_pcg
    ) %>%
    unique()
  
  pcg_pairs <- window_func(
    pcg_pairs,
    chr_col    = "chr_pcg",
    start_col  = "start_pcg",
    end_col    = "end_pcg",
    strand_col = "strand_pcg"
  )
  
  pcg_bed <- pcg_pairs %>%
    select(chr_pcg,
           TES_start,
           TES_end,
           ID_pcg)
  
  pcg_bed_file <- paste0("pcg_tes_", prefix, ".bed")
  
  write.table(
    pcg_bed,
    file      = pcg_bed_file,
    sep       = "\t",
    quote     = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )
  
  # ── HOMER annotatePeaks ──
  annotatepeaks <- file.path(homer_path, "annotatePeaks.pl")
  
  lncrna_out <- paste0("lncrna_gb_tes_", prefix, "_raw_counts.csv")
  pcg_out    <- paste0("pcg_gb_tes_",    prefix, "_raw_counts.csv")
  
  tagdir_string <- paste(tagdirs, collapse = " ")
  
  # lncRNA command
  lncrna_cmd <- paste(
    "export PATH=$PATH:/home/msc/Kirthana_2024/post-thesis/groseq/homer/bin &&",
    annotatepeaks,
    lncrna_bed_file,
    genome,
    "-size given",
    "-noadj -noann -nogene",
    "-d",
    tagdir_string,
    ">",
    lncrna_out
  )
  
  # PCG command
  pcg_cmd <- paste(
    "export PATH=$PATH:/home/msc/Kirthana_2024/post-thesis/groseq/homer/bin &&",
    annotatepeaks,
    pcg_bed_file,
    genome,
    "-size given",
    "-noadj -noann -nogene",
    "-d",
    tagdir_string,
    ">",
    pcg_out
  )
  
  # Run commands
  system(lncrna_cmd)
  system(pcg_cmd)
  
  cat("TES TIpeline completed for:", prefix, "\n")
}

# ── Run for SLCR ───────────────────────────────────────────────────────────────
run_homer_TIpeline_tes(
  input_csv = "slcr_nearest_full.csv",
  prefix    = "slcr",
  tagdirs   = tagdirs
)

# ── Run for LCR ────────────────────────────────────────────────────────────────
run_homer_TIpeline_tes(
  input_csv = "lcr_nearest_full.csv",
  prefix    = "lcr",
  tagdirs   = tagdirs
)

## Termination Index Calculation
# PROSEQ PRE-PROCESSING (FASTQ to RPM COUNTS)
# The output is stored in /home/msc/Kirthana_2024/post-thesis/eTI_multiome_results/lncrna_pcg_closeby/proseq_results
library(data.table)
library(dplyr)
library(edgeR)
library(ggpubr)
library(ggplot2)
library(tidyr)
library(ggnewscale)
library(rstatix)

setwd("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/proseq/data_to_use")

# GB reads
l <- fread("lncrna_gb_tes_slcr_raw_counts.csv")
p <- fread("pcg_gb_tes_slcr_raw_counts.csv")

l <- fread("lncrna_gb_tes_lcr_raw_counts.csv")
p <- fread("pcg_gb_tes_lcr_raw_counts.csv")

# tes reads
l <- fread("lncrna_tes_slcr_raw_counts.csv")
p <- fread("pcg_tes_slcr_raw_counts.csv")

l <- fread("lncrna_tes_lcr_raw_counts.csv")
p <- fread("pcg_tes_lcr_raw_counts.csv")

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

fwrite(df, "slcr_gb_tes_nearest_proseq_rpm.csv")
fwrite(df, "lcr_gb_tes_nearest_proseq_rpm.csv")
fwrite(df, "slcr_tes_nearest_proseq_rpm.csv")
fwrite(df, "lcr_tes_nearest_proseq_rpm.csv")

# Calculation steps follow here :

gb_slcr <- fread("slcr_gb_tes_nearest_proseq_rpm.csv")
tes_slcr <- fread("slcr_tes_nearest_proseq_rpm.csv")
gb_lcr <- fread("lcr_gb_tes_nearest_proseq_rpm.csv")
tes_lcr <- fread("lcr_tes_nearest_proseq_rpm.csv")
gb_slcr$Type <- c("SLCRs")
tes_slcr$Type <- c("SLCRs")
gb_lcr$Type <- c("LCRs")
tes_lcr$Type <- c("LCRs")

gb <- bind_rows(gb_slcr, gb_lcr)
tes <- bind_rows(tes_slcr, tes_lcr)

gb_lncrna <- gb %>% select(ID_lncrna, chr_lncrna, start_lncrna, end_lncrna, strand_lncrna, expression_category, Type, starts_with("RPM") & ends_with("_l"))
gb_pcg <- gb %>% select(ID_pcg,chr_pcg,start_pcg,end_pcg,strand_pcg, expression_category, Type, starts_with("RPM") & ends_with("_p"))
tes_lncrna <- tes %>% select(ID_lncrna,chr_lncrna,start_lncrna,end_lncrna,strand_lncrna,expression_category, Type, starts_with("RPM") & ends_with("_l"))
tes_pcg <- tes %>% select(ID_pcg,chr_pcg,start_pcg,end_pcg,strand_pcg,expression_category, Type, starts_with("RPM") & ends_with("_p"))

# Getting gene length
gb_lncrna <- gb_lncrna %>%
  mutate(
    Gene_Length_l = ifelse(
      strand_lncrna == "+",
      (end_lncrna - 500) - start_lncrna,      # + strand: start → end-500
      end_lncrna - (start_lncrna + 500)        # - strand: start+500 → end
    )
  )

gb_pcg <- gb_pcg %>%
  mutate(
    Gene_Length_p = ifelse(
      strand_pcg == "+",
      (end_pcg - 500) - start_pcg,             # + strand: start → end-500
      end_pcg - (start_pcg + 500)              # - strand: start+500 → end
    )
  )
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
# Taking the median TIacross all samples 
gb_tes_lncrna <- gb_tes_lncrna %>%
  rowwise() %>%
  mutate(
    median_TI= median(c_across(TI_RC1:TI_RC11), na.rm = FALSE)
  ) %>%
  ungroup()
gb_tes_pcg <- gb_tes_pcg %>%
  rowwise() %>%
  mutate(
    median_TI= median(c_across(TI_RC1:TI_RC11), na.rm = FALSE)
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
  geom_boxplot(outlier.shape = NA, width = 0.4) +
  
  scale_fill_manual(values = category_colors) +
  
  stat_compare_means(
    comparisons = comparisons,
    method = "wilcox.test",
    label = "p.signif"
  ) +
  
  labs(
    x = "lncRNA Category",
    y = "log2(Termination Index)",
    title = "Termination Index of lncRNAs"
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

ggsave(
  filename = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/termination_pausing_lncrnas.png",
  plot = p,
  width = 4,
  height = 4,
  dpi = 300
)
ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/termination_pausing_lncrnas.svg",
  p,
  width = 4,
  height = 4
)

# Density graph
plot_df <- gb_tes_lncrna %>%
  filter(median_TI > 0) %>%
  mutate(log2_TI = log2(median_TI))

# Calculate medians
median_df <- plot_df %>%
  group_by(Type_gb) %>%
  summarise(median_val = median(log2_TI, na.rm = TRUE))

p <- ggplot(
  plot_df,
  aes(
    x = log2_TI,
    fill = Type_gb,
    color = Type_gb
  )
) +
  
  geom_density(
    alpha = 0.3,
    linewidth = 1.2
  ) +
  
  # Median lines
  geom_vline(
    data = median_df,
    aes(xintercept = median_val,
        color = Type_gb),
    linetype = "dotted",
    linewidth = 1.2,
    show.legend = FALSE
  ) +
  
  scale_fill_manual(values = category_colors) +
  scale_color_manual(values = category_colors) +
  
  labs(
    x = "Log2 Median Termination Index",
    y = "Density",
    title = "Termination Index in lncRNAs"
  ) +
  
  theme_minimal(base_size = 14) +
  
  theme(
    plot.title = element_text(
      size = 14,
      face = "bold",
      hjust = 0.5
    ),
    
    axis.title = element_text(
      face = "bold"
    ),
    
    axis.text = element_text(
      face = "bold"
    ),
    
    legend.title = element_blank(),
    
    legend.text = element_text(
      face = "bold"
    )
  )

print(p)
ggsave(
  filename = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/termination_density_pausing_lncrnas.png",
  plot = p,
  width = 8,
  height = 6,
  dpi = 300
)
ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/termination_density_pausing_lncrnas.svg",
  p,
  width = 8,
  height = 6
)

# LCR and SLCR with PCGs

combined_data <- bind_rows(
  gb_tes_lncrna %>%
    select(expression_category, median_TI) %>%
    mutate(gene_type = "lncRNA"),
  gb_tes_pcg %>%
    select(expression_category, median_TI) %>%
    mutate(gene_type = "PCG")
)

# Merge LCR_POS and LCR_NEG into LCR, and SLCR_POS and SLCR_NEG into SLCR
combined_data <- combined_data %>%
  mutate(expression_category = case_when(
    expression_category %in% c("LCR_POS", "LCR_NEG") ~ "LCRs",
    expression_category %in% c("SLCR_POS", "SLCR_NEG") ~ "SLCRs",
    TRUE ~ expression_category
  ))

# Define colors for 2 categories now
category_colors <- c(
  "SLCRs" = "#D55E00",
  "LCRs"  = "#0072B2"
)

# Set factor levels
combined_data$expression_category <- factor(
  combined_data$expression_category,
  levels = c("LCRs", "SLCRs")
)

# Log transform and filter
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

# --- stat_df1: lncRNA vs PCG within each category (LOWEST brackets) ---
stat_df1 <- combined_data %>%
  group_by(expression_category) %>%
  wilcox_test(log_TI ~ gene_type) %>%
  adjust_pvalue(method = "bonferroni") %>%
  add_significance() %>%
  add_xy_position(x = "expression_category", dodge = 0.7)

# Manually set y.position low, just above the boxes
stat_df1$y.position <- 15

# --- stat_df2: LCR vs SLCR within lncRNA (MIDDLE bracket) ---
stat_df2_lncrna <- combined_data %>%
  dplyr::filter(gene_type == "lncRNA") %>%
  wilcox_test(log_TI ~ expression_category) %>%
  adjust_pvalue(method = "bonferroni") %>%
  add_significance() %>%
  mutate(
    xmin       = 0.825,   # LCR lncRNA dodged center
    xmax       = 1.825,   # SLCR lncRNA dodged center
    x          = 1.325,
    y.position = 18,      # middle
    gene_type  = "lncRNA"
  )

# --- stat_df3: LCR vs SLCR within PCG (HIGHEST bracket) ---
stat_df2_pcg <- combined_data %>%
  dplyr::filter(gene_type == "PCG") %>%
  wilcox_test(log_TI ~ expression_category) %>%
  adjust_pvalue(method = "bonferroni") %>%
  add_significance() %>%
  mutate(
    xmin       = 1.175,   # LCR PCG dodged center
    xmax       = 2.175,   # SLCR PCG dodged center
    x          = 1.675,
    y.position = 20,      # highest
    gene_type  = "PCG"
  )
## Panel background rectangles for 2 groups
panel_data_pcg <- data.frame(
  xmin = c(1.00, 2.00),
  xmax = c(1.35, 2.35),
  ymin = -Inf,
  ymax = Inf,
  region = "PCG"
)

panel_data_lnc <- data.frame(
  xmin = c(0.65, 1.65),
  xmax = c(1.00, 2.00),
  ymin = -Inf,
  ymax = Inf,
  region = "lncRNA"
)

all_panel_data <- rbind(panel_data_pcg, panel_data_lnc)

p <- ggplot(
  combined_data,
  aes(
    x = expression_category,
    y = log2(median_TI),
    group = interaction(expression_category, gene_type)
  )
) +
  geom_rect(
    data = all_panel_data,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = region),
    inherit.aes = FALSE,
    alpha = 0.4
  ) +
  scale_fill_manual(
    values = c("PCG" = "grey70", "lncRNA" = "white"),
    name = "Gene Type",
    guide = guide_legend(
      override.aes = list(color = "black", size = 5, alpha = 0.6)
    )
  ) +
  
  ggnewscale::new_scale_fill() +
  
  geom_boxplot(
    aes(fill = expression_category, group = interaction(expression_category, gene_type)),
    position = position_dodge(width = 0.7),
    width = 0.6,
    outlier.shape = NA,
    alpha = 0.7,
    show.legend = FALSE
  ) +
  scale_fill_manual(values = category_colors) +
  
  # Layer 1 (lowest): lncRNA vs PCG within each category
  stat_pvalue_manual(
    stat_df1,
    label = "p.adj.signif",
    tip.length = 0.01,
    bracket.size = 0.4,
    size = 5,
    color = "black",
    position = position_dodge(width = 0.7)
  ) +
  
  # Layer 2 (middle): LCR vs SLCR within lncRNA
  stat_pvalue_manual(
    stat_df2_lncrna,
    label = "p.adj.signif",
    tip.length = 0.01,
    bracket.size = 0.4,
    size = 5,
    color = "#0072B2"
  ) +
  
  # Layer 3 (highest): LCR vs SLCR within PCG
  stat_pvalue_manual(
    stat_df2_pcg,
    label = "p.adj.signif",
    tip.length = 0.01,
    bracket.size = 0.4,
    size = 5,
    color = "grey40"
  ) +
  
  scale_x_discrete(limits = c("LCRs", "SLCRs")) +
  
  theme_minimal(base_size = 16) +
  labs(
    x = "Expression category",
    y = "log2(Termination Index)",
    title = "Termination Index: lncRNAs and PCGs"
  ) +
  theme(
    plot.title       = element_text(size = 20, face = "bold", hjust = 0.5),
    axis.title.x     = element_text(size = 18, face = "bold"),
    axis.title.y     = element_text(size = 18, face = "bold"),
    axis.text.x      = element_text(size = 18, face = "bold", angle = 45, hjust = 1),
    axis.text.y      = element_text(size = 18, face = "bold"),
    legend.position  = "right",
    panel.grid.major = element_line(color = "white"),
    panel.grid.minor = element_blank(),
    panel.border     = element_rect(color = "black", fill = NA, size = 1),
    axis.line        = element_line(color = "black"),
    legend.text      = element_text(size = 16, face = "bold"),
    legend.title     = element_text(size = 16, face = "bold")
  ) +
  ylim(c(-10, 25))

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