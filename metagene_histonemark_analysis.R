# METAGENE CHIPSEQ ANALYSIS
# Importing libraries
library(GenomicRanges)
library(GenomicAlignments)
library(rtracklayer)
library(data.table)
library(ggplot2)
library(tidyr)
library(dplyr)

# BAM files can be found here : /home/msc/Kirthana_2024/post-thesis/epi_multiome_results/lncrna_pcg_closeby/histone_rnapol2
# H3K4 - bam_files
# H3K36 - bam_files_elon
# H3K27 - bam_files_rep

setwd("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/histone_rnapol2")
# Function to convert a .bam file into an RPM coverage object 
# it converts it into an RData file that can be loaded 
bam2RPM <- function(PathToBam, LabelName, OutputFile) {
  ### Read in BamFile 
  H3K4_X1 <- BamFile(PathToBam)
  aln <- readGAlignments(H3K4_X1)
  
  ### Convert to Granges and resize to fragment length
  aln <- as(aln, "GRanges")
  aln <- resize(aln, 150)
  
  ### Exract coverages per nt
  cov <- coverage(aln)
  nreads <- length(aln)
  
  ### Function that coverts raw cov to rpm
  rpmfun <- function(x) {
    signif(x/nreads * 10^6, 3)
  }
  
  ### Run function and convert to RleList
  rpmfile <- lapply(cov, rpmfun)
  rpmfile <- as(rpmfile, "SimpleRleList")
  assign(LabelName, rpmfile)
  
  ### Save output
  save(list=LabelName, file=OutputFile)
}
# To be done for each .bam file separately 
bam2RPM(
  PathToBam = "./bam_files_rep/ENCFF542RHB.bam",
  LabelName = "H3K27_X4_rpm",
  OutputFile = "./H3K27_X4_rpm.RData" 
)

# Loading the made rdata files 
# Transfered to this location on the workstation
setwd("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/histone_marks")
## START HERE 

load("H3K36_X1_rpm.RData")
load("H3K36_X2_rpm.RData")
load("H3K36_X3_rpm.RData")
load("H3K36_X4_rpm.RData")

# Loading the SLCR and LCR info
slcrs <- fread("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/histone_marks/slcr_nearest_full.csv")
lcrs <- fread("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/histone_marks/lcr_nearest_full.csv")

# Adding the strand information
#lp <- fread("pcg_lncrna_nearest.csv")
#slcrs <- slcrs %>% 
  #left_join(lp %>% select(ID_lncrna, strand_lncrna) %>% distinct(), by = "ID_lncrna") %>% 
  #left_join(lp %>% select(ID_pcg, strand_pcg) %>%  distinct(),by = "ID_pcg")

#lcrs <- lcrs %>% 
  #left_join(lp %>% select(ID_lncrna, strand_lncrna) %>% distinct(), by = "ID_lncrna") %>% 
  #left_join(lp %>% select(ID_pcg, strand_pcg) %>%  distinct(),by = "ID_pcg")
#fwrite(slcrs, "slcr_nearest_full.csv")
#fwrite(lcrs, "lcr_nearest_full.csv")


# Selecting only the lncRNAs 
slcr_lncrna <- slcrs %>% select("ID_lncrna", "chr_lncrna", "start_lncrna", "end_lncrna", "strand_lncrna", "expression_category")
lcr_lncrna <- lcrs %>% select("ID_lncrna", "chr_lncrna", "start_lncrna", "end_lncrna","strand_lncrna", "expression_category")
## added
slcr_lncrna <- slcr_lncrna %>% distinct(ID_lncrna, .keep_all = T)
lcr_lncrna <- lcr_lncrna %>% distinct(ID_lncrna, .keep_all = T)

slcr_pcg <- slcrs %>% select("ID_pcg", "chr_pcg", "start_pcg", "end_pcg", "strand_pcg", "expression_category")
lcr_pcg <- lcrs %>% select("ID_pcg", "chr_pcg", "start_pcg", "end_pcg","strand_pcg", "expression_category")

slcr_pos <- slcr_pcg %>% filter(expression_category == "SLCR_POS")
lcr_pos <- lcr_pcg %>% filter(expression_category == "LCR_POS")
slcr_neg <- slcr_pcg %>% filter(expression_category == "SLCR_NEG")
lcr_neg <- lcr_pcg %>% filter(expression_category == "LCR_NEG")

pcg_pos <- bind_rows(slcr_pos, lcr_pos)
pcg_neg <- bind_rows(slcr_neg, lcr_neg)

#pcg_pos <- pcg_pos %>% distinct(ID_pcg, .keep_all = T)
#pcg_neg <- pcg_neg %>% distinct(ID_pcg, .keep_all = T)


# Creating genomic ranges for both 
slcr_lncrna_gr <- GRanges(
  seqnames = slcr_lncrna$chr_lncrna,
  ranges = IRanges(
    start = slcr_lncrna$start_lncrna,
    end = slcr_lncrna$end_lncrna
  ),
  strand = slcr_lncrna$strand_lncrna, ## added
  ID_lncrna = slcr_lncrna$ID_lncrna,
  expression_category = slcr_lncrna$expression_category
)

lcr_lncrna_gr <- GRanges(
  seqnames = lcr_lncrna$chr_lncrna,
  ranges = IRanges(
    start = lcr_lncrna$start_lncrna,
    end = lcr_lncrna$end_lncrna
  ),
  strand = lcr_lncrna$strand_lncrna, ## added
  ID_lncrna = lcr_lncrna$ID_lncrna,
  expression_category = lcr_lncrna$expression_category
)

# Defining the regions (without the chromosome filtering of genes)
slcr_lncrna_promoters <- promoters(slcr_lncrna_gr, upstream = 2000, downstream = 10000)
lcr_lncrna_promoters <- promoters(lcr_lncrna_gr, upstream = 2000, downstream = 10000)

# metagene binning and coverage function definition

metagene_4reps <- function(file1, file2, file3, file4, index, genes) {
  # Get chromosome
  ch <- as.character(seqnames(genes[index]))
  
  # Get coverage for each replicate
  cov1 <- as.numeric(Views(file1[ch][[1]], ranges(genes[index]))[[1]])
  cov2 <- as.numeric(Views(file2[ch][[1]], ranges(genes[index]))[[1]])
  cov3 <- as.numeric(Views(file3[ch][[1]], ranges(genes[index]))[[1]])
  cov4 <- as.numeric(Views(file4[ch][[1]], ranges(genes[index]))[[1]])
  
  # Reverse if on negative strand
  if (as.character(strand(genes[index])) == "-") {
    cov1 <- rev(cov1)
    cov2 <- rev(cov2)
    cov3 <- rev(cov3)
    cov4 <- rev(cov4)
  }
  
  # Average all 4 replicates
  overall_mean <- (cov1 + cov2 + cov3 + cov4) / 4
  
  # Create matrix with gene name as row name
  cov_matrix <- t(matrix(overall_mean))
  rownames(cov_matrix) <- names(genes[index])
  
  return(cov_matrix)
}

# Applying the metagene function 
lncrna_metagene_list <- lapply(
  1:length(slcr_lncrna_promoters), 
  function(i) {
    metagene_4reps(
      file1 = H3K36_X1_rpm,  
      file2 = H3K36_X2_rpm,
      file3 = H3K36_X3_rpm,
      file4 = H3K36_X4_rpm,
      index = i,
      genes = slcr_lncrna_promoters
    )
  }
)

lcr_lncrna_metagene_list <- lapply(
  1:length(lcr_lncrna_promoters), 
  function(i) {
    metagene_4reps(
      file1 = H3K36_X1_rpm,  # Replace with actual object names
      file2 = H3K36_X2_rpm,
      file3 = H3K36_X3_rpm,
      file4 = H3K36_X4_rpm,
      index = i,
      genes = lcr_lncrna_promoters
    )
  }
)

# Function to calculate column-wise standard deviation with error handling

# 2. Create a function to calculate statistics for a single dataset
calculate_metagene_stats <- function(matrix_data, n_positions = 4000) {
  # Calculate statistics for each position
  means <- colMeans(matrix_data, na.rm = TRUE)
  sds <- sapply(1:n_positions, function(pos) {
    sd(matrix_data[, pos], na.rm = TRUE)
  })
  n_genes <- nrow(matrix_data)
  ses <- sds / sqrt(n_genes)  # Standard error
  ci_95 <- qnorm(0.975) * ses  # 95% confidence interval
  
  return(data.frame(
    Position = 1:n_positions,
    Mean = means,
    SD = sds,
    SE = ses,
    CI_lower = means - ci_95,
    CI_upper = means + ci_95,
    N_genes = n_genes
  ))
}

lncrna_metagene_matrix <- do.call(rbind, lncrna_metagene_list)
lcr_lncrna_metagene_matrix <- do.call(rbind, lcr_lncrna_metagene_list)

# Function to prepare data for plotting
prepare_combined_metagene_data <- function(matrix_slcr, matrix_lcr, 
                                           slcr_name = "SLCRs",
                                           lcr_name = "LCRs",
                                           upstream_bp = 2000) {   # <-- ADD
  
  # Function to calculate statistics for one matrix
  calculate_stats <- function(mat, group_name) {
    n_genes <- nrow(mat)
    means <- colMeans(mat, na.rm = TRUE)
    sds <- sapply(1:ncol(mat), function(i) sd(mat[, i], na.rm = TRUE))
    ses <- sds / sqrt(n_genes)
    
    pos <- seq_len(ncol(mat))
    rel_pos <- pos - upstream_bp   # <-- THIS IS THE KEY LINE
    
    data.frame(
      Position = pos,
      RelPos   = rel_pos,          # <-- ADD
      Mean     = means,
      SE       = ses,
      Group    = group_name,
      N_genes  = n_genes,
      stringsAsFactors = FALSE
    )
  }
  
  # Combine data from both groups
  slcr_data <- calculate_stats(matrix_slcr, slcr_name)
  lcr_data  <- calculate_stats(matrix_lcr,  lcr_name)
  
  combined_data <- rbind(slcr_data, lcr_data)
  
  return(combined_data)
}


# Prepare the combined data
plot_data <- prepare_combined_metagene_data(
  matrix_slcr = lncrna_metagene_matrix,
  matrix_lcr = lcr_lncrna_metagene_matrix,
  slcr_name = "SLCRs",
  lcr_name = "LCRs"
)

# Create the combined plot
create_combined_metagene_plot <- function(plot_data, 
                                          title = "H3K36me3 Signal Around lncRNA TSS",
                                          y_label = "H3K36me3 Signal (RPM)",
                                          tss_position = 2000) {
  
  # Define colors for each group
  colors <- c("SLCRs" = "#E8893C", 
              "LCRs" = "#4F9FD3")   
  
  # Get sample sizes for caption
  sample_sizes <- plot_data %>%
    group_by(Group) %>%
    summarize(N = dplyr::first(N_genes)) %>%
    mutate(label = paste0(Group, " (n=", N, ")"))
  
  caption_text <- paste(sample_sizes$label, collapse = " | ")
  
  # Create the plot
  p <- ggplot(plot_data, aes(x = RelPos, y = Mean, color = Group, fill = Group)) +
    
    # Confidence interval ribbons
    geom_ribbon(aes(ymin = Mean - SE, ymax = Mean + SE), 
                alpha = 0.2, color = NA) +
    
    # Mean lines
    geom_line(linewidth = 1.5) +
    
    # TSS line
    geom_vline(xintercept = 0, 
               color = "black", 
               linetype = "dashed",
               linewidth = 1,
               alpha = 0.7) +
    
    # Colors
    scale_color_manual(values = colors, name = "lncRNA Category") +
    scale_fill_manual(values = colors, guide = "none") +
    
    # X axis
    scale_x_continuous(
      limits = c(-2000, 10000),
      breaks = c(-2000, -1000, 0, 5000, 10000),
      labels = c("-2 kb", "-1 kb", "TSS", "+5 kb", "+10 kb"),
      expand = expansion(mult = c(0.01, 0.05))
    ) + 
    
    # Labels
    labs(
      title = title,
      x = "Position relative to TSS (bp)",
      y = y_label,
      fill = "lncRNA Category"
    ) +
    
    # Theme
    theme_bw(base_size = 18) +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 26
      ),
      
      axis.title.x = element_text(
        size = 22,
        face = "bold"
      ),
      
      axis.title.y = element_text(
        size = 22,
        face = "bold"
      ),
      
      axis.text.x = element_text(
        size = 22,
        face = "bold"
      ),
      
      axis.text.y = element_text(
        size = 18,
        face = "bold"
      ),
      
      legend.position = "bottom",
      
      legend.title = element_text(
        face = "bold",
        size = 22
      ),
      
      legend.text = element_text(
        size = 20,
        face = "bold"
      ),
      
      panel.grid.minor = element_blank(),
      
      plot.caption = element_text(
        hjust = 0.5,
        size = 16,
        face = "bold",
        color = "gray40"
      ),
      
      plot.margin = margin(20, 20, 20, 20)
    )
  
  return(p)
}
# Create and display the plot
combined_plot <- create_combined_metagene_plot(
  plot_data,
  title = "H3K36me3 Enrichment Around lncRNA Promoters"
)
print(combined_plot)

# Save the plot

ggsave(
  filename = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/h3k36_lncrna.png",
  plot = combined_plot,
  width = 12,
  height = 8,
  dpi = 300
)
ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/h3k36_lncrna.svg",
  combined_plot,
  width = 12,
  height = 8
)

# PCG - POS AND NEG
# First, create GRanges objects for pcg_pos and pcg_neg
pcg_pos_gr <- GRanges(
  seqnames = pcg_pos$chr_pcg,
  ranges = IRanges(
    start = pcg_pos$start_pcg,
    end = pcg_pos$end_pcg
  ),
  strand = pcg_pos$strand_pcg,
  ID_pcg = pcg_pos$ID_pcg,
  expression_category = pcg_pos$expression_category
)

pcg_neg_gr <- GRanges(
  seqnames = pcg_neg$chr_pcg,
  ranges = IRanges(
    start = pcg_neg$start_pcg,
    end = pcg_neg$end_pcg
  ),
  strand = pcg_neg$strand_pcg,
  ID_pcg = pcg_neg$ID_pcg,
  expression_category = pcg_neg$expression_category
)

# Define promoter regions for pcg_pos and pcg_neg
pcg_pos_promoters <- promoters(pcg_pos_gr, upstream = 2000, downstream = 10000)
pcg_neg_promoters <- promoters(pcg_neg_gr, upstream = 2000, downstream = 10000)

# Apply the metagene function to pcg_pos and pcg_neg
pcg_pos_metagene_list <- lapply(
  1:length(pcg_pos_promoters), 
  function(i) {
    metagene_4reps(
      file1 = H3K36_X1_rpm,
      file2 = H3K36_X2_rpm,
      file3 = H3K36_X3_rpm,
      file4 = H3K36_X4_rpm,
      index = i,
      genes = pcg_pos_promoters
    )
  }
)


pcg_neg_metagene_list <- lapply(
  1:length(pcg_neg_promoters), 
  function(i) {
    metagene_4reps(
      file1 = H3K36_X1_rpm,
      file2 = H3K36_X2_rpm,
      file3 = H3K36_X3_rpm,
      file4 = H3K36_X4_rpm,
      index = i,
      genes = pcg_neg_promoters
    )
  }
)
# Combine lists into matrices
pcg_pos_metagene_matrix <- do.call(rbind, pcg_pos_metagene_list)
pcg_neg_metagene_matrix <- do.call(rbind, pcg_neg_metagene_list)

# Prepare data for plotting with custom colors
pcg_plot_data <- prepare_combined_metagene_data(
  matrix_slcr = pcg_pos_metagene_matrix,
  matrix_lcr = pcg_neg_metagene_matrix,
  slcr_name = "PCG Positive",
  lcr_name = "PCG Negative"
)

# Create a custom plotting function for PCGs with different colors
create_pcg_metagene_plot <- function(plot_data, 
                                     title = "H3K36me3 Signal Around PCG TSS",
                                     y_label = "H3K36me3 Signal (RPM)",
                                     tss_position = 2000) {
  
  # Define custom colors for PCG positive and negative
  colors <- c(
    "PCG Positive" = "#4A4A4A",  # dark grey
    "PCG Negative" = "#8C8C8C"   # medium/light grey
  )
  
  # Get sample sizes for caption
  sample_sizes <- plot_data %>%
    group_by(Group) %>%
    summarize(N = dplyr::first(N_genes)) %>%
    mutate(label = paste0(Group, " (n=", N, ")"))
  
  caption_text <- paste(sample_sizes$label, collapse = " | ")
  
  # Create the plot
  p <- ggplot(plot_data, aes(x = RelPos, y = Mean, color = Group, fill = Group)) +
    # Confidence interval ribbons
    geom_ribbon(aes(ymin = Mean - SE, ymax = Mean + SE), 
                alpha = 0.2, color = NA) +
    # Mean lines
    geom_line(size = 1.2) +
    # TSS line
    geom_vline(xintercept = 0, 
               color = "black", 
               linetype = "dashed",
               size = 0.8,
               alpha = 0.7) +
    # Customize colors
    scale_color_manual(values = colors, name = "PCG Category") +
    scale_fill_manual(values = colors, guide = "none") +
    # Customize x-axis
    scale_x_continuous(
      limits = c(-2000, 10000),
      breaks = c(-2000, -1000, 0, 5000, 10000),
      labels = c("-2 kb", "-1 kb", "TSS", "+5 kb", "+10 kb"),
      expand = expansion(mult = c(0.01, 0.05))
    ) + 
    # Labels and title
    labs(
      title = title,
      x = "Position relative to TSS (bp)",
      y = y_label
    ) +
    # Theme
    theme_bw(base_size = 18) +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 26
      ),
      
      axis.title.x = element_text(
        size = 22,
        face = "bold"
      ),
      
      axis.title.y = element_text(
        size = 22,
        face = "bold"
      ),
      
      axis.text.x = element_text(
        size = 22,
        face = "bold"
      ),
      
      axis.text.y = element_text(
        size = 18,
        face = "bold"
      ),
      
      legend.position = "bottom",
      
      legend.title = element_text(
        face = "bold",
        size = 22
      ),
      
      legend.text = element_text(
        size = 20,
        face = "bold"
      ),
      
      panel.grid.minor = element_blank(),
      
      plot.caption = element_text(
        hjust = 0.5,
        size = 16,
        face = "bold",
        color = "gray40"
      ),
      
      plot.margin = margin(20, 20, 20, 20)
    )
  
  return(p)
}

# Create and display the PCG plot
pcg_plot <- create_pcg_metagene_plot(
  pcg_plot_data,
  title = "H3K36me3 Enrichment Around PCG Promoters"
)
print(pcg_plot)

# Save the plot
ggsave("/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/PCG_Pos_vs_Neg_H3K36_metagene.svg", 
       plot = pcg_plot, 
       width = 12, 
       height = 8, 
       dpi = 300)


# Performing this for all four classes of PCG
slcr_pcg <- slcrs %>% select("ID_pcg", "chr_pcg", "start_pcg", "end_pcg", "expression_category")
lcr_pcg <- lcrs %>% select("ID_pcg", "chr_pcg", "start_pcg", "end_pcg", "expression_category")

slcr_pos <- slcr_pcg %>% filter(expression_category == "SLCR_POS")
lcr_pos <- lcr_pcg %>% filter(expression_category == "LCR_POS")
slcr_neg <- slcr_pcg %>% filter(expression_category == "SLCR_NEG")
lcr_neg <- lcr_pcg %>% filter(expression_category == "LCR_NEG")

category_colors <- c(
  "SLCR_POS" = "#D55E00",  # Nature-style vermillion (warm strong)
  "SLCR_NEG" = "#F4B183",  # soft peach (warm light)
  
  "LCR_POS"  = "#0072B2",  # Nature-style deep blue (cool strong)
  "LCR_NEG"  = "#9CCAE2"   # light sky blue (cool light)
)

# Creating GRanges for each 
slcr_pos_gr <- GRanges(
  seqnames = slcr_pos$chr_pcg,
  ranges = IRanges(
    start = slcr_pos$start_pcg,
    end = slcr_pos$end_pcg
  ),
  ID_pcg = slcr_pos$ID_pcg,
  expression_category = slcr_pos$expression_category
)

slcr_neg_gr <- GRanges(
  seqnames = slcr_neg$chr_pcg,
  ranges = IRanges(
    start = slcr_neg$start_pcg,
    end = slcr_neg$end_pcg
  ),
  ID_pcg = slcr_neg$ID_pcg,
  expression_category = slcr_neg$expression_category
)

lcr_pos_gr <- GRanges(
  seqnames = lcr_pos$chr_pcg,
  ranges = IRanges(
    start = lcr_pos$start_pcg,
    end = lcr_pos$end_pcg
  ),
  ID_pcg = lcr_pos$ID_pcg,
  expression_category = lcr_pos$expression_category
)

lcr_neg_gr <- GRanges(
  seqnames = lcr_neg$chr_pcg,
  ranges = IRanges(
    start = lcr_neg$start_pcg,
    end = lcr_neg$end_pcg
  ),
  ID_pcg = lcr_neg$ID_pcg,
  expression_category = lcr_neg$expression_category
)

# Defining promoters
slcr_pos_promoters <- promoters(slcr_pos_gr, upstream = 2000, downstream = 10000)
slcr_neg_promoters <- promoters(slcr_neg_gr, upstream = 2000, downstream = 10000)

lcr_pos_promoters <- promoters(lcr_pos_gr, upstream = 2000, downstream = 10000)
lcr_neg_promoters <- promoters(lcr_neg_gr, upstream = 2000, downstream = 10000)

# Metagene Funcion 
run_metagene <- function(promoters) {
  
  metagene_list <- lapply(
    1:length(promoters),
    function(i) {
      metagene_4reps(
        file1 = H3K4_X1_rpm,
        file2 = H3K4_X2_rpm,
        file3 = H3K4_X3_rpm,
        file4 = H3K4_X4_rpm,
        index = i,
        genes = promoters
      )
    }
  )
  
  do.call(rbind, metagene_list)
}

# Computing the metagene matrices
slcr_pos_matrix <- run_metagene(slcr_pos_promoters)
slcr_neg_matrix <- run_metagene(slcr_neg_promoters)

lcr_pos_matrix <- run_metagene(lcr_pos_promoters)
lcr_neg_matrix <- run_metagene(lcr_neg_promoters)

# Preparing Plot data
# Writing the function 
prepare_four_group_metagene_data <- function(
    matrix_slcr_pos,
    matrix_slcr_neg,
    matrix_lcr_pos,
    matrix_lcr_neg,
    upstream_bp = 2000
) {
  
  calculate_stats <- function(mat, group_name) {
    
    n_genes <- nrow(mat)
    
    means <- colMeans(mat, na.rm = TRUE)
    
    sds <- apply(mat, 2, sd, na.rm = TRUE)
    
    ses <- sds / sqrt(n_genes)
    
    pos <- seq_len(ncol(mat))
    
    rel_pos <- pos - upstream_bp
    
    data.frame(
      Position = pos,
      RelPos = rel_pos,
      Mean = means,
      SE = ses,
      Group = group_name,
      N_genes = n_genes,
      stringsAsFactors = FALSE
    )
  }
  
  slcr_pos_data <- calculate_stats(matrix_slcr_pos, "SLCR_POS")
  slcr_neg_data <- calculate_stats(matrix_slcr_neg, "SLCR_NEG")
  lcr_pos_data  <- calculate_stats(matrix_lcr_pos,  "LCR_POS")
  lcr_neg_data  <- calculate_stats(matrix_lcr_neg,  "LCR_NEG")
  
  combined_data <- rbind(
    slcr_pos_data,
    slcr_neg_data,
    lcr_pos_data,
    lcr_neg_data
  )
  
  return(combined_data)
}
plot_data <- prepare_four_group_metagene_data(
  slcr_pos_matrix,
  slcr_neg_matrix,
  lcr_pos_matrix,
  lcr_neg_matrix
)

create_metagene_plot <- function(plot_data,
                                 title = "H3K4me3 Around PCG Promoters",
                                 y_label = "H3K4me3 Signal (RPM)") {
  
  p <- ggplot(plot_data,
              aes(x = RelPos, y = Mean,
                  color = Group,
                  fill = Group)) +
    
    geom_ribbon(aes(ymin = Mean - SE,
                    ymax = Mean + SE),
                alpha = 0.2,
                color = NA) +
    
    geom_line(size = 1.2) +
    
    geom_vline(xintercept = 0,
               linetype = "dashed",
               color = "black",
               size = 0.8) +
    
    scale_color_manual(values = category_colors,
                       name = "Category") +
    
    scale_fill_manual(values = category_colors,
                      guide = "none") +
    
    scale_x_continuous(
      limits = c(-2000, 2000),
      breaks = c(-2000, -1000, 0, 2000),
      labels = c("-2 kb", "-1 kb", "TSS", "+2 kb")
    ) +
    
    labs(
      title = title,
      x = "Position relative to TSS (bp)",
      y = y_label
    ) +
    
    theme_bw(base_size = 18) +
    theme(
      plot.title = element_text(hjust = 0.5,
                                face = "bold",
                                size = 26),
      
      legend.position = "bottom",
      
      legend.title = element_text(size = 20,
                                  face = "bold"),
      
      legend.text = element_text(size = 18,
                                 face = "bold"),
      
      panel.grid.minor = element_blank()
    )
  
  return(p)
}

metagene_plot <- create_metagene_plot(plot_data)
print(metagene_plot)

ggsave(
  "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/H3K4_4_PCG_metagene.svg",
  plot = metagene_plot,
  width = 12,
  height = 8,
  dpi = 300
)