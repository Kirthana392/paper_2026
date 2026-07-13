
# Selecting only the lncRNAs 
slcr_lncrna <- slcrs %>% select("ID_lncrna", "chr_lncrna", "start_lncrna", "end_lncrna", "strand_lncrna", "expression_category")
lcr_lncrna <- lcrs %>% select("ID_lncrna", "chr_lncrna", "start_lncrna", "end_lncrna","strand_lncrna", "expression_category")
## added
#slcr_lncrna <- slcr_lncrna %>% distinct(ID_lncrna, .keep_all = T)
#lcr_lncrna <- lcr_lncrna %>% distinct(ID_lncrna, .keep_all = T)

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
# lncRNA function
create_histone_metagene_plot <- function(
    mark_name,
    slcr_genes,
    lcr_genes,
    upstream = 2000,
    downstream = 10000,
    x_breaks = c(-2000, -1000, 0, 5000, 10000),
    x_labels = c("-2 kb", "-1 kb", "TSS", "+5 kb", "+10 kb"),
    title = NULL,
    output_prefix = NULL
) {
  
  ############################
  # Load coverage objects
  ############################
  
  load(paste0(mark_name, "_X1_rpm.RData"))
  load(paste0(mark_name, "_X2_rpm.RData"))
  load(paste0(mark_name, "_X3_rpm.RData"))
  load(paste0(mark_name, "_X4_rpm.RData"))
  
  cov1 <- get(paste0(mark_name, "_X1_rpm"))
  cov2 <- get(paste0(mark_name, "_X2_rpm"))
  cov3 <- get(paste0(mark_name, "_X3_rpm"))
  cov4 <- get(paste0(mark_name, "_X4_rpm"))
  
  ############################
  # Create promoters
  ############################
  
  slcr_promoters <- promoters(
    slcr_genes,
    upstream = upstream,
    downstream = downstream
  )
  
  lcr_promoters <- promoters(
    lcr_genes,
    upstream = upstream,
    downstream = downstream
  )
  
  ############################
  # Metagene extraction
  ############################
  
  metagene_4reps <- function(index, genes) {
    
    ch <- as.character(seqnames(genes[index]))
    
    r1 <- as.numeric(Views(cov1[ch][[1]], ranges(genes[index]))[[1]])
    r2 <- as.numeric(Views(cov2[ch][[1]], ranges(genes[index]))[[1]])
    r3 <- as.numeric(Views(cov3[ch][[1]], ranges(genes[index]))[[1]])
    r4 <- as.numeric(Views(cov4[ch][[1]], ranges(genes[index]))[[1]])
    
    if (as.character(strand(genes[index])) == "-") {
      r1 <- rev(r1)
      r2 <- rev(r2)
      r3 <- rev(r3)
      r4 <- rev(r4)
    }
    
    signal <- (r1 + r2 + r3 + r4) / 4
    
    mat <- t(matrix(signal))
    rownames(mat) <- names(genes[index])
    
    mat
  }
  
  slcr_list <- lapply(
    seq_along(slcr_promoters),
    function(i) metagene_4reps(i, slcr_promoters)
  )
  
  lcr_list <- lapply(
    seq_along(lcr_promoters),
    function(i) metagene_4reps(i, lcr_promoters)
  )
  
  slcr_mat <- do.call(rbind, slcr_list)
  lcr_mat <- do.call(rbind, lcr_list)
  
  ############################
  # Statistics
  ############################
  
  calculate_stats <- function(mat, group_name) {
    
    means <- colMeans(mat, na.rm = TRUE)
    
    sds <- apply(
      mat,
      2,
      sd,
      na.rm = TRUE
    )
    
    ses <- sds / sqrt(nrow(mat))
    
    data.frame(
      Position = seq_len(ncol(mat)),
      RelPos = seq_len(ncol(mat)) - upstream,
      Mean = means,
      SE = ses,
      Group = group_name,
      N_genes = nrow(mat)
    )
  }
  
  plot_data <- bind_rows(
    calculate_stats(slcr_mat, "SLCRs"),
    calculate_stats(lcr_mat, "LCRs")
  )
  
  
############################
  # Plot
############################
  ############################
  # Plot
  ############################
  
  colors <- c(
    "SLCRs" = "#E8893C",
    "LCRs" = "#4F9FD3"
  )
  
  if (is.null(title)) {
    title <- paste0(mark_name, " Enrichment Around lncRNA Promoters")
  }
  
  p <- ggplot(
    plot_data,
    aes(
      x = RelPos,
      y = Mean,
      color = Group,
      fill = Group
    )
  ) +
    
    geom_ribbon(
      aes(
        ymin = Mean - SE,
        ymax = Mean + SE
      ),
      alpha = 0.2,
      color = NA
    ) +
    
    geom_line(linewidth = 1.5) +
    
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      linewidth = 1
    ) +
    
    scale_color_manual(
      values = colors,
      name = "lncRNA Category"
    ) +
    
    scale_fill_manual(
      values = colors,
      guide = "none"
    ) +
    
    scale_x_continuous(
      limits = c(-upstream, downstream),
      breaks = x_breaks,
      labels = x_labels
    ) +
    
    labs(
      title = title,
      x = "Position relative to TSS (bp)",
      y = paste0(mark_name, " Signal (RPM)")
    ) +
    
    theme_bw(base_size = 18) +
    
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 24
      ),
      
      axis.title.x = element_text(
        face = "bold",
        size = 22
      ),
      
      axis.title.y = element_text(
        face = "bold",
        size = 22
      ),
      
      axis.text.x = element_text(
        face = "bold",
        size = 18
      ),
      
      axis.text.y = element_text(
        face = "bold",
        size = 18
      ),
      
      legend.position = "bottom",
      
      legend.title = element_text(
        face = "bold",
        size = 20
      ),
      
      legend.text = element_text(
        face = "bold",
        size = 18
      ),
      
      strip.text = element_text(
        face = "bold",
        size = 18
      ),
      
      plot.caption = element_text(
        face = "bold",
        size = 16
      ),
      
      panel.grid.minor = element_blank(),
      
      plot.margin = margin(20, 20, 20, 20)
    )
  
  ############################
  # Save
  ############################
  
  if (!is.null(output_prefix)) {
    
    ggsave(
      paste0(output_prefix, ".png"),
      p,
      width = 12,
      height = 8,
      dpi = 300
    )
    
    ggsave(
      paste0(output_prefix, ".svg"),
      p,
      width = 12,
      height = 8
    )
  }
  
  return(list(
    plot = p,
    data = plot_data,
    slcr_matrix = slcr_mat,
    lcr_matrix = lcr_mat
  ))
}  



create_histone_metagene_plot(
  mark_name = "H3K4",
  slcr_genes = slcr_lncrna_gr,
  lcr_genes = lcr_lncrna_gr,
  upstream = 2000,
  downstream = 2000,
  x_breaks = c(-2000,-1000,0,1000,2000),
  x_labels = c("-2 kb","-1 kb","TSS","+1 kb","+2 kb"),
  output_prefix = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/h3k4_lncrna"
)

create_histone_metagene_plot(
  mark_name = "H3K36",
  slcr_genes = slcr_lncrna_gr,
  lcr_genes = lcr_lncrna_gr,
  upstream = 2000,
  downstream = 10000,
  x_breaks = c(-2000,-1000,0,5000,10000),
  x_labels = c("-2 kb","-1 kb","TSS","+5 kb","+10 kb"),
  output_prefix = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/h3k36_lncrna"
)

create_histone_metagene_plot(
  mark_name = "H3K27",
  slcr_genes = slcr_lncrna_gr,
  lcr_genes = lcr_lncrna_gr,
  upstream = 2000,
  downstream = 5000,
  x_breaks = c(-2000,-1000,0,5000),
  x_labels = c("-2 kb","-1 kb","TSS","+5 kb"),
  output_prefix = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/h3k27_lncrna"
)
# PCG part

slcr_pcg <- slcrs %>% select("ID_pcg", "chr_pcg", "start_pcg", "end_pcg", "strand_pcg", "expression_category")
lcr_pcg <- lcrs %>% select("ID_pcg", "chr_pcg", "start_pcg", "end_pcg","strand_pcg", "expression_category")

slcr_pos <- slcr_pcg %>% filter(expression_category == "SLCR_POS")
lcr_pos <- lcr_pcg %>% filter(expression_category == "LCR_POS")
slcr_neg <- slcr_pcg %>% filter(expression_category == "SLCR_NEG")
lcr_neg <- lcr_pcg %>% filter(expression_category == "LCR_NEG")

pcg_pos <- bind_rows(slcr_pos, lcr_pos)
pcg_neg <- bind_rows(slcr_neg, lcr_neg)

# PCG function
create_pcg_metagene_plot <- function(
    mark_name,
    pcg_pos_gr,
    pcg_neg_gr,
    upstream = 2000,
    downstream = 10000,
    x_breaks = c(-2000, -1000, 0, 5000, 10000),
    x_labels = c("-2 kb", "-1 kb", "TSS", "+5 kb", "+10 kb"),
    output_prefix = NULL
) {
  
  ############################
  # Load coverage objects
  ############################
  
  load(paste0(mark_name, "_X1_rpm.RData"))
  load(paste0(mark_name, "_X2_rpm.RData"))
  load(paste0(mark_name, "_X3_rpm.RData"))
  load(paste0(mark_name, "_X4_rpm.RData"))
  
  cov1 <- get(paste0(mark_name, "_X1_rpm"))
  cov2 <- get(paste0(mark_name, "_X2_rpm"))
  cov3 <- get(paste0(mark_name, "_X3_rpm"))
  cov4 <- get(paste0(mark_name, "_X4_rpm"))
  
  ############################
  # Promoters
  ############################
  
  pos_promoters <- promoters(
    pcg_pos_gr,
    upstream = upstream,
    downstream = downstream
  )
  
  neg_promoters <- promoters(
    pcg_neg_gr,
    upstream = upstream,
    downstream = downstream
  )
  
  ############################
  # Metagene extraction
  ############################
  
  metagene_4reps <- function(index, genes) {
    
    ch <- as.character(seqnames(genes[index]))
    
    r1 <- as.numeric(Views(cov1[ch][[1]], ranges(genes[index]))[[1]])
    r2 <- as.numeric(Views(cov2[ch][[1]], ranges(genes[index]))[[1]])
    r3 <- as.numeric(Views(cov3[ch][[1]], ranges(genes[index]))[[1]])
    r4 <- as.numeric(Views(cov4[ch][[1]], ranges(genes[index]))[[1]])
    
    if (as.character(strand(genes[index])) == "-") {
      r1 <- rev(r1)
      r2 <- rev(r2)
      r3 <- rev(r3)
      r4 <- rev(r4)
    }
    
    signal <- (r1 + r2 + r3 + r4) / 4
    
    mat <- t(matrix(signal))
    rownames(mat) <- names(genes[index])
    
    mat
  }
  
  pos_list <- lapply(
    seq_along(pos_promoters),
    function(i) metagene_4reps(i, pos_promoters)
  )
  
  neg_list <- lapply(
    seq_along(neg_promoters),
    function(i) metagene_4reps(i, neg_promoters)
  )
  
  pos_mat <- do.call(rbind, pos_list)
  neg_mat <- do.call(rbind, neg_list)
  
  ############################
  # Statistics
  ############################
  
  calculate_stats <- function(mat, group_name) {
    
    means <- colMeans(mat, na.rm = TRUE)
    
    sds <- apply(
      mat,
      2,
      sd,
      na.rm = TRUE
    )
    
    ses <- sds / sqrt(nrow(mat))
    
    data.frame(
      Position = seq_len(ncol(mat)),
      RelPos = seq_len(ncol(mat)) - upstream,
      Mean = means,
      SE = ses,
      Group = group_name,
      N_genes = nrow(mat)
    )
  }
  
  plot_data <- bind_rows(
    calculate_stats(pos_mat, "PCG Positive"),
    calculate_stats(neg_mat, "PCG Negative")
  )
  
  ############################
  # Plot
  ############################
  
  colors <- c(
    "PCG Positive" = "#4A4A4A",
    "PCG Negative" = "#8C8C8C"
  )
  
  p <- ggplot(
    plot_data,
    aes(
      x = RelPos,
      y = Mean,
      color = Group,
      fill = Group
    )
  ) +
    
    geom_ribbon(
      aes(
        ymin = Mean - SE,
        ymax = Mean + SE
      ),
      alpha = 0.2,
      color = NA
    ) +
    
    geom_line(linewidth = 1.5) +
    
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      linewidth = 1
    ) +
    
    scale_color_manual(
      values = colors,
      name = "PCG Category"
    ) +
    
    scale_fill_manual(
      values = colors,
      guide = "none"
    ) +
    
    scale_x_continuous(
      limits = c(-upstream, downstream),
      breaks = x_breaks,
      labels = x_labels
    ) +
    
    labs(
      title = paste0(mark_name, " Enrichment Around PCG Promoters"),
      x = "Position relative to TSS (bp)",
      y = paste0(mark_name, " Signal (RPM)")
    ) +
    
    theme_bw(base_size = 18) +
    
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 26
      ),
      axis.title = element_text(
        size = 22,
        face = "bold"
      ),
      axis.text = element_text(
        size = 18,
        face = "bold"
      ),
      legend.position = "bottom",
      legend.title = element_text(
        size = 22,
        face = "bold"
      ),
      legend.text = element_text(
        size = 20,
        face = "bold"
      )
    )
  
  print(p)
  
  ############################
  # Save
  ############################
  
  if (!is.null(output_prefix)) {
    
    ggsave(
      paste0(output_prefix, ".png"),
      p,
      width = 12,
      height = 8,
      dpi = 300
    )
    
    ggsave(
      paste0(output_prefix, ".svg"),
      p,
      width = 12,
      height = 8
    )
  }
  
  return(
    list(
      plot = p,
      data = plot_data,
      pos_matrix = pos_mat,
      neg_matrix = neg_mat
    )
  )
}

create_pcg_metagene_plot(
  mark_name = "H3K4",
  pcg_pos_gr = pcg_pos_gr,
  pcg_neg_gr = pcg_neg_gr,
  upstream = 2000,
  downstream = 2000,
  x_breaks = c(-2000,-1000,0,1000,2000),
  x_labels = c("-2 kb","-1 kb","TSS","+1 kb","+2 kb"),
  output_prefix = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/h3k4_pcg"
)

create_pcg_metagene_plot(
  mark_name = "H3K36",
  pcg_pos_gr = pcg_pos_gr,
  pcg_neg_gr = pcg_neg_gr,
  upstream = 2000,
  downstream = 10000,
  x_breaks = c(-2000,-1000,0,5000,10000),
  x_labels = c("-2 kb","-1 kb","TSS","+5 kb","+10 kb"),
  output_prefix = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/h3k36_pcg"
)

create_pcg_metagene_plot(
  mark_name = "H3K27",
  pcg_pos_gr = pcg_pos_gr,
  pcg_neg_gr = pcg_neg_gr,
  upstream = 2000,
  downstream = 5000,
  x_breaks = c(-2000,-1000,0,5000),
  x_labels = c("-2 kb","-1 kb","TSS","+5 kb"),
  output_prefix = "/home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/remade_plots/new/h3k27_pcg"
)