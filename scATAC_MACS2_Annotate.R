##This script generates peaks using MACS2 and Annotates them to genes of my interest using Homer 

generate_peaks <- function(lncrna_pcg_distance_dir, lncrna_pcg_filename, output_lncrna_file, output_pcg_file){
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(stringr)
  # Reading the pairwise distance file 
  setwd(lncrna_pcg_distance_dir)
  lncrna_pcg_file <- file.path(lncrna_pcg_distance_dir, lncrna_pcg_filename)
  lncrna_pcg <- fread(lncrna_pcg_file)  
  lncrna_pcg <- as.data.frame(lncrna_pcg)
  # Subsetting into lncrna and pcg 
  lncrna <- lncrna_pcg %>% dplyr::select(chr_lncrna, start_lncrna, end_lncrna, strand_lncrna, ID_lncrna)
  pcg <- lncrna_pcg %>% dplyr::select(chr_pcg, start_pcg, end_pcg, strand_pcg, ID_pcg)
  
  # Writing bed files
  write.table(lncrna, file = "lncrna_temp.bed", quote = FALSE, sep = "\t", row.names = FALSE, col.names = FALSE)
  write.table(pcg, file = "pcg_temp.bed", quote = FALSE, sep = "\t", row.names = FALSE, col.names = FALSE)
  
  ##### ----- System run for MACS2 Peak calling ----####
  macs2_system_run <- function(fragments_file, genes_file, outdir){
    # Create output directory
    system(paste("mkdir -p", outdir))
    macs2_path <- "/home/dell/.conda/envs/macs2/bin/macs2"
    # intersecting with the fragments file
    system(paste("bedtools intersect -a", fragments_file, "-b", genes_file, "-wa -wb >", 
                 file.path(outdir, "fragments_with_genes_info.bed")))
    # Storing a clean file for macs2
    system(paste("awk '{print $1\"\\t\"$2\"\\t\"$3}'", 
                 file.path(outdir, "fragments_with_genes_info.bed"), ">", 
                 file.path(outdir, "fragments_for_macs2.bed")))
    # Running macs2 call peaks - run in one command with conda
    system(paste(macs2_path, "callpeak -t", 
                 file.path(outdir, "fragments_for_macs2.bed"), 
                 "-f BED -n peaks_in_gene_regions --nomodel --shift 0 --extsize 200 -q 0.05 --outdir", 
                 outdir, "--keep-dup all"))
  }
  
  fragments <- "/home/dell/Desktop/Kirthana/post-thesis/Data/epi_multiome_10X/10k_PBMC_Multiome_nextgem_Chromium_X_atac_fragments.tsv.gz"
  genes <- file.path(lncrna_pcg_distance_dir, "lncrna_temp.bed")
  outdir <- file.path(lncrna_pcg_distance_dir, "macs2_results_lncrna")
  print("MACS2 for lncRNA running")
  macs2_system_run(fragments, genes, outdir)
  
  genes <- file.path(lncrna_pcg_distance_dir, "pcg_temp.bed")
  outdir <- file.path(lncrna_pcg_distance_dir, "macs2_results_pcg")
  print("MACS2 for PcG running")
  macs2_system_run(fragments, genes, outdir)
  
  ##----- Annotate Peaks to Genes -----###
  # Preparing the gtf files for running annotate peaks 
  # Read the GTF file
  full_gtf <- read.delim("~/Desktop/Kirthana/post-thesis/Data/epi_multiome_10X/gencode.v32.primary_assembly.annotation.gtf.gz", 
                         header = FALSE, 
                         comment.char = "#")
  
  colnames(full_gtf) <- c("chr", "source", "feature_type", "start", "end", "score", "strand", "frame", "attributes")
  
  full_gtf <- full_gtf %>%
    separate_rows(attributes, sep = ";\\s*") %>%
    mutate(attributes = str_trim(attributes)) %>%
    filter(str_detect(attributes, "^gene_id")) %>%
    mutate(gene_id = str_remove(attributes, "^gene_id\\s+"),
           gene_id = str_remove(gene_id, "\"$"),
           gene_id = str_remove(gene_id, "^\"+"),
           gene_id = str_remove(gene_id, "\\..*$")) %>% 
    select(chr, source, feature_type, start, end, score, strand, frame, gene_id, attributes) %>%
    distinct() 
  
  # Assuming lncrna and pcg are dataframes with gene_id columns (without version numbers)
  # Subsetting lncrna and pcg using gene_id
  lncrna_gtf <- full_gtf %>%
    inner_join(lncrna, by = c("gene_id" = "ID_lncrna"))
  n <- unique(lncrna_gtf$gene_id)
  pcg_gtf <- full_gtf %>%
    inner_join(pcg, by = c("gene_id" = "ID_pcg"))
  lncrna_gtf <- lncrna_gtf %>% select(-c(gene_id,chr_lncrna, start_lncrna, end_lncrna, strand_lncrna))
  pcg_gtf <- pcg_gtf %>% select(-c(gene_id,chr_pcg, start_pcg, end_pcg, strand_pcg))
  
  
  print(dim(pcg_gtf))
  print(dim(lncrna_gtf))
  
  # Write the GTF files in proper GTF format
  write.table(lncrna_gtf[, 1:9],  # Only the first 9 columns (standard GTF format)
              file = "lncrna_annotations.gtf", 
              sep = "\t", 
              quote = FALSE, 
              row.names = FALSE, 
              col.names = FALSE)
  
  write.table(pcg_gtf[, 1:9],  # Only the first 9 columns (standard GTF format)
              file = "pcg_annotations.gtf", 
              sep = "\t", 
              quote = FALSE, 
              row.names = FALSE, 
              col.names = FALSE)
  
  annotate_peaks <- function(peak_file, genome, gene_file, out_file){
    # The peak file is the narrowPeak file
    system(paste("annotatePeaks.pl", peak_file, genome, "-gff", gene_file, ">", out_file))
  }
  
  # Accessing annotate peaks 
  ## lncrna run
  peak_file <- file.path(lncrna_pcg_distance_dir, "macs2_results_lncrna", "peaks_in_gene_regions_peaks.narrowPeak")
  gene_file <- file.path(lncrna_pcg_distance_dir, "lncrna_annotations.gtf")
  out_file <- file.path(lncrna_pcg_distance_dir, "lncrna_peaks_genes_annotations.txt")
  print("Annotate Peaks for lncRNA Running")
  annotate_peaks(peak_file, "hg38", gene_file, out_file)
  
  ## pcg run 
  peak_file <- file.path(lncrna_pcg_distance_dir, "macs2_results_pcg", "peaks_in_gene_regions_peaks.narrowPeak")
  gene_file <- file.path(lncrna_pcg_distance_dir, "pcg_annotations.gtf")
  out_file <- file.path(lncrna_pcg_distance_dir, "pcg_peaks_genes_annotations.txt")
  print("Annotate Peaks for PcG Running")
  annotate_peaks(peak_file, "hg38", gene_file, out_file)
  lncrna_data <- read.delim("lncrna_peaks_genes_annotations.txt")
  write.csv(lncrna_data, "lncrna_peaks_genes_annotations.csv", row.names = FALSE)
  
  pcg_data <- read.delim("pcg_peaks_genes_annotations.txt")  
  write.csv(pcg_data, "pcg_peaks_genes_annotations.csv", row.names = FALSE)
  
  print("Taking Highest Peak Score, After GeneID grouping")
  ## Taking only the most significant peak-gene associatins based on score 
  lncrna_peaks_genes <- fread("lncrna_peaks_genes_annotations.csv")
  pcg_peaks_genes <- fread("pcg_peaks_genes_annotations.csv")
  colnames(lncrna_peaks_genes)[1] <- "Peak_ID"
  colnames(pcg_peaks_genes)[1] <- "Peak_ID"
  
  #Filtering for max peak score based on the geneID grouping 
  lncrna_peaks_genes_filtered <- lncrna_peaks_genes %>%
    group_by(Nearest.PromoterID) %>%
    slice(which.max(Peak.Score)) %>%
    ungroup()
  pcg_peaks_genes_filtered <- pcg_peaks_genes %>%
    group_by(Nearest.PromoterID) %>%
    slice(which.max(Peak.Score)) %>%
    ungroup()
  
  lncrna_peaks_genes_filtered <- lncrna_peaks_genes_filtered %>% 
    mutate(gene_id = str_remove(Nearest.PromoterID, "^gene_id\\s+"),
           gene_id = str_remove(gene_id, "\"$"),
           gene_id = str_remove(gene_id, "^\"+"),
           gene_id = str_remove(gene_id, "\\..*$"))
  
  pcg_peaks_genes_filtered <- pcg_peaks_genes_filtered %>% 
    mutate(gene_id = str_remove(Nearest.PromoterID, "^gene_id\\s+"),
           gene_id = str_remove(gene_id, "\"$"),
           gene_id = str_remove(gene_id, "^\"+"),
           gene_id = str_remove(gene_id, "\\..*$"))
  
  lncrna_peaks_genes_filtered <- lncrna_peaks_genes_filtered %>% select(Chr, Start, End, Strand, Peak_ID, gene_id)
  pcg_peaks_genes_filtered <- pcg_peaks_genes_filtered %>% select(Chr, Start, End, Strand, Peak_ID, gene_id)
  
  fwrite(lncrna_peaks_genes_filtered, output_lncrna_file)
  fwrite(pcg_peaks_genes_filtered, output_pcg_file)
  message("Output lncRNA peak-gene annotation saved to:", output_lncrna_file)
  message("Output PcG peak-gene annotation saved to:", output_pcg_file)
  print("Pipeline run till peak calling etc")
  
  ## Rejoining with original dataframe after peaks and counts are done
  
}