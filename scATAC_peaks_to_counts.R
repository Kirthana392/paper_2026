distance_peaks_to_counts <- function(atac_counts_dir, atac_counts_filename,
                                     lncrna_pcg_dir, lncrna_pcg_filename,
                                     lncrna_peaks_genes_file, pcg_peaks_genes_file,
                                     output_peaks_counts_file){
  
  library(data.table)
  library(dplyr)
  library(tidyr)
  
  setwd(lncrna_pcg_dir)
  
  # Reading the files 
  atac_counts_file <- file.path(atac_counts_dir, atac_counts_filename)
  atac_peak_counts <- fread(atac_counts_file)
  lncrna_pcg_dist_file <- file.path(lncrna_pcg_dir, lncrna_pcg_filename)
  lncrna_pcg <- fread(lncrna_pcg_dist_file)
  lncrna_peaks_genes <- fread(lncrna_peaks_genes_file)
  pcg_peaks_genes <- fread(pcg_peaks_genes_file)
  
  atac_peak_counts <- atac_peak_counts %>%
           mutate(Counts = apply(select(., 2:ncol(.)), 1, paste, collapse = ","))
  # First joining lncRNA and PcG files to their original distance dataframe
  lncrna_pcg_peaks_genes <- lncrna_pcg %>%
    inner_join(lncrna_peaks_genes, by = c("ID_lncrna" = "gene_id"), suffix = c("", "_l")) %>%
    inner_join(pcg_peaks_genes, by = c("ID_pcg" = "gene_id"), suffix = c("", "_p"))
  
  print(dim(lncrna_pcg_peaks_genes))
  print(colnames(lncrna_pcg_peaks_genes))
  
  # Create temporary bed files for intersection (coordinates only)
  write_temp_bed_files <- function(peaks_df, suffix) {
    # Prepare peak coordinates from peaks_genes files
    peaks_bed <- peaks_df %>%
      select(Chr, Start, End, Peak_ID) %>%
      distinct() %>%
      mutate(Start = as.integer(Start), End = as.integer(End))
    
    # Prepare counts coordinates - KEEP ONLY COORDINATES, no counts
    counts_bed <- atac_peak_counts %>%
      separate(Peak, into = c("Chr", "Start", "End"), sep = "-", remove = FALSE) %>%
      mutate(Start = as.integer(Start), End = as.integer(End)) %>%
      select(Chr, Start, End, Peak)  # Only coordinates and Peak ID
    
    # Write temporary files
    peaks_file <- paste0("temp_peaks_", suffix, ".bed")
    counts_file <- paste0("temp_counts_", suffix, ".bed")
    output_file <- paste0("temp_intersected_", suffix, ".bed")
    
    write.table(peaks_bed, peaks_file, sep = "\t", quote = FALSE, 
                row.names = FALSE, col.names = FALSE)
    write.table(counts_bed, counts_file, sep = "\t", quote = FALSE, 
                row.names = FALSE, col.names = FALSE)
    
    # Use bedtools intersect with -wa -wb to get intersecting coordinates
    system(paste("bedtools intersect -a", peaks_file, "-b", counts_file, 
                 "-wa -wb >", output_file))
    
    # Read intersected results - only coordinates
    if (file.exists(output_file) && file.size(output_file) > 0) {
      intersected <- fread(output_file, header = FALSE)
      
      # Check number of columns and assign names accordingly
      if (ncol(intersected) == 8) {
        colnames(intersected) <- c("Chr_peak", "Start_peak", "End_peak", "Peak_ID",
                                   "Chr_count", "Start_count", "End_count", "Peak_coord")
        
        # Extract the matched peak coordinates
        matched_peaks <- intersected %>%
          select(Peak_ID, Peak_coord) %>%
          distinct()
        
      } else {
        warning(paste("Unexpected number of columns in intersected file:", ncol(intersected)))
        matched_peaks <- data.frame(Peak_ID = character(), Peak_coord = character())
      }
    } else {
      warning(paste("No intersections found for", suffix))
      matched_peaks <- data.frame(Peak_ID = character(), Peak_coord = character())
    }
    
    # Clean up temporary files
    if (file.exists(peaks_file)) file.remove(peaks_file)
    if (file.exists(counts_file)) file.remove(counts_file)
    if (file.exists(output_file)) file.remove(output_file)
    
    return(matched_peaks)
  }
  
  # Find intersecting peaks for lncRNA and pcg
  lncrna_matched <- write_temp_bed_files(lncrna_peaks_genes, "lncrna")
  pcg_matched <- write_temp_bed_files(pcg_peaks_genes, "pcg")
  
  print(paste("lncRNA matched peaks:", nrow(lncrna_matched)))
  print(paste("pcg matched peaks:", nrow(pcg_matched)))
  
  # Now join back with the original counts data using the matched coordinates
  # Prepare the original counts data with all counts columns
  atac_peak_counts_full <- atac_peak_counts
  
  # Join the matched coordinates with original counts
  if (nrow(lncrna_matched) > 0) {
    lncrna_with_counts <- lncrna_matched %>%
      left_join(atac_peak_counts_full, by = c("Peak_coord" = "Peak")) %>%
      select(Peak_ID, Counts = Peak_coord)  # We'll get counts later
    
    # For lncRNA: join matched coordinates first, then get counts
    lncrna_pcg_peaks_counts <- lncrna_pcg_peaks_genes %>%
      left_join(lncrna_matched, by = c("Peak_ID" = "Peak_ID")) %>%
      rename(Peak_coord_l = Peak_coord) ###
  } else {
    lncrna_pcg_peaks_counts <- lncrna_pcg_peaks_genes %>%
      mutate(Peak_coord_l = NA_character_)
  }
  
  if (nrow(pcg_matched) > 0) {
    lncrna_pcg_peaks_counts <- lncrna_pcg_peaks_counts %>%
      left_join(pcg_matched, by = c("Peak_ID_p" = "Peak_ID")) %>%
      rename(Peak_coord_p = Peak_coord) ###
  } else {
    lncrna_pcg_peaks_counts <- lncrna_pcg_peaks_counts %>%
      mutate(Peak_coord_p = NA_character_)
  }
  
  # Now join with the full counts data using the matched coordinates
  lncrna_pcg_peaks_counts <- lncrna_pcg_peaks_counts %>%
    left_join(atac_peak_counts_full, by = c("Peak_coord_l" = "Peak")) %>%
    rename(Counts_l = Counts) %>%  # Using coordinate as placeholder
    
    left_join(atac_peak_counts_full, by = c("Peak_coord_p" = "Peak")) %>%
    rename(Counts_p = Counts)      # Using coordinate as placeholder
  
  # Create proper coordinate strings for output
  lncrna_pcg_peaks_counts <- lncrna_pcg_peaks_counts %>%
    mutate(
      atac_l = ifelse(!is.na(Peak_ID), 
                     paste(chr_lncrna, start_lncrna, end_lncrna, sep = "-"), 
                     NA_character_),
      atac_p = ifelse(!is.na(Peak_ID_p), 
                     paste(chr_pcg, start_pcg, end_pcg, sep = "-"), 
                     NA_character_)
    )
  
  # Select final columns - adjust based on actual column names
  # Keep all count columns from the original ATAC counts
  final_output <- lncrna_pcg_peaks_counts
  
  # If you want to keep all count columns separately:
  # They will be named with .x and .y suffixes from the joins
  # Or you can select specific columns:
  final_output <- final_output %>% 
    select(any_of(c("chr_lncrna", "start_lncrna", "end_lncrna", "ID_lncrna",
                   "chr_pcg", "start_pcg", "end_pcg", "ID_pcg", "min_dist", "Log_dist")),
           atac_l, atac_p, 
           contains("Counts_l"), contains("Counts_p"))
  
  final_output <- final_output %>%
  filter(
    # Check for NA values
    !is.na(Counts_l), !is.na(Counts_p),
    # Check for empty strings
    Counts_l != "", Counts_p != "",
    # Check for whitespace-only strings
    !grepl("^\\s*$", Counts_l),
    !grepl("^\\s*$", Counts_p)
  )
  fwrite(final_output, output_peaks_counts_file)
  message("Peaks and Counts distance table written to:", output_peaks_counts_file)
  
  return(final_output)
}
