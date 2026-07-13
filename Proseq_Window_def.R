# Proseq pre-processing can be found in proseq.sh
# This is for pausing index calculation 
# Full gene body reads
library(data.table)
library(dplyr)

# Making Tag Directories 
# Making tag directories using homer of the .bam files 
system(paste("PATH=$PATH:/home/msc/Kirthana_2024/post-thesis/groseq/homer/.//bin/"))

#Writing a function to run all at once
# Writing a function to run all 
srr_ids <- c("SRR6727862",
             "SRR6727864",
             "SRR6727866",
             "SRR6727868",
             "SRR6727870",
             "SRR6727872",
             "SRR6727874",
             "SRR6727876",
             "SRR6727878",
             "SRR6727880",
             "SRR6727882"
)

make_homer_tagdirs <- function(srr_ids, homer_path = "/home/msc/Kirthana_2024/post-thesis/groseq/homer/bin", genome = "hg38"){
  # Defining the maketagdir location
  makeTagDirectory <- file.path(homer_path, "makeTagDirectory")
  for (srr in srr_ids){
    bam <- file.path(
      paste0(srr, "_out"),
      paste0(srr, "_dedup_QC.sort.bam")
    )
    tagdir <- paste0(srr, "_TagDir")
    
    cmd <- paste(
      makeTagDirectory,
      tagdir,
      "-genome", genome,
      "checkGC",
      "-format sam",
      "-tbp 1",
      "-keepOne",
      bam
    )
    message("Running: ", cmd)
    system(cmd)
  }
}
make_homer_tagdirs(srr_ids)


# Annotating full gene body reads (TSS + 500 to TES)
df <- fread("lcr_nearest_full.csv")
lncrna_pairs <- df %>% select("chr_lncrna", "start_lncrna", "end_lncrna", "strand_lncrna", "ID_lncrna")
pcg_pairs <- df %>% select("chr_pcg", "start_pcg", "end_pcg", "strand_pcg","ID_pcg")

df <- fread("slcr_nearest_full.csv")
lncrna_pairs <- df %>% select("chr_lncrna", "start_lncrna", "end_lncrna", "strand_lncrna", "ID_lncrna")
pcg_pairs <- df %>% select("chr_pcg", "start_pcg", "end_pcg", "strand_pcg","ID_pcg")

# Gene Body Window Definition Function
window_func <- function(df,
                        start_col,
                        end_col,
                        strand_col) {
  
  df %>%
    mutate(
      
      # Strand-aware gene body:
      # + strand : TSS+500 → TES
      # - strand : TES-500 → TSS
      
      win_start = ifelse(
        .data[[strand_col]] == "+",
        .data[[start_col]] + 500,
        .data[[start_col]]
      ),
      
      win_end = ifelse(
        .data[[strand_col]] == "+",
        .data[[end_col]],
        .data[[end_col]] - 500
      )
    )
}

# GB function

run_homer_pipeline <- function(
    input_csv,
    prefix,                  # "slcr" or "lcr"
    tagdirs,
    genome = "hg38",
    homer_path = "/home/msc/Kirthana_2024/post-thesis/groseq/homer/bin"
) {
  
  # Read dataframe
  df <- fread(input_csv)
  
  # lncRNA BED

  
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
    start_col = "start_lncrna",
    end_col = "end_lncrna",
    strand_col = "strand_lncrna"
  )
  
  lncrna_bed <- lncrna_pairs %>%
    select(chr_lncrna,
           win_start,
           win_end,
           ID_lncrna)
  
  lncrna_bed_file <- paste0("lncrna_gb_", prefix, ".bed")
  
  write.table(
    lncrna_bed,
    file = lncrna_bed_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )
  
  # PCG BED

  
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
    start_col = "start_pcg",
    end_col = "end_pcg",
    strand_col = "strand_pcg"
  )
  
  pcg_bed <- pcg_pairs %>%
    select(chr_pcg,
           win_start,
           win_end,
           ID_pcg)
  
  pcg_bed_file <- paste0("pcg_gb_", prefix, ".bed")
  
  write.table(
    pcg_bed,
    file = pcg_bed_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )
  
  # Homer peaks
  
  annotatepeaks <- file.path(homer_path, "annotatePeaks.pl")
  
  lncrna_out <- paste0("lncrna_gb_", prefix, "_raw_counts.csv")
  
  pcg_out <- paste0("pcg_gb_", prefix, "_raw_counts.csv")
  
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
  
  cat("Pipeline completed for:", prefix, "\n")
}

# Running the function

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

# Run for SLCR
run_homer_pipeline(
  input_csv = "slcr_nearest_full.csv",
  prefix = "slcr",
  tagdirs = tagdirs
)

# Run for LCR
run_homer_pipeline(
  input_csv = "lcr_nearest_full.csv",
  prefix = "lcr",
  tagdirs = tagdirs
)

# Annotating peaks within 1kb of the TSS
# Start TSS - 500 to TSS + 500

df <- fread("lcr_nearest_full.csv")
lncrna_pairs <- df %>% select("chr_lncrna", "start_lncrna", "end_lncrna","strand_lncrna", "ID_lncrna")
pcg_pairs <- df %>% select("chr_pcg", "start_pcg", "end_pcg","strand_pcg", "ID_pcg")

df <- fread("slcr_nearest_full.csv")
lncrna_pairs <- df %>% select("chr_lncrna", "start_lncrna", "end_lncrna", "strand_lncrna", "ID_lncrna")
pcg_pairs <- df %>% select("chr_pcg", "start_pcg", "end_pcg", "strand_pcg","ID_pcg")


window_func <- function(df,
                        chr_col,
                        start_col,
                        end_col,
                        strand_col,
                        upstream = 500,
                        downstream = 500) {
  
  df %>%
    mutate(
      # Define TSS based on strand
      TSS = ifelse(
        .data[[strand_col]] == "+",
        .data[[start_col]],
        .data[[end_col]]
      ),
      
      # Create strand-aware TSS window
      TSS_start = pmax(TSS - upstream, 0),
      TSS_end   = TSS + downstream
    ) %>%
    
    select(
      all_of(chr_col),
      TSS_start,
      TSS_end,
      all_of(name_col),
      all_of(strand_col)
    )
}

## TSS function
run_homer_pipeline <- function(
    input_csv,
    prefix,                  # "slcr" or "lcr"
    tagdirs,
    genome = "hg38",
    homer_path = "/home/msc/Kirthana_2024/post-thesis/groseq/homer/bin"
) {
  
  # Read dataframe
  df <- fread(input_csv)
  
  # lncRNA BED
  
  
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
    chr_col = "chr_lncrna",
    start_col = "start_lncrna",
    end_col = "end_lncrna",
    strand_col = "strand_lncrna"
  )
  
  lncrna_bed <- lncrna_pairs %>%
    select(chr_lncrna,
           TSS_start,
           TSS_end,
           ID_lncrna)
  
  lncrna_bed_file <- paste0("lncrna_tss_", prefix, ".bed")
  
  write.table(
    lncrna_bed,
    file = lncrna_bed_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )
  
  # PCG BED
  
  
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
    chr_col = "chr_pcg",
    start_col = "start_pcg",
    end_col = "end_pcg",
    strand_col = "strand_pcg"
  )
  
  pcg_bed <- pcg_pairs %>%
    select(chr_pcg,
           TSS_start,
           TSS_end,
           ID_pcg)
  
  pcg_bed_file <- paste0("pcg_tss_", prefix, ".bed")
  
  write.table(
    pcg_bed,
    file = pcg_bed_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )
  
  # Homer peaks
  
  annotatepeaks <- file.path(homer_path, "annotatePeaks.pl")
  
  lncrna_out <- paste0("lncrna_tss_", prefix, "_raw_counts.csv")
  
  pcg_out <- paste0("pcg_tss_", prefix, "_raw_counts.csv")
  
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
  
  cat("Pipeline completed for:", prefix, "\n")
}

## Running the TSS command
run_homer_pipeline(
  input_csv = "slcr_nearest_full.csv",
  prefix = "slcr",
  tagdirs = tagdirs
)

# Run for LCR
run_homer_pipeline(
  input_csv = "lcr_nearest_full.csv",
  prefix = "lcr",
  tagdirs = tagdirs
)

# Next steps are Pausing_index_proseq_calc.R
