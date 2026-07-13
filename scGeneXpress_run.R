library(devtools)

#Install scGeneXpress from GitHub

install.packages("qlcMatrix")
BiocManager::install("scater", dependencies = T, ask = F, update = F) 
# scater required for installation - cairo, ggrastr
conda install -c conda-forge r-cairo -y
devtools::install_github("saschajung/scGeneXpress")
devtools::install("./scGeneXpress")

# running the package

#Installing dependencies
suppressPackageStartupMessages({
  library(data.table)
  library(stringr)
  require(foreach)
  require(parallel)
  require(doParallel)
  require(reshape2)
  require(tictoc)
  require(progressr)
  require(scuttle)
  require(Matrix)
  require(sctransform)
  require(LaplacesDemon) 
  library(Hmisc)
  library(dplyr)
})

library(scGeneXpress)

## Modifying the cleanData function in scGeneXpress (Low count rows are not removed)
original_cleanData <- scGeneXpress:::cleanData
dummy_cleanData <- function(data_counts, dir.name, file.id, nmads = 3) {
  print("SKIPPING cleaning step - using all cells and genes")
  
  # Minimal structure without filtering
  qcCells <- data.frame(
    sum = Matrix::colSums(data_counts),
    row.names = colnames(data_counts)
  )
  qcCells$log_umi <- log10(qcCells$sum)
  
  list(
    "Counts" = data_counts,
    "QCMetrics" = qcCells
  )
}
assignInNamespace("cleanData", dummy_cleanData, ns = "scGeneXpress")

# Running scGEX 
# Inputs are Raw counts (scRNAseq) and Metadata (cell type info)
setwd("/home/msc/Kirthana_2024/post-thesis/epi_multiome_results/scGeneXpress")
mtx <- fread("scrna_raw_counts_epi_multiome_10k_pbmcs.csv")
mtx <- as.data.frame(mtx)
rownames(mtx) <- mtx$gene_id
mtx <- mtx %>% select(-gene_id)
mtx <- as.matrix(mtx)

metadata <- fread("pbmc_10k_metadata.csv")
colnames(metadata) <- c("cell.id", "cell.type", "pred.score")
d <- "/home/msc/Kirthana_2024/post-thesis/epi_multiome_results/scGeneXpress/results_3" 
resName <- "pbmc_10k"

# Background path to the precompiled reference dataframe  
# This run used a refernece dataframe made within 
# Can use an external reference dataframe as well
run_scGeneXpress(data = mtx,
	    metadata = metadata,
            org="human",
            dir = d,
            file.name = resName,
            discretize = T,
            sig.frames = T,
            ncores=15,
            fixseed=1234)

# Pulling all the genes from all the files, and storing the binarization as a dataframe
# The files are stored cell-type specific 
setwd("/home/msc/Kirthana_2024/post-thesis/epi_multiome_results/scGeneXpress/results_3/Ref_pbmc_10k/sig_frames")
library(dplyr)
library(tidyr)

# Path to files
length(list.files("./")) 
files <- c(
  "B intermediate_sig_tbl.txt",
  "CD8 TEM_sig_tbl.txt",
  "B memory_sig_tbl.txt",
  "cDC2_sig_tbl.txt",
  "B naive_sig_tbl.txt",
  "gdT_sig_tbl.txt",
  "CD14 Mono_sig_tbl.txt",
  "HSPC_sig_tbl.txt",
  "CD16 Mono_sig_tbl.txt",
  "MAIT_sig_tbl.txt",
  "CD4 Naive_sig_tbl.txt",
  "NK_CD56bright_sig_tbl.txt",
  "NK_sig_tbl.txt",
  "CD4 TCM_sig_tbl.txt",
  "pDC_sig_tbl.txt",
  "CD4 TEM_sig_tbl.txt",
  "Plasmablast_sig_tbl.txt",
  "CD8 Naive_sig_tbl.txt",
  "Treg_sig_tbl.txt",
  "CD8 TCM_sig_tbl.txt"
)

# Initializing an empty list to store data

expr_data <- list()

# Each file to be processed 

for(file in files){
	if (file.exists(file)){	
		# READING FILE 
		data <- read.table(file, header = T, sep = "\t")
		#EXTRACTING GENE AND EXPRESSION COLUMNS
		subset_data <- data[, c("gene", "expr.level"), drop = F]
		#Removing file extention characters to name the columns 
		col_name <- gsub("_sig_tbl\\.txt$", "", file)
		col_name <- gsub(" ", "_", col_name) #replacing spaces with _
		#REnaming expr.level column to cell type
		names(subset_data)[2] <- col_name
		
		#Adding to list
		expr_data[[col_name]] <- subset_data
} else {
	warning(paste("FIle not found:", file))

	}

}

# Merging all dataframes
if (length(expr_data) > 0) {
  combined_df <- expr_data[[1]]
  
  # Merge with remaining dataframes
  for (i in 2:length(expr_data)) {
    combined_df <- full_join(combined_df, expr_data[[i]], by = "gene")
  } }
head(combined_df)
write.csv(combined_df, "scGeneXpress_full_expr_df.csv")

# Checking how many lncRNA and PCGs I have to proceed
# If the gene is not present in the scGEX low, med or high 
# Output :Absent
setwd("/home/msc/Kirthana_2024/post-thesis/epi_multiome_results/lncrna_pcg_closeby")
l <- fread("lncrna_gencode.bed")
p <- fread("pcg_gencode.bed")
setwd("/home/msc/Kirthana_2024/post-thesis/epi_multiome_results/scGeneXpress/results_3/Ref_pbmc_10k")

all_genes <- rbind(l,p)
#Finding the genes in all_genes that are not there in combined_df
absent_genes <- all_genes %>% 
  filter(!V5 %in% combined_df$gene)
other_cols <- colnames(combined_df)[colnames(combined_df) != "gene"]
# Add them to absent_genes and fill with "absent"
absent_genes[other_cols] <- "absent"

# rbind and save
setwd("/home/msc/Kirthana_2024/post-thesis/epi_multiome_results/lncrna_pcg_closeby")
fwrite(final_scrnaseq_disc_pbmc_10k, "scrnaseq_gex_disc_pbmc_10k_scgenexpress.csv")

# Dividing into SLCRs and LCRs 
scgex <- fread("scrnaseq_gex_disc_pbmc_10k_scgenexpress.csv")

# Creating a new column with majority 
# if >50% of columns are a value then put that value in the new column 

scgex <- scgex %>%
  mutate(across(-gene, ~ ifelse(. == "", NA_character_, .)))
scgex$majority_value <- apply(scgex[, -1], 1, function(row) {
	tab <- table(unlist(row))
	majority <- names(which.max(tab)) 
})

scgex$majority_value <- apply(scgex[, -1], 1, function(row) {
  # Remove NA values temporarily
  non_na_row <- row[!is.na(row)]
  
  # If all values are NA, return NA
  if (length(non_na_row) == 0) {
    return(NA_character_)
  }
  
  # Calculate majority using only non-NA values
  tab <- table(unlist(non_na_row))
  names(which.max(tab))
})

majority_counts <- scgex %>% 
	group_by(majority_value) %>%
	summarise(count = n()) %>%
	arrange(desc(count)) 

p <- ggplot(majority_counts, aes(x = factor(majority_value, levels = c("absent", "low", "medium", "high")), y = count)) +
  geom_bar(stat = "identity", fill = "steelblue", width = 0.7) +
  labs(
    title = "Counts of Discrete Expression Values (PBMC 10k cells)",
    x = "Expression Value",
    y = "Count"
  ) +
  theme_minimal()
ggsave("majority_barplot.png", plot = p, width = 10, height = 6, dpi = 300)

filter_scgex <- scgex %>% select(gene, majority_value)
silent_grp <- filter_scgex %>% filter(majority_value == "absent")
active_grp <- filter_scgex %>% filter(majority_value != "absent")

fwrite(scgex, "scrnaseq_gex_disc_pbmc_10k_scgenexpress_maj.csv")