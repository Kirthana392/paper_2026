# Mouse scRNA-seq 
### --- Annotating Cell types for mouse PBMCs ---
library(Seurat)
library(SingleR)
library(celldex)
library(ggplot2)
library(dplyr)


setwd("/home/msc/Kirthana_2024/post-thesis/epi_multiome_results/lncrna_pcg_closeby/mouse_scrnaseq")

# --- Load data ---
# Downloaded from: https://www.10xgenomics.com/datasets/5k_Mouse_PBMCs_5p_gem-x
# File: 5k_Mouse_PBMCs_5p_gem-x_count_filtered_feature_bc_matrix.h5 (GEX only; VDJ is a separate file, ignore for this)
counts <- Read10X_h5("5k_Mouse_PBMCs_5p_gem-x_5k_Mouse_PBMCs_5p_gem-x_count_sample_filtered_feature_bc_matrix.h5")

comb <- CreateSeuratObject(
  counts = counts,
  assay = "RNA",
  project = "mouse_pbmc_5k",
  min.cells = 3,
  min.features = 200
)

# --- QC ---
# Mouse mito genes are lowercase "mt-" (vs human "MT-")
comb[["percent.mt"]] <- PercentageFeatureSet(comb, pattern = "^mt-")

VlnPlot(comb, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

comb <- subset(
  comb,
  subset = nFeature_RNA > 200 &
    nFeature_RNA < 6000 &
    nCount_RNA > 500 &
    nCount_RNA < 30000 &
    percent.mt < 10
)

# --- Normalization / dimensionality reduction ---
comb <- SCTransform(comb, vars.to.regress = "percent.mt", verbose = FALSE)
comb <- RunPCA(comb, verbose = FALSE)
comb <- RunUMAP(comb, dims = 1:30, verbose = FALSE)
comb <- FindNeighbors(comb, dims = 1:30)
comb <- FindClusters(comb, resolution = 0.8)

# --- Cell-type annotation with SingleR + ImmGen (mouse immune reference) ---
ref <- celldex::ImmGenData()

# SingleR needs log-normalized data — SCT's "data" slot works
query_sce <- as.SingleCellExperiment(comb, assay = "SCT")

pred_main <- SingleR(
  test = query_sce,
  ref = ref,
  labels = ref$label.main   # use ref$label.fine for finer subtypes
)

comb$SingleR_celltype <- pred_main$labels
comb$SingleR_score <- apply(pred_main$scores, 1, max)

# Remove low-confidence calls (SingleR "pruned.labels" already does this via delta.next,
# but you can also apply a manual score cutoff if you want)
comb$SingleR_celltype_pruned <- pred_main$pruned.labels

# --- Visualization ---
# Replace NA pruned labels with an explicit category rather than leaving as NA
comb$SingleR_celltype_pruned[is.na(comb$SingleR_celltype_pruned)] <- "Unassigned"

Idents(comb) <- "SingleR_celltype_pruned"

umap <- DimPlot(comb, label = TRUE, repel = TRUE, reduction = "umap") + NoLegend()
ggsave(filename = "mouse_pbmc_5k_umap.png", plot = umap, dpi = 300, width = 8, height = 6)

# --- Save metadata for downstream use (e.g., scGeneXpress) ---
meta_df <- comb@meta.data
final_df <- data.frame(
  cell_barcode = rownames(meta_df),
  predicted_celltype = meta_df$SingleR_celltype_pruned,
  cluster = meta_df$seurat_clusters
)
write.csv(final_df, "mouse_pbmc_5k_metadata.csv", row.names = FALSE)

# scGeneXpress run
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

setwd("/home/msc/Kirthana_2024/post-thesis/epi_multiome_results/scGeneXpress")

# --- Option A: pull directly from the Seurat object (recommended, no round-trip needed) ---

# Raw counts matrix, genes x cells
mtx <- as.matrix(GetAssayData(comb, assay = "RNA", layer = "counts"))
# (older Seurat versions: slot = "counts" instead of layer = "counts")

# Metadata in the same 3-column format as before
metadata <- data.frame(
  cell.id    = colnames(comb),
  cell.type  = comb$SingleR_celltype_pruned,
  pred.score = comb$SingleR_score,
  stringsAsFactors = FALSE
)

# --- Option B: if you'd rather save to CSV first (e.g. to match your existing pipeline/reuse later) ---

# Save counts
counts_df <- as.data.frame(mtx)
counts_df$gene_id <- rownames(counts_df)
counts_df <- counts_df %>% select(gene_id, everything())
fwrite(counts_df, "scrna_raw_counts_mouse_pbmc_5k.csv")

# Save metadata
fwrite(metadata, "mouse_pbmc_5k_metadata_scGeneXpress.csv")

# Then, to reload later exactly like your human workflow did:
mtx <- fread("scrna_raw_counts_mouse_pbmc_5k.csv")
mtx <- as.data.frame(mtx)
rownames(mtx) <- mtx$gene_id
mtx <- mtx %>% select(-gene_id)
mtx <- as.matrix(mtx)

metadata <- fread("mouse_pbmc_5k_metadata_scGeneXpress.csv")
colnames(metadata) <- c("cell.id", "cell.type", "pred.score")

# --- Run scGeneXpress ---
d <- "/home/msc/Kirthana_2024/post-thesis/epi_multiome_results/mouse_scrnaseq"

# --- Monkey-patch cleanData to skip low-count filtering ---
dummy_cleanData <- function(data_counts, dir.name, file.id, nmads = 3) {
  print("SKIPPING cleaning step - using all cells and genes")
  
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

# --- Metadata: only cell.id + cell.type (no pred.score column) ---
metadata_filt2 <- metadata_filt[, c("cell.id", "cell.type")]

# --- Output directory ---
d <- "/home/msc/Kirthana_2024/post-thesis/epi_multiome_results/mouse_scrnaseq"
dir.create(d, recursive = TRUE, showWarnings = FALSE)
dir.exists(d)  # sanity check, should be TRUE

resName <- "mouse_pbmc_5k"

# --- Run ---
run_scGeneXpress(
  data = mtx_filt,
  metadata = metadata_filt2,
  org = "mouse",
  dir = d,
  file.name = resName,
  discretize = T,
  sig.frames = T,
  ncores = 15,
  fixseed = 1234
)

# Point this at wherever run_scGeneXpress wrote the sig_frames
sig_frames_dir <- "/home/msc/Kirthana_2024/post-thesis/epi_multiome_results/mouse_scrnaseq/Ref_mouse_pbmc_5k/sig_frames"

files <- list.files(sig_frames_dir, pattern = "_sig_tbl\\.txt$", full.names = FALSE)

files

# Initializing an empty list to store data

library(dplyr)

setwd("/home/msc/Kirthana_2024/post-thesis/epi_multiome_results/mouse_scrnaseq/Ref_mouse_pbmc_5k/sig_frames")

# Optional: drop Unassigned before merging (not a real cell type)
files <- files[!grepl("^Unassigned", files)]

expr_data <- list()

# Each file to be processed
for (file in files) {
  if (file.exists(file)) {
    # Reading file
    data <- read.table(file, header = TRUE, sep = "\t")
    
    # Extracting gene and expression columns
    subset_data <- data[, c("gene", "expr.level"), drop = FALSE]
    
    # Removing file extension characters to name the columns
    col_name <- gsub("_sig_tbl\\.txt$", "", file)
    col_name <- gsub(" ", "_", col_name)  # replacing spaces with _
    
    # Renaming expr.level column to cell type
    names(subset_data)[2] <- col_name
    
    # Adding to list
    expr_data[[col_name]] <- subset_data
  } else {
    warning(paste("File not found:", file))
  }
}

# Merging all dataframes
if (length(expr_data) > 0) {
  combined_df <- expr_data[[1]]
  
  if (length(expr_data) > 1) {
    for (i in 2:length(expr_data)) {
      combined_df <- full_join(combined_df, expr_data[[i]], by = "gene")
    }
  }
}

head(combined_df)
write.csv(combined_df, "scGeneXpress_full_expr_df_mouse.csv", row.names = FALSE)

# Converting gene names to gene IDs
library(biomaRt)
library(dplyr)

mart <- useMart("ensembl", dataset = "mmusculus_gene_ensembl")

bm <- getBM(
  attributes = c("external_gene_name", "ensembl_gene_id"),
  filters = "external_gene_name",
  values = combined_df$gene,
  mart = mart
)

combined_df_final <- combined_df %>%
  left_join(bm, by = c("gene" = "external_gene_name")) %>%
  dplyr::select(ensembl_gene_id, everything(), -gene) %>%
  rename(ensembl_id = ensembl_gene_id)

head(combined_df_final)
write.csv(combined_df_final, "scGeneXpress_full_expr_df_mouse_ensembl.csv", row.names = FALSE)

# getting the majority values
library(dplyr)

# Identify which columns are actual cell-type expression columns
# (everything except the ID columns)
celltype_cols <- setdiff(names(combined_df_final), c("ensembl_id"))

# For each gene, find the value (e.g. "high"/"medium"/"low") that appears in
# more than 50% of the cell-type columns, if any
get_majority_level <- function(row_values) {
  tbl <- table(row_values)
  majority <- names(tbl)[tbl > (length(row_values) / 2)]
  
  if (length(majority) == 1) {
    return(majority)
  } else {
    return(NA)  # no single value exceeds 50% -> no consensus
  }
}

combined_df_final$majority_expression <- apply(
  combined_df_final[, celltype_cols],
  1,
  get_majority_level
)

head(combined_df_final)

write.csv(combined_df_final, "scGeneXpress_full_expr_df_mouse_ensembl.csv", row.names = FALSE)
# get the SLCR and LCR files 
library(dplyr)
library(readr)
library(ggplot2)

# --- Load SLCR and LCR mapped files ---
# Adjust file paths and delimiter (use read_tsv if tab-separated) as needed
mapped <- fread("/home/msc/Kirthana_2024/post-thesis/epi_multiome_results/lncrna_pcg_closeby/global_synt/human_mouse_id_map_gencode.csv")
slcrs <- fread("SLCRs_unique.bed")
lcrs <- fread("LCRs_unique.bed")

slcr <- mapped %>% filter(human_id %in% slcrs$V4) %>% 
  dplyr::select(-human_id) %>% 
  rename(gene_id = mouse_id)
lcr <- mapped %>% filter(human_id %in% lcrs$V4) %>% 
  dplyr::select(-human_id) %>% 
  rename(gene_id = mouse_id)


slcr <- read_csv("SLCR_mapped.csv")   # or read_tsv("SLCR_mapped.tsv")
lcr  <- read_csv("LCR_mapped.csv")    # or read_tsv("LCR_mapped.tsv")

# Inspect column names to confirm the gene ID column name
names(slcr)
names(lcr)

# --- Standardize gene ID column name ---
# Replace "gene_id" below with whatever the actual column is called in your files
# (e.g. "ensembl_id", "GeneID", "gene", etc.)
slcr <- slcr %>% rename(ensembl_id = gene_id)
lcr  <- lcr  %>% rename(ensembl_id = gene_id)

# --- Join against your expression results ---
slcr_expr <- slcr %>%
  left_join(combined_df_final %>% dplyr::select(ensembl_id, majority_expression), by = "ensembl_id")

lcr_expr <- lcr %>%
  left_join(combined_df_final %>% dplyr::select(ensembl_id, majority_expression), by = "ensembl_id")

# --- Define "expressed" = has a non-NA majority_expression ---
slcr_expr$expressed <- !is.na(slcr_expr$majority_expression)
lcr_expr$expressed  <- !is.na(lcr_expr$majority_expression)

# --- Compute percentage expressed for each group ---
summary_df <- data.frame(
  set = c("SLCRs", "LCRs"),
  n_total = c(nrow(slcr_expr), nrow(lcr_expr)),
  n_expressed = c(sum(slcr_expr$expressed, na.rm = TRUE), sum(lcr_expr$expressed, na.rm = TRUE))
) %>%
  mutate(pct_expressed = 100 * n_expressed / n_total)

print(summary_df)

# --- Statistical test: is the proportion expressed different between SLCR and LCR? ---
cont_table <- matrix(
  c(summary_df$n_expressed, summary_df$n_total - summary_df$n_expressed),
  nrow = 2,
  dimnames = list(summary_df$set, c("expressed", "not_expressed"))
)
print(cont_table)
fisher_result <- fisher.test(cont_table)
print(fisher_result)

library(dplyr)

# Total number of genes in each class
totals <- c(
  "LCRs" = 2142,
  "SLCRs" = 2623
)

# Add percentages
summary_df <- summary_df %>%
  mutate(
    total = totals[set],
    pct_expressed = 100 * n_expressed / total
  )
category_colors <- c(
  "LCRs"  = "#4F9FD3",
  "SLCRs" = "#E8893C"
)
p <- ggplot(summary_df, aes(x = set, y = pct_expressed, fill = set)) +
  geom_col(width = 0.6) +
  geom_text(
    aes(label = paste0(round(pct_expressed, 1), "%\n(n=", n_expressed, ")")),
    vjust = -0.3,
    size = 4
  ) +
  scale_fill_manual(values = category_colors) +
  labs(
    x = NULL,
    y = "% expressed in mouse PBMCs",
    title = "Proportion of expressed LCRs and SLCRs",
    subtitle = paste0("Fisher's exact test p = ", signif(fisher_result$p.value, 3))
  ) +
  ylim(0, max(summary_df$pct_expressed) * 1.2) +
  theme_minimal(base_size = 13) +
  theme(
    legend.position = "none",
    panel.grid.minor = element_blank()
  )

print(p)

ggsave(
  "slcr_vs_lcr_pct_expressed.png",
  plot = p,
  dpi = 300,
  width = 6,
  height = 5
)