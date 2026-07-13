## Making the Master Datasets ##
## Making the master scRNAseq  ##
library(Seurat)
library(EnsDb.Hsapiens.v86)
library(Signac)
library(ggplot2)
library(dplyr)
library(data.table)
library(rtracklayer)
setwd("/home/msc/Kirthana_2024/post-thesis/epi_multiome_10x_data/pbmc_10k_cells")
counts <- Read10X_h5("10k_PBMC_Multiome_nextgem_Chromium_X_filtered_feature_bc_matrix.h5")
# ATAC fragments path 
frags <- "10k_PBMC_Multiome_nextgem_Chromium_X_atac_fragments.tsv.gz"
# Importing Annotation etc 
annotation <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86)
seqlevels(annotation) <- paste0("chr", seqlevels(annotation))

comb <- CreateSeuratObject(
  counts = counts$`Gene Expression`,
  assay = "RNA"
)

#Adding the ATAC data to this object

comb[["ATAC"]] <- CreateChromatinAssay(
  counts = counts$Peaks,
  sep = c(":", "-"),
  fragments = frags,
  annotation = annotation
)

#Quality control 
DefaultAssay(comb) <- "ATAC"
comb <- NucleosomeSignal(comb)
comb <- TSSEnrichment(comb)

##Plots 
Vln <- VlnPlot(
  object = comb,
  features = c("nCount_ATAC", "TSS.enrichment", "nucleosome_signal"),
  ncol = 3,
  pt.size = 0
)
print(Vln)
ggsave(filename = "VlnPlot_atac.svg", plot = Vln, device = "svg", 
       width = 12, height = 6, units = "in")

#Violin plot for RNA parameters

Vln <- VlnPlot(
  object = comb,
  features = c("nCount_RNA", "nFeature_RNA"),
  ncol = 2,
  pt.size = 0
)
print(Vln)
ggsave(filename = "VlnPlot_rna.svg", plot = Vln, device = "svg", 
       width = 12, height = 6, units = "in")

comb <- subset(
  x = comb, 
  subset = nCount_ATAC < 100000 &
    nCount_RNA < 15000 &
    nCount_ATAC > 1000 &
    nCount_RNA >1000 &
    TSS.enrichment > 1 &
    nucleosome_signal < 2
)
#Normalization of RNA seq data
DefaultAssay(comb) <- "RNA"
comb <-SCTransform(comb)
#Normalization of ATAC seq data
DefaultAssay(comb) <- "ATAC"
comb <- RunTFIDF(comb)

#Extracting the normalized count matrices 
setwd("/home/msc/Kirthana_2024/post-thesis/epi_multiome_10x_data/pbmc_10k_cells/processed_data")
rna_counts <- as.data.frame(as.matrix(GetAssayData(comb, assay = "RNA", layer = "counts")))
rna_counts <- tibble::rownames_to_column(rna_counts, var = "gene")
fwrite(rna_counts, "scRNA_counts_multiome_pbmc_10kcells.csv")
rna_counts[1:4, 1:4]

atac_counts <- as.data.frame(as.matrix(GetAssayData(comb, assay = "ATAC", layer = "counts")))
atac_counts <- tibble::rownames_to_column(atac_counts, var = "Peak")
atac_counts[1:4, 1:4]
fwrite(atac_counts, "scATAC_peak_counts_multiome_pbmc_10kcells.csv")

# Making the raw matrix for scGeneXpress - with index based ID mapping 
setwd("/home/msc/Kirthana_2024/post-thesis/epi_multiome_10x_data/pbmc_10k_cells")
counts <- Read10X_h5("10k_PBMC_Multiome_nextgem_Chromium_X_filtered_feature_bc_matrix.h5")
comb <- CreateSeuratObject(
  counts = counts$`Gene Expression`,
  assay = "RNA"
)
rna_counts <- counts[["Gene Expression"]]
dense_mat <- as.matrix(rna_counts)    
df <- as.data.frame(dense_mat)
index <- fread("/home/msc/Kirthana_2024/post-thesis/epi_multiome_results/index_rna_counts_ensg_gene_names.csv")
df$gene <- rownames(df)
df <- df %>% select(gene, everything())
index <- index %>% select(gene_id, gene_name)
df <- df %>% left_join(index, by = c("gene"="gene_name"))
df_unique <- df %>% distinct(gene_id, .keep_all = TRUE)
df_unique <- df_unique %>% select(-gene)
df_clean <- df_unique %>% filter(!is.na(gene_id))
rownames(df_clean) <- df_clean$gene_id
df_clean <- df_clean %>% select(-gene_id)
fwrite(df_clean, "scrna_raw_counts_epi_multiome_10k_pbmcs.csv")