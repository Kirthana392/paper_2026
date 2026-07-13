#UMAP and Cell-type annotation for sc-multiome (RNAseq only)

library(Seurat)
library(Signac)
library(ggplot2)
library(dplyr)
library(data.table)
library(EnsDb.Hsapiens.v86)
library(rtracklayer)
library(SeuratDisk)

setwd("/home/msc/Kirthana_2024/post-thesis/epi_multiome_10x_data/pbmc_10k_cells/")
setwd("/home/msc/Kirthana_2024/post-thesis/epi_multiome_results/scGeneXpress")
counts <- Read10X_h5("10k_PBMC_Multiome_nextgem_Chromium_X_filtered_feature_bc_matrix.h5")
frags <- "10k_PBMC_Multiome_nextgem_Chromium_X_atac_fragments.tsv.gz"

# Importing Annotation etc 
annotation <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86)
seqlevels(annotation) <- paste0("chr", seqlevels(annotation))

#Creating a seurat object 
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

comb <- subset(
  x = comb, 
  subset = nCount_ATAC < 100000 &
    nCount_RNA < 15000 &
    nCount_ATAC > 1000 &
    nCount_RNA >1000 &
    TSS.enrichment > 1 &
    nucleosome_signal < 2
)

#Normalization 
DefaultAssay(comb) <- "RNA"
comb <-SCTransform(comb)
comb <- RunPCA(comb)

DefaultAssay(comb) <- "ATAC"
comb <- FindTopFeatures(comb, min.cutoff = 5)
comb <- RunTFIDF(comb)
comb <- RunSVD(comb)

#Annotating cell-types
# Loading pbmc reference 

reference <- LoadH5Seurat("pbmc_multimodal.h5seurat", assays = list("SCT" = "counts"), reductions = 'spca')
reference <- UpdateSeuratObject(reference)
DefaultAssay(comb) <- "SCT" #defualt is the normalized counts 

#Transfering cell type lavels from reference to query

transfer_anchors <- FindTransferAnchors(
	reference = reference,
	query = comb,
	normalization.method = "SCT",
	reference.reduction = "spca",
	recompute.residuals = FALSE,
	dims = 1:50

)
predictions <- TransferData(
	anchorset = transfer_anchors,
	refdata = reference$celltype.l2, 
	weight.reduction = comb[['pca']],
	dims = 1:50
)

comb <- AddMetaData(
	object = comb,
	metadata = predictions
)

# Setting the cell indetities to the cell type predictions
Idents(comb) <- "predicted.id"

# Removing low-quality predictions
comb <- comb[, comb$prediction.score.max > 0.5]

# Joint UMAP Visualization 

# Weighted nearest neighbour methods, computing the joint neighbor graph to represent both gene expression and accessibility

comb <- FindMultiModalNeighbors(
	object = comb,
	reduction.list = list("pca", "lsi"),  #what is lsi
	dims.list = list(1:50, 2:40),
	modality.weight.name = "RNA.weight",
	verbose = T
)

# Building a joing UMAP

comb <- RunUMAP(
	object = comb,
	nn.name = "weighted.nn",
	assay = "RNA",
	verbose = T
)

umap <- DimPlot(comb, label = T, repel = T, reduction = "umap") + NoLegend()
setwd("/home/msc/Kirthana_2024/post-thesis/epi_multiome_results/scGeneXpress")
ggsave(filename = "pbmc_10kcells_umap.png", plot = umap, dpi = 300)

#Saving the metadata into a file to be used in scGeneXpress
meta_df <- comb$meta.data
final_df <- data.frame(
  cell_barcode = rownames(meta_df),  # Cell barcodes are the row names
  predicted_celltype = meta_df$predicted.id,  # Main cell type annotation
  prediction_score = meta_df$prediction.score.max  # Confidence score
)
write.csv(final_df, "pbmc_10k_metadata.csv", row.names = F)

