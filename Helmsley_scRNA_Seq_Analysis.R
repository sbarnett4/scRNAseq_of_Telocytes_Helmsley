# Imports the tidyverse, Seurat, data.table, and readxl libraries for analysis
library(Seurat)
library(tidyverse)
library(data.table)
library(readxl)
library(Matrix)

# Reads metadata and filters it into healthy adults only
meta_suppl <- read_excel("GSE305528_Helmsley_meta_suppl.xlsx")
head(meta_suppl)
meta_healthy_adult <- meta_suppl %>% filter(
  `disease state` == "Control",
  `age group` == "Adult"
)

# Reads scRNA-seq data into a table and assigns the gene_ids and columns within
# the table to objects and extracts the Sample ID from the metadata xsl file

raw_counts <- fread("GSE305528_Helmsley_raw_count.tsv", 
                      header=TRUE, 
                      sep="\t")
gene_ids <- raw_counts[[1]]
first_column <- names(raw_counts)[1]
patient_IDs <- as.character(meta_healthy_adult$`Patient ID (corresponding to fastq.gz name)`)


# Merges the metadata and raw counts datasets together and creates a matrix so
# that the same filters apply in the metadata as well as the raw counts dataset
# and frees up space using by removing the raw counts dataset and using garbage
# collection "gc()" at the end of the pipeline

cell_cols <- names(raw_counts)[-1]
col_patient_ids <- str_match(cell_cols, "_([0-9]+)_")[, 2]
present_cols <- cell_cols[col_patient_ids %in% patient_IDs]
sub_df <- raw_counts[, c(first_column, present_cols), with = FALSE]
rm(raw_counts)
gc()

# After initial filtering, converts the raw counts into a sparse dgCMatrix for
# Seurat analysis and uses gc and removes sub_df to free up more space
counts_filtered <- as(as.matrix(sub_df[, -1, with = FALSE]), "dgCMatrix")
rownames(counts_filtered) <- gene_ids
head(counts_filtered)
dim(counts_filtered)
rm(sub_df)
gc()

# Converts data into a Seurat object
sc <- CreateSeuratObject(counts=counts_filtered, project="Helmsley_Fibroblast", min.cells=5, min.features=200)
sc

# Plot to determine how much RNA per cell (initial QC metric)
ggplot(sc@meta.data, aes(x = nCount_RNA)) + xlab("Total Count RNA Per Cell") + geom_density() + geom_vline(xintercept = 25000, color = "aquamarine") + theme_classic()

# Stores mitochondrial RNA in a Seurat object for QC
sc <- PercentageFeatureSet(object=sc, pattern="^MT-", col.name="percent.mito")

# Note to self: high density of cells with RNA count less than 10,000. These are likely not valid.

# Displays relevant QC metrics, including: amount of unique genes captured within the cell, amount of RNA within the cell, and mitochondrial RNA content
VlnPlot(object=sc, features=c("nCount_RNA", "nFeature_RNA", "percent.mito"), ncol=3, pt.size=0.0)
FeatureScatter(object=sc, feature1="nCount_RNA", feature2="nFeature_RNA")

# Note to self: Authors likely adjusted the mtRNA content per "Low-quality cells expressing less than 1000 genes and mitochondrial Unique Molecular Identifier (UMI) greater than 30% of the cell to"tal were discarded"
# even in the raw data.

# Based on the plots, adjusts the unique genes threshold (nFeature_RNA) to above 500 unique genes and less than 5,000 unique genes and constructs a PCA plot
# based on the raw data
sc <- subset(sc, subset = nFeature_RNA > 500 & nFeature_RNA < 5000)
LayerData(sc, assay = "RNA", layer = "counts")[1:6, 1:6]
sc_scale <- NormalizeData(sc, verbose = FALSE)
sc_scale <- FindVariableFeatures(sc_scale, verbose = FALSE)
sc_scale <- ScaleData(sc_scale, verbose = FALSE)
sc_scale <- RunPCA(sc_scale, verbose = FALSE)
pca_plot_raw <- DimPlot(sc_scale, dims = c(1,2), reduction = "pca", label = FALSE)
pca_plot_raw

# Use SCTransform to do a Pearson coefficient correction on the sc object, vars.to.regress is omitted due to lack of UMI
sc_sct <- SCTransform(sc, verbose = FALSE)
LayerData(sc_sct, assay = "RNA", layer = "counts")[1:6, 1:6]

# Runs PCA on SCT-processed data
sc_sct <- RunPCA(sc_sct, verbose = FALSE)
pca_plot_sct <- DimPlot(sc_sct, dims = c(1,2), reduction = "pca", label = FALSE)
pca_plot_sct

# Run the JackStraw procedure to visualize a PC plot that explains the variance between each PC to determine the amount of PCs to use
sc <- sc_scale
sc <- JackStraw(object = sc, num.replicate = 100)
sc <- ScoreJackStraw(object = sc, dims = 1:20)
JackStrawPlot(object = sc, dims = 1:20)
ElbowPlot(object = sc_sct, ndims = 30)

# Note to self: JackStrawPlot PC p-value drops off at 20 PCs, however, since Foxl1 is rare, I determined the area which the PCs flatten out in 
# variance (~21 PCs) and took a little above that (25) to define my dims

# K-means clustering to find neighbors within the sc_sct object and then finds clusters based on neighbors using 25 PCs and plots the umap
num_dims <- 25
sc_sct <- FindNeighbors(object = sc_sct, dims = 1:num_dims)
sc_sct <- FindClusters(object = sc_sct, resolution = 0.4)
sc_umap <- RunUMAP(sc_sct, dims = 1:num_dims, verbose = FALSE)
umap_plot <- DimPlot(object = sc_umap, reduction = "umap", pt.size = 0.2)
umap_plot

# Plots using t-sne for comparison purposes
sc_tsne <- RunTSNE(object = sc_sct, dims = 1:num_dims, verbose = FALSE)
tsne_plot <- DimPlot(object = sc_tsne, reduction = "tsne", pt.size = 0.2)
tsne_plot

# Identifies DEG marker genes for each cluster, thresholding is very low due to FOXL1 expression
sc.markers <- FindAllMarkers(object = sc_sct, only.pos = TRUE, min.pct = 0.00, logfc.threshold = 0.00)

# List biomarkers for each cluster and stores the info into a csv
genes.markers <- lapply(0:(length(unique(sc.markers$cluster))-1), function(x) {
  print(paste("cluster ", x, sep=""))
  genes <- sc.markers$gene[which(sc.markers$cluster == x)]
  return(genes)
})

write.csv(sc.markers, file = "cluster_markers.csv", row.names = FALSE)

# Visualizes FOXL1 (telocyte), PDGFRA (telocyte, myofibroblast), GREM1 (telocyte), ACTA2 (myofibroblast), SALL2 (telocytes), GLP2R (telocytes), and relevant cytokines on umap. Additionally, I was running into
# a glitch where the genes were surrounded by quotes, so I asked PennChat how to fix this.
genes_quoted_1 <- paste0('"', c("FOXL1", "PDGFRA", "GREM1", "ACTA2", "SALL1", "GLP2R"), '"')
genes_quoted_2 <- paste0('"', c("BMP2", "BMP3", "BMP4", "BMP5", "BMP7"), '"')
genes_quoted_3 <- paste0('"', c("WNT2B", "WNT5A"), '"')
genes_quoted_4 <- paste0('"', c("EPCAM", "KRT19", "MUC"), '"')
fibroblast_DEG_plots <- FeaturePlot(object = sc_sct, features = genes_quoted_1, reduction = "umap", pt.size = 0.5)
telocyte_BMP_plots <- FeaturePlot(object = sc_sct, features = genes_quoted_2, reduction = "umap", pt.size = 0.5)
telocyte_WNT_plots <- FeaturePlot(object = sc_sct, features = genes_quoted_3, reduction = "umap", pt.size = 0.5)
epithelial_cell_plots <- FeaturePlot(object = sc_sct, features = genes_quoted_4, reduction = "umap", pt.size = 0.5)
fibroblast_DEG_plots
telocyte_BMP_plots
telocyte_WNT_plots
epithelial_cell_plots

sessionInfo()