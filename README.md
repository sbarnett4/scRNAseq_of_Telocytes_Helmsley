# scRNAseq_of_Telocytes_Helmsley
single-cell RNA-sequencing analysis of Helmsley data according to GEO: GSE305528 raw data
This repository describes the analysis of the Helmsley dataset in healthy human colon donors 
All plots are embedded as png files and have been outputted from quality control, normalization, PCA clustering, and UMAP algorithms. 
QC plots are located within file path: Plot_Images/QC
PCA Plots are located within file path: Plot_Images/PCA
UMAP Projections (including part of the item of merit) are located within file path: Plot_Images/Projections
DEG UMAP Projections (including part of the item of merit) are located within file path: Plot_Images/Projections/DEG_Projections
Code is stored within an R workspace file titled "Helmsley_scRNA_Seq_Analysis.R", file path: R-Project
You must download the dataset at GSE305528 and download the .tsv.gz file. After downloading, you must use the command line to unzip the file, yielding a raw_counts.tsv matrix.
The matrix can then be loaded into your R directory and the entire code can then be ran.
Everything related to AI implementation is stored within the original scRNAseq_of_Telocytes_Helmsley branch as well as a data file that marks DEGs for each cluster within the single-cell data.
