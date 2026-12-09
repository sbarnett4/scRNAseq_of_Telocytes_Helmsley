# scRNAseq_of_Telocytes_Helmsley
single-cell RNA-sequencing analysis of Helmsley data according to GEO: GSE305528 raw data
This repository describes the analysis of the Helmsley dataset in healthy human colon donors 
All plots are embedded as png files and have been outputted from quality control, normalization, PCA clustering, and UMAP algorithms
Code is stored within an R workspace file titled "Helmsley_scRNA_Seq_Analysis.R"
The item of merit is located within the DEG_Plots folder and is titled "Fibroblast_Plots.png"
You must download the dataset at GSE305528 and download the .tsv.gz file. After downloading, you must use the command line to unzip the file, yielding a raw_counts.tsv matrix.
The matrix can then be loaded into your R directory and the entire code can then be ran.
