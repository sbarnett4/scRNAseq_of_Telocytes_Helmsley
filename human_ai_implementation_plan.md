# Human–AI Implementation Plan: Healthy Adult Colon UMAP Projection (GSE305528)

## 1. Project Overview & Scope
* **Goal:** Generate a biologically validated UMAP projection and marker dataset from healthy adult human colon single-cell RNA-seq data to identify rare *FOXL1+* telocyte populations.
* **Dataset:** NCBI GEO [GSE305528](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305528) — Karakasheva et al., *"An Epigenetic Basis for Sustained Inflammatory Epithelial Progenitor Cell States in Crohn's Disease"* ([PMC12721313](https://pmc.ncbi.nlm.nih.gov/articles/PMC12721313/)).
* **Target Cohort:** Healthy adult control subjects (`disease state == "Control"` and `age group == "Adult"`, corresponding to the 11 adult control donors in the study; excluding Crohn's disease and pediatric samples).
* **Core Packages:** `Seurat`, `tidyverse` (alongside supporting I/O and sparse-matrix libraries `data.table`, `readxl`, and `Matrix`).

---

## 2. Human–AI Division of Labor & Guardrails
* **AI Responsibilities:**
  * Scaffolding data-ingestion, memory-safe subsetting, and Seurat pipeline boilerplate.
  * Diagnosing R/Seurat error messages, Seurat v5 assay/layer lookups, and string-formatting issues.
  * Reviewing code comments for accuracy against actual execution behavior.
* **Human Responsibilities & Verification Guardrails:**
  * Supplying domain and publication context (e.g., cohort structure, absence of mitochondrial genes, and telocyte marker biology).
  * Inspecting raw metadata and `.tsv` headers directly to confirm exact column names and delimiter structures rather than relying on assumed schemas.
  * Validating intermediate checkpoints (`dim()`, `length(present_cols) > 0`, `head(rownames())`) before running downstream dimensionality reduction or marker discovery.
  * Maintaining clean separation between `SCTransform` and standard `LogNormalize` workflows.

---

## 3. Step-by-Step Implementation Pipeline

### Phase 1: Environment Setup & Data Ingestion
1. Load required libraries (`Seurat`, `tidyverse`, `data.table`, `readxl`, `Matrix`).
2. Read the Excel metadata file (`GSE305528_Helmsley_meta_suppl.xlsx`) via `readxl::read_excel()` into a readable R table and inspect column names and values (`glimpse()`, `names()`).
3. Read the raw count matrix (`GSE305528_Helmsley_raw_count.tsv`) using `data.table::fread()` for fast ingestion, separating the first column (gene identifiers) from the expression columns.

### Phase 2: Cohort Filtering & ID Alignment
1. Filter the metadata table to retain only rows where `` `disease state` == "Control" `` and `` `age group` == "Adult" ``.
2. Extract the character vector of target `` `Patient ID (corresponding to fastq.gz name)` `` values (rather than `Sample ID` labels such as `CTR-16`, as the `.tsv` column headers embed the numeric patient ID inside barcode strings).
3. Match filtered patient IDs against the count matrix column headers using an underscore-bounded pattern (e.g., `_5241_`) and verify `length(present_cols) > 0` to prevent silent `0 x 0` empty matrices.

### Phase 3: Memory-Safe Sparse Matrix & Seurat Object Construction
1. Subset `raw_counts` early to retain only the gene column and matched healthy adult cell columns (`sub_df`), removing the full unfiltered `raw_counts` table (`rm()`) and running garbage collection (`gc()`) to avoid exceeding R's vector memory ceiling.
2. Convert the subsetted counts into a compressed sparse column matrix (`dgCMatrix`) with gene symbols assigned as `rownames`, then free `sub_df`.
3. Align cell-level metadata to match the exact column order of `counts_filtered` and build the Seurat object with `CreateSeuratObject()`.

### Phase 4: Quality Control, Normalization, PCA & UMAP
1. **Mitochondrial RNA Handling:** Because mitochondrial genes (`^MT-`) are absent in this dataset, omit `percent.mt` filtering and do not pass `percent.mt` into `vars.to.regress`; rely on `nFeature_RNA` and `nCount_RNA` distributions for cell QC.
2. **Normalization & Dimensionality Reduction:** Run `SCTransform()` (keeping this object/assay separate from any `LogNormalize` object), compute PCA (`RunPCA()`), and select PC dimensionality (`dims = 1:25`) using `ElbowPlot()` and `JackStrawPlot()` inspection.
3. **Graph Clustering & Embedding:** Run `FindNeighbors(dims = 1:25)`, `FindClusters(resolution = 0.4)`, and `RunUMAP(dims = 1:25)` (assigning UMAP/clustering experiments cleanly so baseline objects remain protected).

### Phase 5: Gene Sanity Check, Quote Sanitization & Marker Export
1. Verify `DefaultAssay()`, `Layers()`, and `head(rownames())` prior to feature visualization.
2. **Quote Sanitization:** Strip stray literal double- or single-quote characters (`"` or `'`) from assay rownames (`gsub('"', '', rownames(...))`) so exact gene lookups succeed across `FeaturePlot()`, `VlnPlot()`, and `DotPlot()`.
3. **Biological Validation:** Plot canonical colon and stromal/telocyte markers (`EPCAM`, `KRT19`, `FOXL1`, `PDGFRA`, `GREM1`, `ACTA2`) on the UMAP using `order = TRUE` so sparse *FOXL1+* telocytes are not obscured by zero-expression cells.
4. **Marker Export:** Run `FindAllMarkers()` with permissive thresholds (`min.pct = 0.00`, `logfc.threshold = 0.00`) to capture rare telocyte markers and export the flat marker data frame (`sc.markers`) via `write.csv(..., row.names = FALSE)`.

---

## 4. Technical & Biological Understanding Check (Summary)
* **ID Matching & Empty Matrix Prevention:** The `.tsv` column headers embed numeric patient IDs flanked by underscores and barcode strings rather than the metadata's `Sample ID` strings. Verifying exact ID matches before subsetting prevents `present_cols` from resolving to empty and producing a `0 x 0` matrix.
* **Memory Efficiency & Sparse Matrices (`dgCMatrix`):** While `CreateSeuratObject()` can coerce dense matrices or data frames, single-cell matrices are overwhelmingly zeros and contain non-negative counts (no `NA`s). Subsetting columns first, converting directly to `dgCMatrix`, and calling `rm()` + `gc()` prevents RAM spikes past R's vector memory cap.
* **Missing `MT-` Genes & Normalization Separation:** Absent `MT-` features mean QC relies strictly on gene/UMI counts. `SCTransform` (regularized negative binomial regression producing Pearson residuals in `SCT`) and `LogNormalize` (natural-log-transformed scaled counts in `RNA`) operate on distinct statistical models and are kept on separate workflows/assays.
* **Diagnostic & Biological Sanity Checks:** Inspecting error messages alongside `head(rownames())` and `Layers()`/`LayerData()` diagnoses formatting issues such as literal quotes around gene names. Confirming coherent clustering of epithelial markers (`EPCAM`, `KRT19`) alongside mesenchymal/telocyte markers (`FOXL1`, `PDGFRA`, `GREM1`, `ACTA2`) validates the healthy adult colon UMAP.