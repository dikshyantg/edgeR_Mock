# edgeR DGE Pipeline (with QC + Heatmaps)

This directory  contains an R-based workflow for differential expression analysis using **edgeR**. It is written so that it can be called directly (e.g. `Rscript ...`) or wrapped inside a workflow engine (Nextflow, Snakemake).

##  Files

- `run_edger.R` – main entrypoint; loads counts + design, runs edgeR, writes outputs
- `dge_qc_2.R` – QC helpers (library sizes, MDS, correlation heatmap, BCV/MD plots)
- `dge_visualization.R` – plotting helper for DE heatmaps (ggplot2)

## Inputs

1. **Count table** (`countTable.txt`)
   - rows = genes
   - columns = samples **plus** annotation columns
   - must contain at least:  
     - `SYMBOL`
     - `TYPE`
     - sample columns that match the design file

2. **Design table** (`countTable.design.txt`)
   - columns:
     - `SampleID` (must match column names in count table)
     - `SampleGroup` (e.g. A / B)

Example:

# countTable.design.txt
SampleID    SampleGroup
SAMN02990337    A
SAMN02990342    A
SAMN02990338    B
SAMN02990344    B


## Run 
Rscript scripts/run_edger.R \
  --counts countTable.txt \
  --design countTable.design.txt \
  --outdir results

This will create
results/
├── QC_edgeR_pre.pdf
├── QC_edgeR_cor.pdf
├── QC_edgeR_post.pdf
├── edgeR_results_merged.txt
├── edgeR_top10_results_merged.xlsx
└── DE_heatmap_from_merged.pdf


<img width="468" height="658" alt="image" src="https://github.com/user-attachments/assets/e43b0009-efe8-4e2d-90b1-63df6921a6ab" />
