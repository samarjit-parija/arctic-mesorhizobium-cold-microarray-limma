# Cold Adaptation Gene Expression Profiling in *Mesorhizobium* sp. Strain N33

## About the Project
This guided project analyzes two-color microarray gene expression data from the Arctic bacterium *Mesorhizobium* sp. strain N33 exposed to cold conditions across constant (4°C and 10°C) and transient cold-shock (4°C for 2, 4, 8, 60, and 240 minutes) treatments relative to a 21°C reference.
The analysis was performed in R and RStudio for the **Coding for Biologists (Cohort XI)** by **Biogrademy** and focuses on exploring transcriptional shifts between sustained cold at 4°C and 10°C.

## What I Did
- Loaded and inspected the processed GEO series matrix and sample metadata in R
- Checked matrix dimensions, missing values (`NA`), and log2-ratio distributions
- Organized experimental condition and dye-swap (`cy3` / `cy5`) metadata across 42 hybridizations
- Fitted a linear model (`~ 0 + condition + dye`) and ran the `Const_4C` vs. `Const_10C` contrast using `limma`
- Exported full differential expression results (`limma_Cold4_vs_Cold10_all.tsv`)
- Generated a volcano plot comparing `log2` fold change against `-log10(P.Value)`
- Generated a clustered heatmap of the top 15 ranked probes across `Const_4C` and `Const_10C` samples
- Drafted a structured course report covering background, methods, results, cold-adaptation discussion, and limitations

## Dataset
- **NCBI GEO Accession:** GSE60710 (Platform: GPL19113; 5,774 features, 42 hybridizations)
- **Organism:** *Mesorhizobium* sp. strain N33
- **Primary Contrast Modeled:** Constant 4°C (`Const_4C`) vs. Constant 10°C (`Const_10C`)

## Tools Used
- **R & Bioconductor:** `GEOquery`, `Biobase`, `limma`
- **Data Visualization:** `ggplot2`, `pheatmap`, `RColorBrewer`
- **Environment:** RStudio

## Results
- **Strict Multiple-Testing Cutoff (`adj.P.Val < 0.05` and `|logFC| >= 1`):** 0 probes passed across all 5,774 features.
- **Nominal Candidate Cutoff (`P.Value < 0.05` and `|logFC| >= 1`):** 25 candidate probes met both thresholds, including:
  - **13 upregulated** candidate probes (higher relative expression at 4°C vs. 10°C)
  - **12 downregulated** candidate probes (lower relative expression at 4°C vs. 10°C)
- Expression patterns and candidate shifts were visualized using a volcano plot and a top-15 probe heatmap.

## Author
Samarjit Parija  
Integrated B.Tech + M.Tech in Biotechnology  
KIIT University, Bhubaneswar[cite: 28]  
GitHub: @samarjit-parija[cite: 28]
