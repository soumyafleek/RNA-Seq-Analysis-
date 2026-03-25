# RNA-Seq Differential Expression Analysis

A reproducible pipeline for RNA-seq data processing and differential expression analysis using DESeq2. Applied to a dataset comparing treatment vs. control conditions in human cell lines.

## Pipeline Overview

```
Raw FASTQ → Quality Control → Trimming → Alignment → Counting → DESeq2 → Visualization
```

## Tools Used
- **FastQC** — raw read quality control
- **Trimmomatic** — adapter trimming
- **STAR** — genome alignment
- **featureCounts** — read quantification
- **DESeq2 (R)** — differential expression analysis
- **ggplot2** — volcano plots, heatmaps

## Repository Structure

```
RNA-Seq-Analysis/
├── scripts/
│   ├── preprocess.py       # FastQC + Trimmomatic wrapper
│   ├── align.sh            # STAR alignment pipeline
│   ├── deseq2_analysis.R   # DESeq2 DE analysis
│   └── visualize.R         # Plots: volcano, heatmap, PCA
├── data/
│   └── sample_metadata.csv
├── results/
│   ├── DE_results.csv
│   ├── volcano_plot.png
│   └── heatmap_top50.png
├── environment.yml
└── README.md
```

## Quick Start

### 1. Set up environment

```bash
conda env create -f environment.yml
conda activate rnaseq
```

### 2. Preprocess reads

```bash
python scripts/preprocess.py --input data/raw/ --output data/trimmed/ --threads 8
```

### 3. Align to genome

```bash
bash scripts/align.sh data/trimmed/ results/bam/ /path/to/STAR_index/
```

### 4. Run DESeq2

```r
Rscript scripts/deseq2_analysis.R
```

## Results Summary

| Condition | Upregulated | Downregulated | Total DE genes |
|-----------|-------------|---------------|----------------|
| Treatment vs. Control | 312 | 278 | 590 |

Significance threshold: adjusted p-value < 0.05, |log2FC| > 1.5

## Environment

```bash
conda env create -f environment.yml
conda activate rnaseq
```

## References
- [DESeq2 paper](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-014-0550-8)
- [STAR aligner](https://github.com/alexdobin/STAR)
