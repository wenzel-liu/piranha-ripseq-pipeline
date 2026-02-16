# Piranha RIP-seq Peak Calling Pipeline

A reproducible pipeline for calling peaks from RIP-seq data using [Piranha](https://github.com/smithlabcode/piranha), with control IP as covariate.

## Overview

```
BAM files (Treatment IP + Control IP)
    │
    ├─ Step 1: Filter BAM (primary alignments, MAPQ >= 10)
    ├─ Step 2: BAM → sorted BED
    ├─ Step 3: Piranha peak calling (per replicate, control as covariate)
    ├─ Step 4: Merge peaks across replicates (≥2/N reproducibility)
    └─ Step 5: Annotate peaks with gene information (GTF)
```

## Requirements

### Conda Environment Setup

```bash
# Create environment
conda create -n ripseq python=3.10 -y
conda activate ripseq

# Configure channels
conda config --add channels defaults
conda config --add channels bioconda
conda config --add channels conda-forge
conda config --set channel_priority flexible

# Install packages
# IMPORTANT: piranha must be from bioconda (v1.2.1), NOT conda-forge
conda install -y \
    "piranha=1.2.1=h2c4b914_7" \
    samtools bedtools python=3.10
```

> **Warning:** `conda install piranha` without specifying the channel may install the wrong package (a Python web framework from conda-forge). Always use `piranha=1.2.1` from bioconda. See [TROUBLESHOOTING.md](TROUBLESHOOTING.md) for details.

## Usage

```bash
conda activate ripseq

bash ripseq_peak_calling.sh \
    -b /path/to/bam_directory \
    -o /path/to/output \
    -g /path/to/annotation.gtf \
    -t "RIP_Ddx41" \
    -c "RIP_GFP" \
    -n 3 \
    -p 0.05 \
    -w 100
```

### Parameters

| Flag | Description | Default |
|------|-------------|---------|
| `-b` | BAM file directory | required |
| `-o` | Output directory | required |
| `-g` | GTF annotation file | required |
| `-t` | Treatment sample prefix | required |
| `-c` | Control sample prefix | required |
| `-n` | Number of replicates | 3 |
| `-p` | P-value threshold | 0.05 |
| `-w` | Bin size (bp) | 100 |
| `-m` | Min replicates for reproducibility | 2 |
| `-q` | Min mapping quality (MAPQ) | 10 |

### Expected BAM File Naming

```
{BAM_DIR}/{PREFIX}_{REP}.bam
{BAM_DIR}/{PREFIX}_{REP}.bam.bai
```

Example:
```
RIP_Ddx41_1.bam  RIP_Ddx41_1.bam.bai
RIP_Ddx41_2.bam  RIP_Ddx41_2.bam.bai
RIP_Ddx41_3.bam  RIP_Ddx41_3.bam.bai
RIP_GFP_1.bam    RIP_GFP_1.bam.bai
RIP_GFP_2.bam    RIP_GFP_2.bam.bai
RIP_GFP_3.bam    RIP_GFP_3.bam.bai
```

## Output Files

```
output/
├── filtered_bam/          # Filtered BAM files
├── bed/                   # Sorted BED files
├── peaks/
│   ├── peaks_rep1.bed     # Per-replicate raw peaks
│   ├── peaks_rep2.bed
│   ├── peaks_rep3.bed
│   ├── peaks_merged_all.bed
│   └── peaks_reproducible.bed   # ★ Reproducible peaks
└── annotation/
    ├── peaks_final.tsv          # ★ Annotated peak list
    ├── genes_with_peaks.tsv     # ★ Gene list sorted by peak count
    ├── annotation_chr.gtf       # Chr-prefix converted GTF
    └── genes.bed                # Gene annotations in BED format
```

### Output Format

**peaks_final.tsv:**
```
peak_chr  peak_start  peak_end  num_reps  gene_id           gene_name  gene_strand  gene_biotype
chr1      11905500    11905700  3         ENSRNOG00000012345 Lrp1       +            protein_coding
```

**genes_with_peaks.tsv:**
```
gene_name  gene_id              gene_biotype    peak_count  max_reps
Lrp1       ENSRNOG00000025053   protein_coding  76          3
```

## About Piranha

[Piranha](https://smithlabresearch.org/software/piranha/) is a peak-caller for CLIP- and RIP-Seq data developed by the Smith Lab (Uren et al., 2012).

Key features:
- Fits a **Zero-Truncated Negative Binomial Regression** model by default (with covariates)
- Supports control IP as covariate for RIP-seq
- Built-in binning via `-z` flag
- Benjamini-Hochberg multiple testing correction by default

Reference:
> Uren PJ, et al. (2012). Site identification in high-throughput RNA-protein interaction data. *Bioinformatics*, 28(23):3013-20.

## Troubleshooting

See [TROUBLESHOOTING.md](TROUBLESHOOTING.md) for common pitfalls and solutions encountered during development.
