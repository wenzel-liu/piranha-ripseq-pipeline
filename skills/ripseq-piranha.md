# Skill: RIP-seq Peak Calling with Piranha

## Description
Perform RIP-seq peak calling using Piranha, from BAM files to annotated peak lists.

## When to Use
- User asks to do RIP-seq or CLIP-seq peak calling
- User mentions Piranha peak caller
- User has IP (immunoprecipitation) BAM files and wants to find RNA-binding protein targets

## Prerequisites
- Conda environment `ripseq` with piranha (bioconda v1.2.1), samtools, bedtools, python3
- If environment doesn't exist, create it:
  ```bash
  conda create -n ripseq python=3.10 -y
  conda activate ripseq
  conda config --set channel_priority flexible
  conda install -y -c bioconda -c conda-forge "piranha=1.2.1=h2c4b914_7" samtools bedtools
  ```

## Critical Warnings
1. **Wrong piranha package**: `conda install piranha` installs a Python web framework from conda-forge, NOT the bioinformatics tool. Always use `piranha=1.2.1` from bioconda.
2. **Python 2.7 builds**: Piranha builds 8-11 require Python 2.7. Use build `h2c4b914_7` for Python 3 compatibility.
3. **Sort order**: Piranha requires a non-standard sort order (chrom, end, start, strand). Always use the `-s` flag.
4. **Binning**: Do NOT pre-bin with `bedtools makewindows`. Use Piranha's `-z` flag for built-in binning.
5. **GTF chromosome names**: Ensembl GTFs use `1, 2, X, MT`. BAM files from STAR often use `chr1, chr2, chrX, chrM`. Convert GTF before annotation.

## Pipeline Steps

### Step 1: Filter BAM files
```bash
samtools view -b -F 256 -q 10 input.bam -o filtered.bam
samtools index filtered.bam
```
- `-F 256`: remove secondary alignments
- `-q 10`: minimum MAPQ

### Step 2: BAM to sorted BED
```bash
bedtools bamtobed -i filtered.bam | sort -k1,1 -k2,2n > sorted.bed
```

### Step 3: Piranha peak calling
```bash
Piranha -s -z 100 -p 0.05 -u 1 -x -v -o peaks.bed control.bed treatment.bed
```
- Input order: covariates first, response (treatment) LAST
- `-s`: auto-sort (avoids sort-order issues)
- `-z 100`: bin size 100bp
- `-p 0.05`: p-value threshold
- `-u 1`: merge adjacent significant bins
- `-x`: unstranded mode
- Model: ZeroTruncatedNegativeBinomialRegression (default with covariates)

### Step 4: Merge replicates
```bash
cat peaks_rep*.bed | sort -k1,1 -k2,2n | bedtools merge -i - -c 4 -o count > merged.bed
awk '$4 >= 2' merged.bed > reproducible.bed
```

### Step 5: Annotate with GTF
- Fix chr naming: prepend "chr" to Ensembl GTF (use Python, not sed on WSL)
- Extract gene BED from GTF
- `bedtools intersect -wa -wb -loj` to annotate peaks
- Deduplicate: prefer protein_coding when peak overlaps multiple genes

## Parameters Reference

| Parameter | Typical Value | Notes |
|-----------|--------------|-------|
| Bin size | 100bp | RIP-seq: 100-200bp; CLIP-seq: 20-50bp |
| P-value | 0.05 | Use 0.01 for stricter filtering |
| MAPQ | 10 | Minimum mapping quality |
| Min reps | 2 of 3 | For reproducibility |
| Cluster dist | 1 | Merge adjacent bins; 0 = no merge |

## Full Pipeline Script
Located at: `/mnt/d/Ddx41_project/piranha_pipeline/ripseq_peak_calling.sh`

Usage:
```bash
bash ripseq_peak_calling.sh \
    -b /path/to/bam_dir \
    -o /path/to/output \
    -g /path/to/annotation.gtf \
    -t "RIP_Treatment" \
    -c "RIP_Control" \
    -n 3 -p 0.05 -w 100
```
