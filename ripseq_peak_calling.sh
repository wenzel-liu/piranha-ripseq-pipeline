#!/bin/bash
###############################################################################
# RIP-seq Peak Calling Pipeline using Piranha
#
# Description:
#   This pipeline performs peak calling on RIP-seq data to identify
#   RNA-binding protein (RBP) target sites. It uses Piranha with a
#   control IP (e.g., GFP) as covariate to call statistically
#   significant peaks in the treatment IP (e.g., Ddx41).
#
# Usage:
#   bash ripseq_peak_calling.sh \
#     -b /path/to/bam_dir \
#     -o /path/to/output_dir \
#     -g /path/to/annotation.gtf \
#     -t "RIP_Ddx41" \
#     -c "RIP_GFP" \
#     -n 3 \
#     -p 0.05 \
#     -w 100
#
# Requirements:
#   conda environment with: piranha (bioconda, v1.2.1), samtools,
#   bedtools, python3
#
# Author: Wenzel
# Date:   2026-02-16
###############################################################################

set -euo pipefail

# =============================================================================
# Default parameters
# =============================================================================
BIN_SIZE=100
P_THRESHOLD=0.05
NUM_REPS=3
MIN_REPS=2          # Minimum replicates for a peak to be considered reproducible
MAPQ=10             # Minimum mapping quality
THREADS=4
CLUSTER_DIST=1      # Merge adjacent significant bins (Piranha -u)

# =============================================================================
# Parse command-line arguments
# =============================================================================
usage() {
    cat <<EOF
Usage: $(basename "$0") [OPTIONS]

Required:
  -b DIR       Directory containing sorted BAM files (with .bam.bai indices)
  -o DIR       Output directory
  -g FILE      Gene annotation GTF file
  -t PREFIX    Treatment sample prefix (e.g., "RIP_Ddx41")
  -c PREFIX    Control sample prefix (e.g., "RIP_GFP")

Optional:
  -n INT       Number of replicates [default: 3]
  -p FLOAT     P-value threshold [default: 0.05]
  -w INT       Bin size in bp [default: 100]
  -m INT       Minimum replicates for reproducible peaks [default: 2]
  -q INT       Minimum mapping quality [default: 10]
  -h           Show this help message
EOF
    exit 1
}

while getopts "b:o:g:t:c:n:p:w:m:q:h" opt; do
    case $opt in
        b) BAM_DIR="$OPTARG" ;;
        o) OUT_DIR="$OPTARG" ;;
        g) GTF_FILE="$OPTARG" ;;
        t) TREAT_PREFIX="$OPTARG" ;;
        c) CTRL_PREFIX="$OPTARG" ;;
        n) NUM_REPS="$OPTARG" ;;
        p) P_THRESHOLD="$OPTARG" ;;
        w) BIN_SIZE="$OPTARG" ;;
        m) MIN_REPS="$OPTARG" ;;
        q) MAPQ="$OPTARG" ;;
        h) usage ;;
        *) usage ;;
    esac
done

# Validate required arguments
for var in BAM_DIR OUT_DIR GTF_FILE TREAT_PREFIX CTRL_PREFIX; do
    if [ -z "${!var:-}" ]; then
        echo "ERROR: Missing required argument. Use -h for help."
        usage
    fi
done

# =============================================================================
# Setup directories
# =============================================================================
FILTERED_DIR="${OUT_DIR}/filtered_bam"
BED_DIR="${OUT_DIR}/bed"
PEAK_DIR="${OUT_DIR}/peaks"
ANN_DIR="${OUT_DIR}/annotation"

mkdir -p "$FILTERED_DIR" "$BED_DIR" "$PEAK_DIR" "$ANN_DIR"

log() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"
}

# =============================================================================
# Step 1: Filter BAM files — keep only primary alignments with MAPQ >= threshold
# =============================================================================
log "Step 1: Filtering BAM files (primary alignments, MAPQ >= ${MAPQ})"

for i in $(seq 1 "$NUM_REPS"); do
    for prefix in "$TREAT_PREFIX" "$CTRL_PREFIX"; do
        sample="${prefix}_${i}"
        input_bam="${BAM_DIR}/${sample}.bam"
        output_bam="${FILTERED_DIR}/${sample}.filtered.bam"

        if [ ! -f "$input_bam" ]; then
            echo "ERROR: BAM file not found: ${input_bam}"
            exit 1
        fi

        log "  Filtering ${sample}..."
        samtools view -b -F 256 -q "$MAPQ" "$input_bam" -o "$output_bam" 2>/dev/null
        samtools index "$output_bam" 2>/dev/null
    done
done

log "Step 1 complete."

# =============================================================================
# Step 2: Convert BAM to sorted BED
#
# NOTE: We do NOT need to pre-bin the reads ourselves. Piranha's -z flag
# handles binning internally. We only need sorted BED files as input.
#
# PITFALL: Standard BED sorting is (chrom, start), but Piranha requires
# (chrom, end, start, strand). Use Piranha's -s flag to let it re-sort,
# or sort manually. Using -s is simpler and avoids this mismatch.
# =============================================================================
log "Step 2: Converting BAM to sorted BED"

for i in $(seq 1 "$NUM_REPS"); do
    for prefix in "$TREAT_PREFIX" "$CTRL_PREFIX"; do
        sample="${prefix}_${i}"
        input_bam="${FILTERED_DIR}/${sample}.filtered.bam"
        output_bed="${BED_DIR}/${sample}.sorted.bed"

        log "  Converting ${sample}..."
        bedtools bamtobed -i "$input_bam" \
            | sort -k1,1 -k2,2n \
            > "$output_bed"

        read_count=$(wc -l < "$output_bed")
        log "  ${sample}: ${read_count} reads"
    done
done

log "Step 2 complete."

# =============================================================================
# Step 3: Run Piranha peak calling
#
# For each replicate pair, run Piranha with:
#   - Control IP as the first file (covariate)
#   - Treatment IP as the second file (response)
#   - -s : let Piranha sort the input (avoids sort-order mismatch)
#   - -z : bin both response and covariates into windows of BIN_SIZE
#   - -p : p-value threshold
#   - -u : cluster distance for merging adjacent significant bins
#   - -x : unstranded mode (merge peaks across strands)
#
# Model: ZeroTruncatedNegativeBinomialRegression (default with covariates)
# Multiple testing correction: Benjamini-Hochberg (default, use -c to disable)
# =============================================================================
log "Step 3: Running Piranha peak calling (bin=${BIN_SIZE}bp, p<${P_THRESHOLD})"

for i in $(seq 1 "$NUM_REPS"); do
    ctrl_bed="${BED_DIR}/${CTRL_PREFIX}_${i}.sorted.bed"
    treat_bed="${BED_DIR}/${TREAT_PREFIX}_${i}.sorted.bed"
    output_peaks="${PEAK_DIR}/peaks_rep${i}.bed"

    log "  Running Rep${i}: ${TREAT_PREFIX}_${i} vs ${CTRL_PREFIX}_${i}..."

    Piranha \
        -s \
        -z "$BIN_SIZE" \
        -p "$P_THRESHOLD" \
        -u "$CLUSTER_DIST" \
        -x \
        -v \
        -o "$output_peaks" \
        "$ctrl_bed" \
        "$treat_bed" \
        2>&1 | grep -E "^(AIC|BIC|Rep|model|Selected|fg)" || true

    peak_count=$(wc -l < "$output_peaks")
    log "  Rep${i}: ${peak_count} peaks called"
done

log "Step 3 complete."

# =============================================================================
# Step 4: Merge peaks across replicates
#
# Concatenate all replicate peaks, merge overlapping regions, and count
# how many replicates support each merged peak. Keep only peaks found
# in >= MIN_REPS replicates.
# =============================================================================
log "Step 4: Merging peaks across replicates (min ${MIN_REPS}/${NUM_REPS} reps)"

cat "${PEAK_DIR}"/peaks_rep*.bed \
    | sort -k1,1 -k2,2n \
    | bedtools merge -i - -c 4 -o count \
    > "${PEAK_DIR}/peaks_merged_all.bed"

awk -v min_reps="$MIN_REPS" '$4 >= min_reps' \
    "${PEAK_DIR}/peaks_merged_all.bed" \
    > "${PEAK_DIR}/peaks_reproducible.bed"

total_merged=$(wc -l < "${PEAK_DIR}/peaks_merged_all.bed")
reproducible=$(wc -l < "${PEAK_DIR}/peaks_reproducible.bed")
all_reps=$(awk -v n="$NUM_REPS" '$4 >= n' "${PEAK_DIR}/peaks_merged_all.bed" | wc -l)

log "  Total merged regions: ${total_merged}"
log "  Reproducible peaks (>=${MIN_REPS}/${NUM_REPS} reps): ${reproducible}"
log "  Peaks in all ${NUM_REPS} reps: ${all_reps}"

log "Step 4 complete."

# =============================================================================
# Step 5: Prepare GTF and annotate peaks
#
# PITFALL: Ensembl GTF uses bare chromosome names (1, 2, ... X, MT), while
# STAR-aligned BAM files often use UCSC-style names (chr1, chr2, ... chrX, chrM).
# This mismatch must be fixed before annotation. We use Python to reliably
# prepend "chr" and handle the MT -> chrM conversion.
# =============================================================================
log "Step 5: Annotating peaks with gene information"

# 5a. Fix GTF chromosome naming if needed
GTF_CHR="${ANN_DIR}/annotation_chr.gtf"

log "  Checking chromosome naming convention..."
FIRST_CHR=$(grep -v "^#" "$GTF_FILE" | head -1 | cut -f1)
BAM_CHR=$(head -1 "${PEAK_DIR}/peaks_reproducible.bed" | cut -f1)

if [[ "$BAM_CHR" == chr* ]] && [[ "$FIRST_CHR" != chr* ]]; then
    log "  GTF uses '${FIRST_CHR}' style, BAM uses '${BAM_CHR}' style. Converting GTF..."
    python3 -c "
import sys
with open('${GTF_FILE}') as fin, open('${GTF_CHR}', 'w') as fout:
    for line in fin:
        if line.startswith('#'):
            fout.write(line)
        else:
            chrom = line.split('\t')[0]
            if chrom == 'MT':
                line = 'chrM' + line[2:]
            else:
                line = 'chr' + line
            fout.write(line)
"
    log "  GTF chromosome names converted."
elif [[ "$BAM_CHR" == chr* ]] && [[ "$FIRST_CHR" == chr* ]]; then
    cp "$GTF_FILE" "$GTF_CHR"
    log "  GTF already uses chr-prefix naming. No conversion needed."
else
    cp "$GTF_FILE" "$GTF_CHR"
    log "  Using GTF as-is."
fi

# 5b. Extract gene-level BED from GTF
GENES_BED="${ANN_DIR}/genes.bed"

log "  Extracting gene annotations..."
python3 -c "
import re
with open('${GTF_CHR}') as fin, open('${GENES_BED}', 'w') as fout:
    for line in fin:
        if line.startswith('#'):
            continue
        fields = line.strip().split('\t')
        if fields[2] != 'gene':
            continue
        chrom = fields[0]
        start = int(fields[3]) - 1  # GTF is 1-based, BED is 0-based
        end = int(fields[4])
        strand = fields[6]
        attr = fields[8]

        gene_id = re.search(r'gene_id \"([^\"]+)\"', attr)
        gene_name = re.search(r'gene_name \"([^\"]+)\"', attr)
        gene_biotype = re.search(r'gene_biotype \"([^\"]+)\"', attr)

        gene_id = gene_id.group(1) if gene_id else 'NA'
        gene_name = gene_name.group(1) if gene_name else 'NA'
        gene_biotype = gene_biotype.group(1) if gene_biotype else 'NA'

        fout.write(f'{chrom}\t{start}\t{end}\t{gene_id}\t{gene_name}\t{strand}\t{gene_biotype}\n')
" && sort -k1,1 -k2,2n "$GENES_BED" -o "$GENES_BED"

gene_count=$(wc -l < "$GENES_BED")
log "  Extracted ${gene_count} gene annotations."

# 5c. Intersect peaks with genes
log "  Intersecting peaks with gene annotations..."
bedtools intersect \
    -a "${PEAK_DIR}/peaks_reproducible.bed" \
    -b "$GENES_BED" \
    -wa -wb -loj \
    > "${ANN_DIR}/peaks_genes_raw.tsv"

# 5d. Generate final annotated output
python3 -c "
import csv

# Parse raw intersection, deduplicate (one peak -> best gene)
peaks = {}
with open('${ANN_DIR}/peaks_genes_raw.tsv') as f:
    for line in f:
        cols = line.strip().split('\t')
        key = (cols[0], cols[1], cols[2])
        row = {
            'peak_chr': cols[0], 'peak_start': cols[1], 'peak_end': cols[2],
            'num_reps': cols[3],
            'gene_id': cols[7] if len(cols) >= 11 else 'NA',
            'gene_name': cols[8] if len(cols) >= 11 else 'NA',
            'gene_strand': cols[9] if len(cols) >= 11 else 'NA',
            'gene_biotype': cols[10] if len(cols) >= 11 else 'NA',
        }
        if key not in peaks:
            peaks[key] = row
        elif row['gene_biotype'] == 'protein_coding' and peaks[key]['gene_biotype'] != 'protein_coding':
            peaks[key] = row

# Write peaks_final.tsv
with open('${ANN_DIR}/peaks_final.tsv', 'w') as out:
    out.write('peak_chr\tpeak_start\tpeak_end\tnum_reps\tgene_id\tgene_name\tgene_strand\tgene_biotype\n')
    for key in sorted(peaks.keys()):
        r = peaks[key]
        out.write('\t'.join([r['peak_chr'],r['peak_start'],r['peak_end'],r['num_reps'],
                             r['gene_id'],r['gene_name'],r['gene_strand'],r['gene_biotype']]) + '\n')

# Write genes_with_peaks.tsv
genes = {}
for key, r in peaks.items():
    gn = r['gene_name']
    if gn not in ('.', 'NA'):
        nreps = int(r['num_reps'])
        if gn not in genes:
            genes[gn] = {'gene_id': r['gene_id'], 'biotype': r['gene_biotype'],
                         'max_reps': nreps, 'peak_count': 0}
        genes[gn]['peak_count'] += 1
        if nreps > genes[gn]['max_reps']:
            genes[gn]['max_reps'] = nreps

with open('${ANN_DIR}/genes_with_peaks.tsv', 'w') as out:
    out.write('gene_name\tgene_id\tgene_biotype\tpeak_count\tmax_reps\n')
    for gn in sorted(genes.keys(), key=lambda x: -genes[x]['peak_count']):
        g = genes[gn]
        out.write(f\"{gn}\t{g['gene_id']}\t{g['biotype']}\t{g['peak_count']}\t{g['max_reps']}\n\")

# Summary
intergenic = sum(1 for v in peaks.values() if v['gene_biotype'] in ('.', 'NA'))
print(f'Total unique peaks: {len(peaks)}')
print(f'Genic peaks: {len(peaks) - intergenic}')
print(f'Intergenic peaks: {intergenic}')
print(f'Unique genes with peaks: {len(genes)}')
"

log "Step 5 complete."

# =============================================================================
# Summary
# =============================================================================
log "=========================================="
log "Pipeline complete!"
log "=========================================="
log "Output files:"
log "  ${PEAK_DIR}/peaks_rep*.bed              - Per-replicate peaks"
log "  ${PEAK_DIR}/peaks_reproducible.bed      - Reproducible peaks (>=${MIN_REPS} reps)"
log "  ${ANN_DIR}/peaks_final.tsv              - Annotated peaks"
log "  ${ANN_DIR}/genes_with_peaks.tsv         - Gene list sorted by peak count"
log "=========================================="
