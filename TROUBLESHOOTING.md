# Piranha RIP-seq Peak Calling — Troubleshooting & Lessons Learned

This document records the mistakes encountered during the development of this pipeline, so others can avoid the same pitfalls.

---

## 1. Wrong Piranha Package (conda-forge vs bioconda)

**Problem:** `conda install piranha` installed `piranha 0.11` from **conda-forge**, which is a [Python web framework](https://pypi.org/project/piranha/), NOT the bioinformatics peak caller.

**Symptom:** No `Piranha` binary found in the environment after installation.

**Solution:** Always specify the bioconda channel and version explicitly:
```bash
# WRONG — installs the Python web framework
conda install piranha

# CORRECT — installs the bioinformatics peak caller
conda install -c bioconda -c conda-forge piranha=1.2.1
```

**Lesson:** Many bioinformatics tools share names with unrelated packages on different channels. Always verify the installed package version and channel.

---

## 2. Strict Channel Priority Blocks bioconda Packages

**Problem:** With `channel_priority: strict` (recommended by bioconda docs), some older bioconda packages get excluded because conda-forge has a same-named package with higher priority.

**Symptom:**
```
LibMambaUnsatisfiableError: package piranha-1.2.1-ha5748cb_11 is excluded by strict repo priority
```

**Solution:** Temporarily use flexible priority:
```bash
conda config --set channel_priority flexible
conda install -c bioconda -c conda-forge piranha=1.2.1
```

---

## 3. Piranha Build Requires Python 2.7

**Problem:** The latest Piranha builds (build 8-11) depend on `python_abi 2.7`, which conflicts with Python 3.x environments.

**Symptom:**
```
piranha-1.2.1-ha5748cb_11 requires python_abi =2.7 *_cp27mu
```

**Solution:** Use an older build that doesn't require Python 2.7:
```bash
# Build 7 works without Python 2.7 dependency
conda install -c bioconda -c conda-forge "piranha=1.2.1=h2c4b914_7"
```

**Available builds without Python 2.7 requirement:**
- `h160c58d_6` (bamtools >=2.4.1)
- `h2c4b914_7` (bamtools >=2.5.1) ← recommended

---

## 4. Pre-binning the Genome is Unnecessary and Slow

**Problem:** Initially tried to create genome-wide 100bp bins with `bedtools makewindows`, which generates ~28 million lines for the rat genome. Writing this to a Windows-mounted drive (`/mnt/d/` on WSL) was extremely slow.

**Symptom:** `bedtools makewindows` hung for over 5 minutes with no output.

**Solution:** Piranha has built-in binning support. Use the `-z` flag:
```bash
# WRONG — slow and unnecessary
bedtools makewindows -g chrom.sizes -w 100 > genome_bins.bed
bedtools coverage -a genome_bins.bed -b reads.bed > binned_counts.bed

# CORRECT — let Piranha handle binning internally
Piranha -z 100 control.bed treatment.bed
```

**Key Piranha flags for binning:**
- `-b SIZE` — bin only the response (treatment)
- `-i SIZE` — bin only the covariates (control)
- `-z SIZE` — bin both response and covariates (most common)

---

## 5. BED Sort Order Mismatch

**Problem:** Standard BED sorting is `chrom, start` (`sort -k1,1 -k2,2n`), but Piranha internally requires `chrom, end, start, strand`.

**Symptom:**
```
ERROR: file.bed is not sorted. Required sort order is chrom, end, start, strand.
```

**Solution:** Use Piranha's `-s` flag to let it re-sort the input:
```bash
# WRONG — standard BED sort doesn't match Piranha's expectation
sort -k1,1 -k2,2n input.bed > sorted.bed
Piranha sorted.bed  # ERROR!

# CORRECT — let Piranha sort internally
Piranha -s input.bed
```

**Note:** The `-s` flag adds some overhead for large files but is much safer than trying to match Piranha's custom sort order manually.

---

## 6. GTF Chromosome Naming Mismatch

**Problem:** Ensembl GTF files use bare chromosome names (`1`, `2`, `X`, `MT`), while STAR-aligned BAM files typically use UCSC-style names (`chr1`, `chr2`, `chrX`, `chrM`).

**Symptom:** `bedtools intersect` returns zero overlaps because chromosome names don't match.

**Solution:** Convert GTF chromosome names before annotation:
```python
# Python approach (handles MT -> chrM correctly)
with open('input.gtf') as fin, open('output_chr.gtf', 'w') as fout:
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
```

**Why not use sed/awk?** On WSL with `/mnt/d/` paths, complex `awk` commands with output redirection frequently fail with "Permission denied" errors. Python is more reliable for this task.

---

## 7. Shell Command Issues on WSL `/mnt/` Paths

**Problem:** Complex shell commands involving `awk` with embedded quotes and output redirection to `/mnt/d/` paths fail with cryptic "Permission denied" errors on WSL.

**Symptom:**
```
/bin/bash: line 1: /output.tsv: Permission denied
```

**Root cause:** Shell expansion and quoting conflicts in multi-line awk/sed commands piped through bash on WSL-mounted NTFS drives.

**Solution:** Use Python for any data transformation that writes to `/mnt/` paths, or write to `/tmp/` first and then copy.

---

## Quick Reference: Piranha Command

```bash
# Basic usage: Treatment vs Control with auto-binning
Piranha -s -z 100 -p 0.05 -u 1 -x -v -o output.bed control.bed treatment.bed

# Flags explained:
#   -s          Auto-sort input files
#   -z 100      Bin both files into 100bp windows
#   -p 0.05     P-value threshold
#   -u 1        Merge adjacent significant bins (0 = no merge)
#   -x          Unstranded mode
#   -v          Verbose output
#   -o FILE     Output file
#
# Input order: [covariate(s)] response
# The LAST file is always the treatment/response.
# All preceding files are covariates (control).
```
