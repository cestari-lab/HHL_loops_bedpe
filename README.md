# HHL_loops_bedpe

Calls chromatin loops from cis Hi-C contacts (one TSV per chromosome) using the HHL loop-calling method, and writes the loops from **all chromosomes into one BEDPE file**.

It uses the same calling logic as `HHL_plots.py` (dead-bin detection, power-law decay fit, per-bin local cutoff, fold-over-expected threshold), but writes a table instead of drawing plots.

## How it calls loops

For each chromosome:

1. **Dead bins:** bins whose median contact score is below the 5th or above the 99th percentile are removed. So are runs of 3 or more low bins in a row.
2. **Expected contacts:** a power-law decay (`score = a × distance^b`) is fitted to the median score at each distance. The fitting window scales with the number of bins on the chromosome.
3. **Fold enrichment:** each contact's fold = observed score ÷ expected score.
4. **Per-bin cutoff:** for each anchor bin, a local power-law fit finds where the near-diagonal excess ends. Contacts closer than that are ignored.
5. **Loop call:** a contact is a loop if it passes all of these:
   - fold ≥ 3.5
   - distance ≥ the minimum loop distance (10% of the chromosome length in bins, at least 4 bins)
   - distance > the per-bin cutoff
   - neither anchor is a dead bin
6. **Enriched anchors:** loops whose anchor takes part in more than 2× the average number of loops per anchor are flagged.

## Requirements

```bash
pip install numpy pandas scipy
```

## Input

One tab-separated file per chromosome, **no header**, 7 columns:

```
chr1  start1  end1  chr2  start2  end2  score
```

Bins must be 5 kb (`BIN_SIZE = 5000`). Only cis contacts (same chromosome) are expected.

Optional: a `chrom.sizes` file (2 columns: `chrom  size_bp`), used to set the minimum loop distance from the real chromosome length.

## Usage

```bash
# One chromosome
python HHL_loops_bedpe.py --input LmxM379c_chr.01_cis.tsv --output chr01_loops.bedpe

# All chromosomes -> one combined BEDPE
python HHL_loops_bedpe.py --input WT_tsv_files/*.tsv --output all_chroms_loops.bedpe

# With chromosome sizes
python HHL_loops_bedpe.py --input WT_tsv_files/*.tsv --chrom-sizes genome.chrom.sizes \
    --output all_chroms_loops.bedpe
```

## Output

A tab-separated BEDPE file **with a header**:

| Column | Meaning |
|---|---|
| `chr1 s1 e1` / `chr2 s2 e2` | Loop anchor bins |
| `name` | `<chrom>_loop_<n>` |
| `score` | Raw contact score from the input |
| `strand1 strand2` | `.` (no strand information) |
| `fold` | Observed ÷ expected (power-law fit) |
| `dist_kb` | Distance between anchors in kb |
| `anchor_enriched` | `True` if either anchor is an enriched (hub) anchor |

Because the file has a header line, skip it when loading into tools that expect plain BEDPE (e.g. `tail -n +2 loops.bedpe > loops_noheader.bedpe`).

## Parameters

These are set at the top of the script:

| Parameter | Default | Meaning |
|---|---|---|
| `BIN_SIZE` | 5000 | Bin size in bp |
| `FOLD_THRESHOLD` | 3.5 | Minimum observed/expected fold for a loop |
| `MIN_DIST_BINS` | 4 | Lower limit for the minimum loop distance |
| `DEAD_LOW_PCT` / `DEAD_HIGH_PCT` | 5 / 99 | Percentiles for dead-bin removal |
| `LOCAL_FIT_MIN` / `LOCAL_FIT_MAX` | 8 / 50 | Distance range (bins) for the per-bin local fit |
| `GLOBAL_FIT_MIN` | 8 | Smallest distance (bins) used in the global fit on large chromosomes |
| `ANCHOR_ENRICH_MULT` | 2.0 | Multiple of mean loops-per-anchor that flags an enriched anchor |

