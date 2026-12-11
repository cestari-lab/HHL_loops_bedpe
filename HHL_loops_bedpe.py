#!/usr/bin/env python3
"""
HHL_to_bedpe.py
===============
Runs the same HHL loop-calling pipeline as HHL_plots.py (identical dead-bin
detection, global power-law decay fit, per-bin local cutoff, and
fold-over-expected thresholding) on one cis-contact TSV per chromosome, and
writes ALL called loops from ALL chromosomes into a single combined BEDPE
file instead of drawing plots.

Output columns (tab-separated, header included)
------------------------------------------------
chr1  s1  e1  chr2  s2  e2  name  score  strand1  strand2  fold  dist_kb  anchor_enriched

  chr1/s1/e1, chr2/s2/e2 : loop anchor bin coordinates (bin = BIN_SIZE bp)
  name                   : "<chrom>_loop_<i>" (1-indexed per chromosome)
  score                  : raw contact score from the input TSV
  strand1 / strand2      : "." (no strand info in HHL contact TSVs)
  fold                   : observed score / expected score from the global
                            power-law decay fit (same "fold" used for the
                            >= FOLD_THRESHOLD cutoff)
  dist_kb                : anchor-to-anchor distance in kb
  anchor_enriched         : True if either anchor bin was flagged as an
                            enriched anchor (>2x the mean loops-per-anchor),
                            same flagging logic as HHL_plots.py's orange dots

Usage
-----
  # Single chromosome
  python HHL_to_bedpe.py --input LmxM379c_chr.01_cis.tsv --output chr01_loops.bedpe

  # All chromosomes -> one combined bedpe
  python HHL_to_bedpe.py --input WT_tsv_files/*.tsv --output all_chroms_loops.bedpe

  # With chrom sizes (affects decay-fit window and min loop distance, same as HHL_plots.py)
  python HHL_to_bedpe.py --input WT_tsv_files/*.tsv --chrom-sizes genome.chrom.sizes \
      --output all_chroms_loops.bedpe
"""

import argparse
import glob
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import curve_fit

# ── Parameters (identical to HHL_plots.py) ─────────────────────────────────
BIN_SIZE           = 5000
FOLD_THRESHOLD      = 3.5
MIN_DIST_BINS       = 4
DEAD_LOW_PCT        = 5
DEAD_HIGH_PCT       = 99
LOCAL_FIT_MIN       = 8
LOCAL_FIT_MAX       = 50
GLOBAL_FIT_MIN      = 8
GLOBAL_FIT_MAX      = 100   # overridden dynamically per chromosome (see fit_global_decay)
ANCHOR_ENRICH_MULT  = 2.0
# ─────────────────────────────────────────────────────────────────────────────

BEDPE_HEADER = ["chr1", "s1", "e1", "chr2", "s2", "e2",
                "name", "score", "strand1", "strand2", "fold", "dist_kb", "anchor_enriched"]


# ══════════════════════════════════════════════════════════════════════════════
#  I/O
# ══════════════════════════════════════════════════════════════════════════════

def load_contacts(path):
    df = pd.read_csv(path, sep="\t", header=None,
                     names=["chr1", "s1", "e1", "chr2", "s2", "e2", "score"])
    mask = df["s1"] > df["s2"]
    df.loc[mask, ["s1", "e1", "s2", "e2"]] = df.loc[mask, ["s2", "e2", "s1", "e1"]].values
    df["dist"] = ((df["s2"] - df["s1"]) // BIN_SIZE).astype(int)
    return df


# ══════════════════════════════════════════════════════════════════════════════
#  Dead bin detection (identical to HHL_plots.py)
# ══════════════════════════════════════════════════════════════════════════════

def find_dead_bins(df):
    as_s1 = df.groupby("s1")["score"].median()
    as_s2 = df.groupby("s2")["score"].median()
    combined = pd.concat([as_s1, as_s2]).groupby(level=0).median()
    lo = np.percentile(combined.values, DEAD_LOW_PCT)
    hi = np.percentile(combined.values, DEAD_HIGH_PCT)
    dead = set(combined[(combined < lo) | (combined > hi)].index)
    run = []
    for b in sorted(combined.index):
        if combined[b] < lo:
            run.append(b)
        else:
            if len(run) >= 3:
                dead.update(run)
            run = []
    if len(run) >= 3:
        dead.update(run)
    return dead


# ══════════════════════════════════════════════════════════════════════════════
#  Power-law helpers (identical to HHL_plots.py)
# ══════════════════════════════════════════════════════════════════════════════

def _power_law(d, a, b):
    return a * np.power(d, b)


def fit_global_decay(df, chrom_size_bp=None):
    """
    Fit power-law decay with window scaled to chromosome size.
      < 20 bins  : use all available distances >= 2
      20-100 bins: use 20%-80% of max dist
      > 100 bins : use 5%-60% of max dist, min 8 bins inner bound
    """
    max_dist = int(df["dist"].max())
    n_bins   = len(df["s1"].unique())

    if n_bins < 20:
        d_min = 2
        d_max = max(max_dist - 1, d_min + 1)
    elif n_bins < 100:
        d_min = max(2, int(max_dist * 0.05))
        d_max = int(max_dist * 0.80)
    else:
        d_min = max(GLOBAL_FIT_MIN, int(max_dist * 0.02))
        d_max = int(max_dist * 0.60)

    d_max = max(d_max, d_min + 3)  # always at least 4 points

    clean = df[(df["dist"] >= d_min) & (df["dist"] <= d_max) & (df["dist"] > 0)]
    med = clean.groupby("dist")["score"].median()
    med = med[med > 0]

    if len(med) < 3:
        # last resort: use everything > 0
        med = df[df["dist"] > 0].groupby("dist")["score"].median()
        med = med[med > 0]
    if len(med) < 2:
        raise RuntimeError("Not enough data for global decay fit.")

    b, log_a = np.polyfit(np.log(med.index.values.astype(float)),
                          np.log(med.values.astype(float)), 1)
    return float(np.exp(log_a)), float(b)


def expected_score(dist_array, a, b):
    d = np.where(dist_array == 0, 0.3, dist_array.astype(float))
    return a * np.power(d, b)


def get_min_loop_dist(chrom_size_bp=None, df=None):
    """Min loop distance = 10% of chromosome length in bins, min 4 bins."""
    if chrom_size_bp is not None:
        n_bins = chrom_size_bp // BIN_SIZE
    else:
        n_bins = len(df["s1"].unique()) if df is not None else 60
    return max(4, int(n_bins * 0.10))


def get_per_bin_cutoff(sub):
    far = sub[(sub["dist"] >= LOCAL_FIT_MIN) & (sub["dist"] <= LOCAL_FIT_MAX)]
    if len(far) < 4:
        return LOCAL_FIT_MIN
    try:
        popt, _ = curve_fit(_power_law,
                            far["dist"].values.astype(float),
                            np.maximum(far["score"].values, 1e-9),
                            p0=[far["score"].max(), -0.8], maxfev=2000)
        a, b = popt
    except Exception:
        return LOCAL_FIT_MIN
    cutoff = LOCAL_FIT_MIN
    for d in range(LOCAL_FIT_MIN - 1, 0, -1):
        row = sub[sub["dist"] == d]
        if row.empty:
            continue
        obs = row["score"].values[0]
        exp = _power_law(d, a, b)
        if exp > 0 and obs / exp > 1.5:
            cutoff = d + 1
            break
    return cutoff


# ══════════════════════════════════════════════════════════════════════════════
#  Loop calling (identical to HHL_plots.py)
# ══════════════════════════════════════════════════════════════════════════════

def call_loops(df, a_g, b_g, dead_bins, chrom_size_bp=None):
    df2 = df.copy()
    df2["expected"] = expected_score(df2["dist"].values, a_g, b_g)
    df2["fold"]     = df2["score"] / np.maximum(df2["expected"], 1e-12)

    loop_set    = set()
    flagged_set = set()
    loop_rows   = {}   # (s1, s2) -> best-matching row (for score/fold/dist lookup)

    min_dist = get_min_loop_dist(chrom_size_bp=chrom_size_bp, df=df2)

    for anchor, grp in df2.groupby("s1"):
        cutoff = get_per_bin_cutoff(grp)
        mask = (
            (grp["dist"] >= min_dist) &
            (~grp["s1"].isin(dead_bins)) &
            (~grp["s2"].isin(dead_bins)) &
            (grp["dist"] > cutoff) &
            (grp["fold"] >= FOLD_THRESHOLD)
        )
        for _, row in grp[mask].iterrows():
            key = (int(row["s1"]), int(row["s2"]))
            loop_set.add(key)
            loop_rows[key] = row

    # anchor-enriched flagging
    anchor_counts = Counter()
    for s1, s2 in loop_set:
        anchor_counts[s1] += 1
        anchor_counts[s2] += 1
    if anchor_counts:
        mean_lpa = np.mean(list(anchor_counts.values()))
        enriched = {b for b, c in anchor_counts.items() if c > ANCHOR_ENRICH_MULT * mean_lpa}
        for s1, s2 in loop_set:
            if s1 in enriched or s2 in enriched:
                flagged_set.add((s1, s2))

    return loop_set, flagged_set, loop_rows


# ══════════════════════════════════════════════════════════════════════════════
#  Per-chromosome pipeline → list of BEDPE rows
# ══════════════════════════════════════════════════════════════════════════════

def process_chrom_to_rows(tsv_path, chrom_sizes=None):
    print(f"\n── {Path(tsv_path).name} ──")
    df = load_contacts(tsv_path)
    chrom   = df["chr1"].iloc[0]
    anchors = sorted(df["s1"].unique())
    print(f"   Chrom: {chrom}  |  Bins: {len(anchors)}  |  Contacts: {len(df):,}")

    chrom_size_bp                    = chrom_sizes.get(chrom) if chrom_sizes else None
    dead_bins                        = find_dead_bins(df)
    a_g, b_g                         = fit_global_decay(df, chrom_size_bp=chrom_size_bp)
    loop_set, flagged_set, loop_rows = call_loops(df, a_g, b_g, dead_bins, chrom_size_bp=chrom_size_bp)

    print(f"   Decay fit: score = {a_g:.2f} x dist^{b_g:.3f}")
    print(f"   Dead bins: {len(dead_bins)}  |  Loop calls: {len(loop_set)}  |  "
          f"Flagged (enriched anchor): {len(flagged_set)}")

    rows = []
    for i, (s1, s2) in enumerate(sorted(loop_set), start=1):
        row = loop_rows[(s1, s2)]
        rows.append({
            "chr1":            chrom,
            "s1":              s1,
            "e1":              s1 + BIN_SIZE,
            "chr2":            chrom,
            "s2":              s2,
            "e2":              s2 + BIN_SIZE,
            "name":            f"{chrom}_loop_{i}",
            "score":           row["score"],
            "strand1":         ".",
            "strand2":         ".",
            "fold":            round(float(row["fold"]), 3),
            "dist_kb":         round((s2 - s1) / 1000, 1),
            "anchor_enriched": (s1, s2) in flagged_set,
        })

    return rows


# ══════════════════════════════════════════════════════════════════════════════
#  CLI
# ══════════════════════════════════════════════════════════════════════════════

def parse_args():
    p = argparse.ArgumentParser(
        description="HHL_to_bedpe — run HHL loop-calling pipeline and write all loops "
                     "(all chromosomes) to a single combined BEDPE file."
    )
    p.add_argument("--input", nargs="+", required=True,
                   help="One or more cis-contact TSV files, one per chromosome (globs OK)")
    p.add_argument("--output", required=True,
                   help="Output combined BEDPE path")
    p.add_argument("--chrom-sizes", default=None,
                   help="Optional chrom.sizes file (2-col TSV: chrom<tab>size_bp). "
                        "Used to set per-chromosome decay fit windows (same as HHL_plots.py).")
    return p.parse_args()


def resolve_inputs(patterns):
    paths = []
    for pat in patterns:
        expanded = glob.glob(pat)
        paths.extend(expanded if expanded else [pat])
    return sorted(set(paths))


def load_chrom_sizes(path):
    """Load a 2-column chrom.sizes TSV into a dict {chrom_name: size_bp}."""
    sizes = {}
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            parts = line.split()
            if len(parts) >= 2:
                sizes[parts[0]] = int(parts[1])
    return sizes


def main():
    args  = parse_args()
    files = resolve_inputs(args.input)
    if not files:
        sys.exit("ERROR: No input files found.")

    chrom_sizes = None
    if args.chrom_sizes:
        chrom_sizes = load_chrom_sizes(args.chrom_sizes)
        print(f"Loaded chrom sizes for {len(chrom_sizes)} sequences.")

    all_rows = []
    for f in files:
        all_rows.extend(process_chrom_to_rows(f, chrom_sizes=chrom_sizes))

    out_df = pd.DataFrame(all_rows, columns=BEDPE_HEADER)
    out_df.to_csv(args.output, sep="\t", index=False)

    print(f"\nTotal loops written: {len(out_df)} across {len(files)} chromosomes")
    print(f"BEDPE written -> {args.output}\n")


if __name__ == "__main__":
    main()
