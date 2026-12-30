#!/usr/bin/env python3
"""
MethONTBench — ONT CpG Methylation Benchmarking Tool
Compares modkit pileup output against one or more truth sets (EM-seq / WGBS bedGraphs).
When multiple truth files are supplied they are merged by averaging across replicates.
"""

__version__ = "1.1.0"

import argparse
import gzip
import re
import sys
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
from scipy import stats

matplotlib.use("Agg")
import matplotlib.gridspec as gridspec  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LogNorm  # noqa: E402

# Canonical human chromosomes: 1–22, X, Y, M / MT, with or without the chr prefix
_CANONICAL_RE = re.compile(r"^(chr)?([1-9]|1[0-9]|2[0-2]|X|Y|M|MT)$")

# Lines to skip in BED / bedGraph files
_HEADER_PREFIXES = ("#", "track", "browser")

# Absorbs floating-point error in the "within N percentage points" comparisons
_TOLERANCE = 1e-9


# ─────────────────────────────────────────────────────────────────────────────
# I/O
# ─────────────────────────────────────────────────────────────────────────────

def open_maybe_gz(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


# ─────────────────────────────────────────────────────────────────────────────
# Loaders
# ─────────────────────────────────────────────────────────────────────────────

def load_modkit_pileup(path, min_coverage=1, mod_codes=("m",)):
    """
    Parse a modkit pileup bedMethyl file (strands combined or separate).

    When several modification codes are requested (e.g. m and h), their
    percentages are summed at each position, giving one row per site.

    Columns (no header; older modkit releases separate columns 10+ with spaces):
      0  chrom  1  start(0-based)  2  end  3  mod_code  4  score  5  strand
      6  thickStart  7  thickEnd  8  color  9  Nvalid_cov
      10 percent modified (always 0–100)
      11 Nmod  12 Ncanonical  …
    """
    print(f"[load] ONT pileup : {path}", flush=True)
    rows = []
    with open_maybe_gz(path) as fh:
        for line in fh:
            if line.startswith(_HEADER_PREFIXES):
                continue
            parts = line.split()
            if len(parts) < 11 or parts[3] not in mod_codes:
                continue
            try:
                cov  = int(parts[9])
                frac = float(parts[10]) / 100.0
            except ValueError:
                continue
            if cov < min_coverage:
                continue
            rows.append((parts[0], int(parts[1]), int(parts[2]), parts[5], cov, frac))

    df = pd.DataFrame(rows, columns=["chrom", "start", "end", "strand", "ont_cov", "ont_frac"])
    if len(set(mod_codes)) > 1:
        # Rows for different codes at one position share the same valid coverage
        df = df.groupby(["chrom", "start", "end", "strand"], sort=False, as_index=False).agg(
            ont_cov=("ont_cov", "first"), ont_frac=("ont_frac", "sum")
        )
        df["ont_frac"] = df["ont_frac"].clip(upper=1.0)
    print(f"  → {len(df):,} sites (cov ≥ {min_coverage})", flush=True)
    return df


def _read_single_bedgraph(path, min_coverage=1):
    """
    Parse one bedGraph file.

    Supported formats:
      4-col : chrom  start  end  methylation
      5-col : chrom  start  end  methylation  coverage
      6-col : chrom  start  end  methylation  Nmethylated  Nunmethylated
              (MethylDackel bedGraph, Bismark coverage)

    The methylation scale is detected once per file: if any value exceeds 1 the
    whole file is read as percentages, otherwise as fractions.

    Bismark coverage files use 1-based positions with start == end. Such rows are
    converted to 0-based, half-open coordinates.
    """
    rows = []
    n_one_based = 0
    with open_maybe_gz(path) as fh:
        for line in fh:
            if line.startswith(_HEADER_PREFIXES):
                continue
            parts = line.split()
            if len(parts) < 4:
                continue
            try:
                start, end = int(parts[1]), int(parts[2])
                val = float(parts[3])
                # In the 6-column format, coverage is the sum of the two counts.
                if len(parts) >= 6 and parts[4].lstrip("-").isdigit() and parts[5].lstrip("-").isdigit():
                    cov = int(parts[4]) + int(parts[5])
                elif len(parts) >= 5 and parts[4].lstrip("-").isdigit():
                    cov = int(parts[4])
                else:
                    cov = None
            except (ValueError, IndexError):
                continue
            if cov is not None and cov < min_coverage:
                continue
            if start == end:
                start -= 1
                n_one_based += 1
            rows.append((parts[0], start, end, cov, val))

    df = pd.DataFrame(rows, columns=["chrom", "start", "end", "truth_cov", "truth_frac"])
    if n_one_based:
        print(f"  → {n_one_based:,} rows converted from 1-based positions", flush=True)
    if len(df):
        lo, hi = df["truth_frac"].min(), df["truth_frac"].max()
        if lo < 0 or hi > 100:
            sys.exit(f"[error] {path}: column 4 ranges from {lo:g} to {hi:g}. "
                     "Expected methylation as a fraction (0–1) or percentage (0–100).")
        if hi > 1:
            df["truth_frac"] /= 100.0
    return df


def load_truth_bedgraph(paths, min_coverage=1, save_merged=None, n_threads=1):
    """
    Load one or more truth bedGraph files.
    When multiple files are given, an outer join is performed and methylation
    fractions are averaged across the replicates that cover each site.
    """
    if len(paths) == 1:
        print(f"[load] truth bedGraph : {paths[0]}", flush=True)
        df = _read_single_bedgraph(paths[0], min_coverage)
        print(f"  → {len(df):,} sites loaded", flush=True)
        return df

    # ── Multiple replicates ───────────────────────────────────────────────────
    print(f"[merge-truth] merging {len(paths)} truth bedGraphs …", flush=True)

    def _load_indexed(args):
        idx, p, min_cov = args
        print(f"  [{idx+1}/{len(paths)}] {p}", flush=True)
        df = _read_single_bedgraph(p, min_cov)
        df = df.rename(columns={"truth_frac": f"meth{idx}", "truth_cov": f"cov{idx}"})
        print(f"    → {len(df):,} sites", flush=True)
        return df[["chrom", "start", "end", f"meth{idx}"]]

    tasks = [(i, p, min_coverage) for i, p in enumerate(paths)]
    if n_threads >= 2:
        with ThreadPoolExecutor(max_workers=min(n_threads, len(paths))) as pool:
            dfs = list(pool.map(_load_indexed, tasks))
    else:
        dfs = [_load_indexed(t) for t in tasks]

    # Outer-join on position so no site is discarded just because one replicate missed it
    merged = dfs[0]
    for other in dfs[1:]:
        merged = merged.merge(other, on=["chrom", "start", "end"], how="outer")

    meth_cols = [c for c in merged.columns if c.startswith("meth")]
    merged["truth_frac"] = merged[meth_cols].mean(axis=1)
    merged = merged[["chrom", "start", "end", "truth_frac"]].dropna()
    merged["truth_cov"]  = None    # no single coverage after averaging

    print(f"  → {len(merged):,} sites after averaging {len(paths)} replicates", flush=True)

    if save_merged:
        out = Path(save_merged)
        merged[["chrom", "start", "end", "truth_frac"]].to_csv(
            out, sep="\t", header=False, index=False, float_format="%.6f"
        )
        print(f"  → merged truth saved → {out}", flush=True)

    return merged


# ─────────────────────────────────────────────────────────────────────────────
# Metrics
# ─────────────────────────────────────────────────────────────────────────────

def compute_metrics(ont, truth):
    diff     = ont - truth
    abs_diff = np.abs(diff)
    pearson_r,  pearson_p  = stats.pearsonr(ont, truth)
    spearman_r, spearman_p = stats.spearmanr(ont, truth)
    mae  = float(np.mean(abs_diff))
    rmse = float(np.sqrt(np.mean(diff ** 2)))
    ss_res = np.sum(diff ** 2)
    ss_tot = np.sum((truth - np.mean(truth)) ** 2)
    r2     = float(1 - ss_res / ss_tot) if ss_tot > 0 else float("nan")
    return {
        "n_sites":      len(ont),
        "pearson_r":    round(pearson_r,    6),
        "pearson_p":    pearson_p,
        "spearman_r":   round(spearman_r,   6),
        "spearman_p":   spearman_p,
        "mae":          round(mae,           6),
        "rmse":         round(rmse,          6),
        "r2":           round(r2,            6),
        "mean_ont":     round(float(np.mean(ont)),    6),
        "mean_truth":   round(float(np.mean(truth)),  6),
        "median_ont":   round(float(np.median(ont)),  6),
        "median_truth": round(float(np.median(truth)),6),
        "within_10pct": float(np.mean(abs_diff <= 0.10 + _TOLERANCE)),
        "within_20pct": float(np.mean(abs_diff <= 0.20 + _TOLERANCE)),
    }


def _chr_metrics_worker(args):
    """Module-level so ProcessPoolExecutor can pickle it."""
    chrom, ont_vals, truth_vals = args
    if len(ont_vals) < 20:
        return chrom, None, len(ont_vals)
    r, _ = stats.pearsonr(ont_vals, truth_vals)
    return chrom, round(r, 6), len(ont_vals)


def compute_per_chrom_metrics(merged, n_workers):
    chroms     = merged["chrom"].values
    ont_vals   = merged["ont_frac"].values
    truth_vals = merged["truth_frac"].values

    unique_chroms = sorted(set(chroms), key=lambda c: (
        int(c.replace("chr", "")) if c.replace("chr", "").isdigit() else 99, c
    ))
    tasks = [(ch, ont_vals[chroms == ch], truth_vals[chroms == ch]) for ch in unique_chroms]

    if n_workers > 1:
        with ProcessPoolExecutor(max_workers=n_workers) as pool:
            results = list(pool.map(_chr_metrics_worker, tasks))
    else:
        results = [_chr_metrics_worker(t) for t in tasks]

    return [(ch, r, n) for ch, r, n in results if r is not None]


# ─────────────────────────────────────────────────────────────────────────────
# Plots
# ─────────────────────────────────────────────────────────────────────────────

def make_plots(merged, metrics, chr_stats, out_dir, prefix):
    ont   = merged["ont_frac"].values
    truth = merged["truth_frac"].values
    diff  = ont - truth

    fig = plt.figure(figsize=(16, 12))
    fig.suptitle(
        f"MethONTBench  |  n={metrics['n_sites']:,}  "
        f"Pearson r={metrics['pearson_r']:.4f}  Spearman ρ={metrics['spearman_r']:.4f}",
        fontsize=13, fontweight="bold", y=0.95,
    )
    gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.38, wspace=0.35)

    # 1. Density scatter
    ax = fig.add_subplot(gs[0, 0])
    h  = ax.hist2d(truth, ont, bins=100, cmap="Blues", norm=LogNorm())
    fig.colorbar(h[3], ax=ax, label="CpG sites (log scale)")
    ax.plot([0, 1], [0, 1], "r--", lw=1, label="y=x")
    ax.set_xlabel("Truth methylation"); ax.set_ylabel("ONT methylation")
    ax.set_title("Density scatter"); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    ax.legend(fontsize=8)

    # 2. Bland–Altman
    ax = fig.add_subplot(gs[0, 1])
    md, sd = np.mean(diff), np.std(diff)
    ax.scatter((ont + truth) / 2, diff, alpha=0.15, s=1, color="steelblue")
    ax.axhline(md,            color="red",    lw=1.2, label=f"mean={md:.4f}")
    ax.axhline(md + 1.96 * sd, color="orange", lw=1, ls="--", label="±1.96 SD")
    ax.axhline(md - 1.96 * sd, color="orange", lw=1, ls="--")
    ax.set_xlabel("Mean (ONT+Truth)/2"); ax.set_ylabel("ONT − Truth")
    ax.set_title("Bland–Altman"); ax.legend(fontsize=7)

    # 3. Error distribution
    ax = fig.add_subplot(gs[0, 2])
    ax.hist(diff, bins=100, color="steelblue", edgecolor="none")
    ax.axvline(0, color="red", lw=1.2, ls="--")
    ax.set_xlabel("ONT − Truth"); ax.set_ylabel("Count")
    ax.set_title(f"Error distribution  MAE={metrics['mae']:.4f}  RMSE={metrics['rmse']:.4f}")

    # 4. Methylation distributions
    ax = fig.add_subplot(gs[1, 0])
    ax.hist(truth, bins=50, alpha=0.6, color="orange",    label="Truth", density=True)
    ax.hist(ont,   bins=50, alpha=0.6, color="steelblue", label="ONT",   density=True)
    ax.set_xlabel("Methylation fraction"); ax.set_ylabel("Density")
    ax.set_title("Methylation distribution"); ax.legend(fontsize=8)

    # 5. Per-chromosome Pearson r
    ax = fig.add_subplot(gs[1, 1])
    if chr_stats:
        labels = [c for c, _, _ in chr_stats]
        chr_r  = [r for _, r, _ in chr_stats]
        chr_n  = [n for _, _, n in chr_stats]
        colors = ["steelblue" if r >= 0.9 else "orange" if r >= 0.7 else "red" for r in chr_r]
        ax.barh(labels, chr_r, color=colors); ax.set_xlim(0, 1)
        for i, (r, n) in enumerate(zip(chr_r, chr_n)):
            inside = r >= 0.4
            ax.text(0.02 if inside else max(r, 0) + 0.02, i, f"{r:.3f} (n={n:,})", va="center",
                    fontsize=6, color="white" if inside else "black")
        ax.invert_yaxis()
    ax.set_xlabel("Pearson r"); ax.set_title("Per-chromosome Pearson r")

    # 6. Error vs ONT coverage deciles
    ax  = fig.add_subplot(gs[1, 2])
    cov = merged["ont_cov"].values
    abs_err  = np.abs(diff)
    cov_bins = np.unique(np.percentile(cov, np.arange(0, 101, 10)))
    if len(cov_bins) == 1:      # every site has the same coverage
        cov_bins = np.repeat(cov_bins, 2)
        bin_idx  = np.ones(len(cov), dtype=int)
    else:                       # the last bin includes the maximum
        bin_idx  = np.digitize(cov, cov_bins).clip(max=len(cov_bins) - 1)
    medians  = [np.median(abs_err[bin_idx == i]) for i in range(1, len(cov_bins))]
    labels   = [f"{int(cov_bins[i])}–{int(cov_bins[i+1])}" for i in range(len(cov_bins) - 1)]
    ax.bar(range(len(medians)), medians, color="steelblue")
    ax.set_xticks(range(len(medians)))
    ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=6)
    ax.set_xlabel("ONT coverage bin"); ax.set_ylabel("Median |ONT − Truth|")
    ax.set_title("Error vs coverage")

    out_path = out_dir / f"{prefix}_benchmark.png"
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"[plot]    saved → {out_path}", flush=True)


# ─────────────────────────────────────────────────────────────────────────────
# CLI
# ─────────────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        prog="methontbench",
        description="Benchmark ONT CpG methylation (modkit pileup) against EM-seq / WGBS truth sets.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Single truth file
  methontbench.py --ont pileup.bed.gz --truth emseq.bedGraph.gz

  # Multiple replicates (auto-merged by averaging)
  methontbench.py --ont pileup.bed.gz --truth rep1.bedGraph.gz rep2.bedGraph.gz rep3.bedGraph.gz

  # Save the merged truth, exclude chrY and chrM, use 8 threads
  methontbench.py --ont pileup.bed.gz --truth rep*.bedGraph.gz \\
      --save-merged-truth merged_truth.bed \\
      --exclude-sex-mito --threads 8 --prefix hg002 --output-dir results/
""",
    )

    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")

    # ── Required ──────────────────────────────────────────────────────────────
    parser.add_argument("--ont",   required=True,
                        help="modkit pileup BED file (gzipped or plain)")
    parser.add_argument("--truth", required=True, nargs="+", metavar="BEDGRAPH",
                        help="One or more truth bedGraph files (EM-seq / WGBS). "
                             "When multiple files are supplied they are merged by "
                             "averaging methylation fractions across replicates.")

    # ── Coverage filters ──────────────────────────────────────────────────────
    parser.add_argument("--min-cov-ont",   type=int, default=5,
                        help="Minimum ONT read coverage per site (default: 5)")
    parser.add_argument("--min-cov-truth", type=int, default=1,
                        help="Minimum truth coverage per site, applied to each file (default: 1; "
                             "ignored if the truth file has no coverage column)")

    # ── Merge truth options ───────────────────────────────────────────────────
    parser.add_argument("--save-merged-truth", metavar="PATH",
                        help="Save the averaged truth bedGraph to this path "
                             "(only relevant when multiple --truth files are given)")

    # ── Site filters ──────────────────────────────────────────────────────────
    parser.add_argument("--canonical-only", action="store_true",
                        help="Keep only canonical chromosomes (chr1–chr22, chrX, chrY, chrM). "
                             "Removes unplaced/alternative contigs such as chrUn_*, "
                             "chr*_random, chrEBV, etc.")
    parser.add_argument("--exclude-sex-mito", action="store_true",
                        help="Exclude chrY and chrM / chrMT from analysis. chrX is kept.")

    # ── Modification code ─────────────────────────────────────────────────────
    parser.add_argument("--mod-codes", default="m",
                        help="Comma-separated modkit modification codes. Several codes are "
                             "summed per site, e.g. m,h for 5mC + 5hmC (default: m)")

    # ── Performance ───────────────────────────────────────────────────────────
    parser.add_argument("--threads", type=int, default=1,
                        help="Number of parallel threads/processes. "
                             "≥2 loads files concurrently and parallelises per-chromosome "
                             "statistics. (default: 1)")

    # ── Output ───────────────────────────────────────────────────────────────
    parser.add_argument("--output-dir", default="results",
                        help="Output directory (created if absent, default: results)")
    parser.add_argument("--prefix", default="benchmark",
                        help="Prefix for all output files (default: benchmark)")
    parser.add_argument("--no-plot", action="store_true",
                        help="Skip generating the summary figure")

    args = parser.parse_args()

    for path in [args.ont, *args.truth]:
        if not Path(path).exists():
            parser.error(f"file not found: {path}")

    out_dir   = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    mod_codes = tuple(c.strip() for c in args.mod_codes.split(","))
    n_threads = max(1, args.threads)

    # ── Load files ────────────────────────────────────────────────────────────
    if n_threads >= 2 and len(args.truth) == 1:
        # Load ONT and single truth concurrently
        print(f"[threads] loading files concurrently ({n_threads} threads)", flush=True)
        with ThreadPoolExecutor(max_workers=2) as pool:
            f_ont   = pool.submit(load_modkit_pileup, args.ont, args.min_cov_ont, mod_codes)
            f_truth = pool.submit(load_truth_bedgraph, args.truth, args.min_cov_truth,
                                  args.save_merged_truth, 1)
            ont_df   = f_ont.result()
            truth_df = f_truth.result()
    else:
        ont_df   = load_modkit_pileup(args.ont, args.min_cov_ont, mod_codes)
        truth_df = load_truth_bedgraph(args.truth, args.min_cov_truth,
                                       args.save_merged_truth, n_threads)

    # ── Merge ─────────────────────────────────────────────────────────────────
    print("[merge]   intersecting on (chrom, start) …", flush=True)
    merged = ont_df.merge(
        truth_df[["chrom", "start", "truth_cov", "truth_frac"]], on=["chrom", "start"], how="inner"
    )
    print(f"  → {len(merged):,} overlapping CpG sites", flush=True)

    if len(merged) == 0:
        sys.exit("[error] No overlapping sites found. "
                 "Check that both files use the same reference and chromosome names, "
                 "and that --mod-codes matches the pileup.")

    # ── Canonical chromosomes only ────────────────────────────────────────────
    if args.canonical_only:
        before = len(merged)
        mask   = merged["chrom"].map(lambda c: bool(_CANONICAL_RE.match(c)))
        merged = merged[mask].copy()
        print(f"[filter]  canonical only → {len(merged):,} sites "
              f"({before - len(merged):,} non-canonical removed)", flush=True)

    # ── Exclude chrM / chrY ───────────────────────────────────────────────────
    if args.exclude_sex_mito:
        _excl  = {"chrM", "chrMT", "chrY", "M", "MT", "Y"}
        before = len(merged)
        merged = merged[~merged["chrom"].isin(_excl)].copy()
        print(f"[filter]  excluded chrM/chrMT/chrY → {len(merged):,} sites "
              f"({before - len(merged):,} removed)", flush=True)

    if len(merged) < 2:
        sys.exit(f"[error] {len(merged)} site(s) remain after filtering; at least 2 are needed.")

    # ── Global metrics ────────────────────────────────────────────────────────
    metrics = compute_metrics(merged["ont_frac"].values, merged["truth_frac"].values)

    # ── Per-chromosome metrics ────────────────────────────────────────────────
    print(f"[stats]   per-chromosome Pearson r "
          f"({'parallel' if n_threads >= 2 else 'serial'}) …", flush=True)
    chr_stats = compute_per_chrom_metrics(merged, n_workers=n_threads)

    # ── Write outputs ─────────────────────────────────────────────────────────
    summary_path = out_dir / f"{args.prefix}_metrics.tsv"
    with open(summary_path, "w") as fh:
        fh.write("metric\tvalue\n")
        for k, v in metrics.items():
            fh.write(f"{k}\t{v}\n")
        fh.write("\nchrom\tpearson_r\tn_sites\n")
        for ch, r, n in chr_stats:
            fh.write(f"{ch}\t{r}\t{n}\n")
    print(f"[metrics] saved → {summary_path}", flush=True)

    merged_path = out_dir / f"{args.prefix}_merged.tsv.gz"
    merged[["chrom", "start", "end", "strand", "ont_cov", "ont_frac",
            "truth_cov", "truth_frac"]].to_csv(merged_path, sep="\t", index=False)
    print(f"[data]    saved → {merged_path}", flush=True)

    # ── Console summary ───────────────────────────────────────────────────────
    print()
    print("=" * 52)
    print("  MethONTBench — Summary")
    print("=" * 52)
    print(f"  Overlapping CpG sites : {metrics['n_sites']:>12,}")
    print(f"  Mean ONT fraction     : {metrics['mean_ont']:>12.4f}")
    print(f"  Mean truth fraction   : {metrics['mean_truth']:>12.4f}")
    print(f"  Pearson  r            : {metrics['pearson_r']:>12.4f}  (p={metrics['pearson_p']:.2e})")
    print(f"  Spearman ρ            : {metrics['spearman_r']:>12.4f}  (p={metrics['spearman_p']:.2e})")
    print(f"  MAE                   : {metrics['mae']:>12.4f}")
    print(f"  RMSE                  : {metrics['rmse']:>12.4f}")
    print(f"  R²                    : {metrics['r2']:>12.4f}")
    print(f"  Within 10 pct-pts     : {metrics['within_10pct']*100:>11.1f}%")
    print(f"  Within 20 pct-pts     : {metrics['within_20pct']*100:>11.1f}%")
    print("=" * 52)

    # ── Plots ─────────────────────────────────────────────────────────────────
    if not args.no_plot:
        try:
            make_plots(merged, metrics, chr_stats, out_dir, args.prefix)
        except Exception as e:
            print(f"[warn] plotting failed: {e}")


if __name__ == "__main__":
    main()
