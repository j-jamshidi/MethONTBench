# MethONTBench

A command-line tool for benchmarking Oxford Nanopore Technology (ONT) CpG methylation calls against short-read bisulfite sequencing truth sets (EM-Seq / WGBS).

Takes a **modkit pileup** BED file as the query and one or more **bedGraph** files as the truth. When multiple truth replicates are provided they are automatically merged by position-wise averaging before comparison.

---

## Features

- Accepts gzipped or plain BED / bedGraph inputs
- Auto-merges multiple truth replicates (outer join + mean across replicates)
- Filters by minimum coverage (ONT and/or truth)
- Optionally excludes chrY and chrM / chrMT
- Parallel loading and per-chromosome statistics via `--threads`
- Computes: Pearson r, Spearman ρ, MAE, RMSE, R², concordance at ±10 / ±20 pct-pts
- Per-chromosome Pearson r breakdown
- 6-panel summary figure (density scatter, Bland–Altman, error distribution, methylation histograms, per-chromosome r, error vs coverage)
- Outputs: metrics TSV, merged site table (gzipped TSV), PNG figure

---

## Requirements

- Python ≥ 3.9
- numpy, pandas, scipy, matplotlib

Install dependencies:

```bash
pip install -r requirements.txt
```

---

## Installation

```bash
git clone https://github.com/j-jamshidi/MethONTBench.git
cd MethONTBench
pip install -r requirements.txt
chmod +x methontbench.py
```

---

## Input formats

### ONT pileup (`--ont`)

Output of [`modkit pileup`](https://nanoporetech.github.io/modkit/) in BED format, either per-strand or combine-strand mode. The script reads the standard 18-column modkit BED. The `fraction_modified` column (column 11) is accepted in either 0–100 (modkit default) or 0–1 format.

Example first line:
```
chr1  10468  10469  m  28  .  10468  10469  255,0,0  28  92.86  26  2  0  0  7  1  1
```

### Truth bedGraph (`--truth`)

Standard 4-column bedGraph or the extended 6-column format produced by bismark / MethylDackel:

```
# 4-column
chr1  10468  10470  50.0

# 6-column (chrom start end pct Nmod Ntotal)
chr1  10468  10470  50.0  1  2
```

Methylation values are auto-detected: values > 1 are treated as percentages and divided by 100.

---

## Usage

### Single truth file

```bash
python methontbench.py \
    --ont   pileup.bed.gz \
    --truth emseq_rep1.bedGraph.gz \
    --min-cov-ont 5 \
    --prefix hg002 \
    --output-dir results/
```

### Multiple truth replicates (auto-merged)

```bash
python methontbench.py \
    --ont   pileup.bed.gz \
    --truth rep1.bedGraph.gz rep2.bedGraph.gz rep3.bedGraph.gz \
    --save-merged-truth merged_truth.bed \
    --prefix hg002 \
    --output-dir results/
```

### Full example with all filters and parallelism

```bash
python methontbench.py \
    --ont   hg002_ont_combine-strand_pileup.bed.gz \
    --truth GSM5649515_EMSeq_HG002_LAB02_REP02.bedGraph.gz \
            GSM5649517_EMSeq_HG002_LAB02_REP01.bedGraph.gz \
            GSM5649518_EMSeq_HG002_LAB01_REP02.bedGraph.gz \
    --min-cov-ont 5 \
    --min-cov-truth 1 \
    --canonical-only \
    --exclude-sex-mito \
    --save-merged-truth results/hg002_truth_merged.bed \
    --threads 8 \
    --prefix hg002_autosomes \
    --output-dir results/
```

---

## All options

| Flag | Default | Description |
|---|---|---|
| `--ont` | required | modkit pileup BED (gzipped or plain) |
| `--truth` | required | One or more truth bedGraph files. Multiple files are merged by averaging. |
| `--min-cov-ont` | 5 | Minimum ONT read coverage to include a site |
| `--min-cov-truth` | 1 | Minimum truth coverage (ignored if the file has no coverage column) |
| `--save-merged-truth` | — | Path to save the averaged truth bedGraph (only useful with multiple `--truth` files) |
| `--canonical-only` | off | Keep only canonical chromosomes (chr1–22, chrX, chrY, chrM). Drops unplaced / alternative contigs (chrUn_*, chr*_random, chrEBV, …) |
| `--exclude-sex-mito` | off | Exclude chrY and chrM / chrMT sites |
| `--mod-codes` | `m` | Comma-separated modkit modification codes to retain (e.g. `m,h` for 5mC and 5hmC) |
| `--threads` | 1 | Parallel threads: ≥2 loads files concurrently and parallelises per-chromosome stats |
| `--output-dir` | `results` | Output directory (created if absent) |
| `--prefix` | `benchmark` | Prefix for all output file names |
| `--no-plot` | off | Skip generating the summary figure |

---

## Outputs

All files are written to `--output-dir` with the given `--prefix`.

| File | Description |
|---|---|
| `{prefix}_metrics.tsv` | Global metrics and per-chromosome Pearson r |
| `{prefix}_merged.tsv.gz` | Per-site merged table: chrom, start, end, strand, ont_cov, ont_frac, truth_cov, truth_frac |
| `{prefix}_benchmark.png` | 6-panel summary figure |

### Metrics explained

| Metric | Description |
|---|---|
| `n_sites` | Number of CpG sites shared between ONT and truth |
| `pearson_r` | Pearson correlation coefficient |
| `spearman_r` | Spearman rank correlation coefficient |
| `mae` | Mean Absolute Error (in methylation fraction units, 0–1) |
| `rmse` | Root Mean Square Error |
| `r2` | Coefficient of determination (R²) |
| `within_10pct` | Fraction of sites where \|ONT − truth\| ≤ 0.10 |
| `within_20pct` | Fraction of sites where \|ONT − truth\| ≤ 0.20 |
| `mean_ont` / `mean_truth` | Global mean methylation fraction |
| `median_ont` / `median_truth` | Global median methylation fraction |

### Figure panels

1. **Density scatter** — 2D histogram of ONT vs truth methylation with y=x reference line
2. **Bland–Altman** — mean vs difference plot with ±1.96 SD limits of agreement
3. **Error distribution** — histogram of (ONT − truth) residuals
4. **Methylation distribution** — overlaid histograms of ONT and truth fractions
5. **Per-chromosome Pearson r** — horizontal bar chart coloured by r value (blue ≥ 0.9, orange ≥ 0.7, red < 0.7)
6. **Error vs coverage** — median absolute error per ONT coverage decile bin

---

## How truth merging works

When more than one file is passed to `--truth`:

1. Each file is loaded independently and filtered by `--min-cov-truth`
2. All files are outer-joined on `(chrom, start, end)` — sites missing from one replicate get `NaN` for that replicate
3. Methylation fractions are averaged across replicates (NaN-aware mean, so partial data is still used)
4. Sites where all replicates are missing are dropped

The merged result can be saved with `--save-merged-truth` for inspection or reuse.

---

## License

MIT — see [LICENSE](LICENSE).
