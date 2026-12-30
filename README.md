# MethONTBench

[![Tests](https://github.com/j-jamshidi/MethONTBench/actions/workflows/tests.yml/badge.svg)](https://github.com/j-jamshidi/MethONTBench/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

Benchmark Oxford Nanopore (ONT) CpG methylation against EM-seq or whole-genome
bisulfite sequencing (WGBS).

MethONTBench compares a [modkit](https://github.com/nanoporetech/modkit) pileup with one or
more truth bedGraph files, site by site. It reports correlation, error and agreement, and
writes the matched sites and a summary figure. Truth replicates are averaged automatically.

![Example summary figure from simulated data](docs/example_benchmark.png)

*Example output from simulated data. It does not represent real sequencing performance.*

## Installation

Requires Python 3.9 or later.

```bash
pip install git+https://github.com/j-jamshidi/MethONTBench.git
```

To run the script from a clone without installing it:

```bash
git clone https://github.com/j-jamshidi/MethONTBench.git
cd MethONTBench
pip install -r requirements.txt
python methontbench.py --help
```

## Quick start

From a clone, create a small simulated dataset and benchmark it:

```bash
python examples/make_example_data.py --output-dir example_data

python methontbench.py \
    --ont example_data/ont_pileup.bed.gz \
    --truth example_data/truth_rep1.bedGraph.gz example_data/truth_rep2.bedGraph.gz \
    --mod-codes m,h \
    --prefix example \
    --output-dir results/
```

## Usage

Create the pileup with strands combined, using the reference the reads were aligned to:

```bash
# modkit 0.6
modkit pileup sample.bam sample.bed --cpg --combine-strands --ref GRCh38.fa \
    --modified-bases 5mC 5hmC

# modkit 0.5 and earlier
modkit pileup sample.bam sample.bed --cpg --combine-strands --ref GRCh38.fa
```

Then compare it with the truth. This example uses three HG002 EM-seq replicates from
GEO series [GSE186383](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186383):

```bash
methontbench \
    --ont sample.bed \
    --truth GSM5649515_EMSeq_HG002_LAB02_REP02.bedGraph.gz \
            GSM5649517_EMSeq_HG002_LAB02_REP01.bedGraph.gz \
            GSM5649518_EMSeq_HG002_LAB01_REP02.bedGraph.gz \
    --mod-codes m,h \
    --canonical-only \
    --exclude-sex-mito \
    --threads 8 \
    --prefix hg002 \
    --output-dir results/
```

### Options

| Option | Default | Description |
|---|---|---|
| `--ont` | required | modkit pileup, plain or gzipped |
| `--truth` | required | One or more truth bedGraph files, plain or gzipped |
| `--min-cov-ont` | 5 | Minimum ONT coverage per site |
| `--min-cov-truth` | 1 | Minimum truth coverage per site, applied to each file. Ignored for files without coverage. |
| `--mod-codes` | `m` | Modification codes to use. Several codes are summed per site. |
| `--canonical-only` | off | Keep only chromosomes 1–22, X, Y and M |
| `--exclude-sex-mito` | off | Exclude chrY and chrM. **chrX is kept.** |
| `--save-merged-truth` | none | Save the averaged truth to this path (two or more truth files) |
| `--threads` | 1 | Load files concurrently and compute per-chromosome statistics in parallel |
| `--output-dir` | `results` | Output directory, created if absent |
| `--prefix` | `benchmark` | Prefix for output file names |
| `--no-plot` | off | Skip the summary figure |
| `--version` | | Print the version |

### Choosing modification codes

EM-seq and bisulfite sequencing do not distinguish 5mC from 5hmC. If the pileup has separate
rows for each, `--mod-codes m,h` sums them and gives the like-for-like comparison. The default,
`m`, compares 5mC alone. For a pileup made with `modkit pileup --combine-mods`, use
`--mod-codes C`.

## Input formats

Both inputs must use the same reference and chromosome names. Sites are matched on chromosome
and 0-based start position.

**ONT pileup.** The bedMethyl output of `modkit pileup`. Use `--combine-strands`: in a
per-strand pileup, reverse-strand positions do not match a truth set reported per CpG.

**Truth.** Whitespace-delimited, in one of these layouts:

| Columns | Layout | Typical source |
|---|---|---|
| 4 | chrom, start, end, methylation | Bismark bedGraph, `MethylDackel extract --fraction` |
| 5 | chrom, start, end, methylation, coverage | |
| 6 | chrom, start, end, methylation, methylated count, unmethylated count | `MethylDackel extract`, Bismark coverage |

- **Scale:** methylation can be a percentage or a fraction. A file with any value above 1 is
  read as percentages.
- **Strands:** the truth should have one row per CpG, starting at the forward-strand C, to match
  a strand-combined pileup. `MethylDackel extract --mergeContext` produces this.
- **Coordinates:** Bismark coverage files use 1-based positions with equal start and end. These
  are detected and converted.

### How replicates are merged

Each truth file is filtered by `--min-cov-truth`, then the files are joined on position. The
truth value is the unweighted mean across the replicates that cover the site, so a site needs
only one replicate to be kept.

## Output

| File | Contents |
|---|---|
| `{prefix}_metrics.tsv` | Overall metrics, then a blank line, then Pearson r per chromosome (20 or more sites) |
| `{prefix}_merged.tsv.gz` | One row per matched site: position, strand, coverage and methylation fraction for ONT and truth. `truth_cov` is empty when replicates are merged. |
| `{prefix}_benchmark.png` | Six-panel summary figure |

### Metrics

| Metric | Description |
|---|---|
| `n_sites` | CpG sites present in both ONT and truth after filtering |
| `pearson_r`, `spearman_r` | Correlation coefficients, with p-values in `pearson_p` and `spearman_p` |
| `mae`, `rmse` | Mean absolute error and root mean square error, on the 0–1 scale |
| `r2` | Coefficient of determination of ONT against truth (y = x), not the square of Pearson r |
| `within_10pct`, `within_20pct` | Fraction of sites where ONT and truth differ by at most 10 or 20 percentage points |
| `mean_*`, `median_*` | Mean and median methylation fraction for ONT and truth |

### Figure panels

1. Density of ONT against truth methylation
2. Bland–Altman plot with 95% limits of agreement (±1.96 SD)
3. Distribution of ONT − truth differences
4. Methylation distribution in each dataset
5. Pearson r per chromosome (blue ≥ 0.9, orange ≥ 0.7, red below 0.7)
6. Median absolute error by ONT coverage decile

## Development

```bash
pip install -e ".[dev]"
ruff check .
pytest
```

Report problems or suggest changes through
[GitHub issues](https://github.com/j-jamshidi/MethONTBench/issues). Do not attach patient data
or other identifiable genomic data. Changes between versions are listed in the
[changelog](CHANGELOG.md).

## Citation

If you use MethONTBench, cite this repository and the version you ran. GitHub's
**Cite this repository** button gives the reference, taken from [CITATION.cff](CITATION.cff).

## License

[MIT](LICENSE)
