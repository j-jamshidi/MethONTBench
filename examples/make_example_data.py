#!/usr/bin/env python3
"""Write a small simulated dataset for trying MethONTBench.

Creates one modkit-style pileup (strands combined, 5mC and 5hmC rows) and two
MethylDackel-style truth replicates. All values are simulated: no sequencing
data are used, so the resulting metrics say nothing about real performance.
"""

import argparse
import gzip
from pathlib import Path

import numpy as np

CHROMS = ("chr1", "chr2", "chr21", "chrX", "chrY")


def write_example(out_dir, sites_per_chrom=4000, seed=1):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)

    paths = [out_dir / "ont_pileup.bed.gz",
             out_dir / "truth_rep1.bedGraph.gz",
             out_dir / "truth_rep2.bedGraph.gz"]
    ont, *reps = [gzip.open(p, "wt") for p in paths]
    for fh in reps:
        fh.write('track type="bedGraph" description="simulated CpG methylation levels"\n')

    for chrom in CHROMS:
        starts = 10_000 + np.cumsum(rng.integers(2, 200, sites_per_chrom))
        # Mostly methylated or unmethylated sites, with some intermediate ones
        group = rng.choice(3, sites_per_chrom, p=[0.65, 0.25, 0.10])
        level = np.choose(group, [rng.beta(18, 2, sites_per_chrom),
                                  rng.beta(1, 25, sites_per_chrom),
                                  rng.beta(4, 4, sites_per_chrom)])
        for start, p in zip(starts, level):
            cov = max(1, rng.poisson(30))
            n_hmc, n_mc, n_c = rng.multinomial(cov, [0.03 * p, 0.97 * p, 1 - p])
            for code, n, other in (("h", n_hmc, n_mc), ("m", n_mc, n_hmc)):
                ont.write(f"{chrom}\t{start}\t{start + 1}\t{code}\t{cov}\t.\t{start}\t{start + 1}\t"
                          f"255,0,0\t{cov}\t{100 * n / cov:.2f}\t{n}\t{n_c}\t{other}\t0\t0\t0\t0\n")
            for fh in reps:
                depth = rng.poisson(20)
                if depth:
                    n = rng.binomial(depth, p)
                    fh.write(f"{chrom}\t{start}\t{start + 2}\t{round(100 * n / depth)}"
                             f"\t{n}\t{depth - n}\n")

    for fh in (ont, *reps):
        fh.close()
    return paths


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output-dir", default="example_data")
    args = parser.parse_args()
    for path in write_example(args.output_dir):
        print(path)
