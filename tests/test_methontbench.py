import gzip
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import methontbench as mb

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "examples"))
from make_example_data import write_example  # noqa: E402


def pileup_row(start, cov, n_mod, code="m", chrom="chr1", n_other=0, sep="\t"):
    head = [chrom, start, start + 1, code, cov, ".", start, start + 1, "255,0,0", cov]
    tail = [f"{100 * n_mod / cov:.2f}", n_mod, cov - n_mod - n_other, n_other, 0, 0, 0, 0]
    return "\t".join(map(str, head)) + sep + sep.join(map(str, tail)) + "\n"


def write(path, *lines):
    path.write_text("".join(lines))
    return path


def run_cli(*args):
    return subprocess.run([sys.executable, str(ROOT / "methontbench.py"), *map(str, args)],
                          capture_output=True, text=True)


# ── ONT pileup ───────────────────────────────────────────────────────────────

def test_pileup_percent_at_or_below_one(tmp_path):
    bed = write(tmp_path / "p.bed", pileup_row(10, 200, 1), pileup_row(20, 100, 1),
                pileup_row(30, 30, 30), pileup_row(40, 30, 0))
    assert mb.load_modkit_pileup(bed)["ont_frac"].tolist() == [0.005, 0.01, 1.0, 0.0]


def test_pileup_sums_modification_codes(tmp_path):
    bed = write(tmp_path / "p.bed", pileup_row(10, 20, 4, "h", n_other=10),
                pileup_row(10, 20, 10, "m", n_other=4))
    both = mb.load_modkit_pileup(bed, mod_codes=("m", "h"))
    assert len(both) == 1
    assert both.loc[0, "ont_frac"] == pytest.approx(0.7)
    assert both.loc[0, "ont_cov"] == 20
    assert mb.load_modkit_pileup(bed)["ont_frac"].tolist() == [0.5]


def test_pileup_space_delimited_columns(tmp_path):
    bed = write(tmp_path / "p.bed", pileup_row(10, 20, 10, sep=" "))
    assert mb.load_modkit_pileup(bed)["ont_frac"].tolist() == [0.5]


def test_pileup_coverage_filter(tmp_path):
    bed = write(tmp_path / "p.bed", pileup_row(10, 4, 2), pileup_row(20, 5, 2))
    assert mb.load_modkit_pileup(bed, min_coverage=5)["start"].tolist() == [20]


# ── Truth ────────────────────────────────────────────────────────────────────

def test_truth_percent_scale_is_set_per_file(tmp_path):
    bg = write(tmp_path / "t.bedGraph", 'track type="bedGraph"\n',
               "chr1\t10\t12\t1\t1\t99\n", "chr1\t20\t22\t100\t9\t0\n")
    df = mb._read_single_bedgraph(bg)
    assert df["truth_frac"].tolist() == [0.01, 1.0]
    assert df["truth_cov"].tolist() == [100, 9]


def test_truth_fractions(tmp_path):
    bg = write(tmp_path / "t.bedGraph", "chr1\t10\t12\t0.25\n", "chr1\t20\t22\t1.0\n")
    assert mb._read_single_bedgraph(bg)["truth_frac"].tolist() == [0.25, 1.0]


def test_truth_keeps_unmethylated_sites(tmp_path):
    bg = write(tmp_path / "t.bedGraph", "chr1\t10\t12\t0\t0\t9\n", "chr1\t20\t22\t50\t2\t2\n")
    assert mb._read_single_bedgraph(bg, min_coverage=5)["start"].tolist() == [10]


def test_truth_bismark_coverage_is_one_based(tmp_path):
    cov = write(tmp_path / "t.cov", "chr1\t11\t11\t50\t5\t5\n")
    assert mb._read_single_bedgraph(cov)[["start", "end"]].values.tolist() == [[10, 11]]


def test_truth_rejects_values_that_are_not_methylation(tmp_path):
    bg = write(tmp_path / "t.bedGraph", "chr1\t10\t12\t250\n")
    with pytest.raises(SystemExit, match="percentage"):
        mb._read_single_bedgraph(bg)


@pytest.mark.parametrize("threads", [1, 2])
def test_truth_replicates_are_averaged(tmp_path, threads):
    a = write(tmp_path / "a.bedGraph", "chr1\t10\t12\t100\n", "chr1\t20\t22\t40\n")
    b = write(tmp_path / "b.bedGraph", "chr1\t10\t12\t50\n", "chr1\t30\t32\t80\n")
    saved = tmp_path / "merged.bedGraph"
    df = mb.load_truth_bedgraph([a, b], save_merged=saved, n_threads=threads)
    assert dict(zip(df["start"], df["truth_frac"])) == {10: 0.75, 20: 0.4, 30: 0.8}
    assert mb.load_truth_bedgraph([saved])["truth_frac"].tolist() == [0.75, 0.4, 0.8]


# ── Metrics ──────────────────────────────────────────────────────────────────

def test_metrics():
    m = mb.compute_metrics(np.array([0.4, 0.5, 0.9]), np.array([0.3, 0.5, 0.6]))
    assert m["mae"] == pytest.approx(0.4 / 3, abs=1e-6)
    assert m["rmse"] == pytest.approx((0.10 / 3) ** 0.5, abs=1e-6)
    assert m["within_10pct"] == pytest.approx(2 / 3)     # 0.4 − 0.3 counts as 0.10


# ── Command line ─────────────────────────────────────────────────────────────

def test_end_to_end(tmp_path):
    ont, *truth = write_example(tmp_path / "data", sites_per_chrom=300)
    out = tmp_path / "out"
    res = run_cli("--ont", ont, "--truth", *truth, "--mod-codes", "m,h", "--canonical-only",
                  "--exclude-sex-mito", "--threads", 2, "--output-dir", out, "--prefix", "x")
    assert res.returncode == 0, res.stderr
    assert "plotting failed" not in res.stdout
    assert (out / "x_benchmark.png").stat().st_size > 0
    with gzip.open(out / "x_merged.tsv.gz", "rt") as fh:
        merged = pd.read_csv(fh, sep="\t")
    assert set(merged["chrom"]) == {"chr1", "chr2", "chr21", "chrX"}    # chrX is kept
    assert not merged.duplicated(["chrom", "start"]).any()
    metrics = (out / "x_metrics.tsv").read_text().splitlines()
    assert metrics[:2] == ["metric\tvalue", f"n_sites\t{len(merged)}"]


def test_no_overlap_and_missing_file_fail_clearly(tmp_path):
    bed = write(tmp_path / "p.bed", pileup_row(10, 20, 10))
    bg = write(tmp_path / "t.bedGraph", "chr2\t10\t12\t50\n")
    res = run_cli("--ont", bed, "--truth", bg, "--output-dir", tmp_path / "o")
    assert res.returncode != 0 and "No overlapping sites" in res.stderr
    res = run_cli("--ont", bed, "--truth", tmp_path / "absent", "--output-dir", tmp_path / "o")
    assert res.returncode != 0 and "file not found" in res.stderr
