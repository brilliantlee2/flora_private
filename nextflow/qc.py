"""Run single-species QC and reporting in separate Nextflow work directories."""

import argparse
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"


def python_stage(script, *args):
    subprocess.run([sys.executable, SCRIPTS / script, *args], check=True,
                   env={**os.environ, "MPLBACKEND": "Agg"})


def metrics(args, scratch, stats):
    source = Path.cwd()
    upstream = source / "upstream"
    qc, knees = scratch / "qc", scratch / "knees"
    qc.mkdir()
    knees.mkdir()
    sample = args.sample
    for name in ("read_qc_summary.json", "full_length_fastq_count.txt"):
        shutil.copyfile(upstream / name, qc / f"{sample}.{name}")

    # rna_qc_metrics writes fixed filenames in its working directory.
    fastq = source / "full.fq.gz"
    cmd = [
        ROOT / "target/release/rna_qc_metrics", "--threads", str(min(args.threads, 8)),
        "--cell-umi-gene-tsv", source / "cell_umi_gene.tsv",
        "--bam", source / "aligned.bam", "--raw-fastq", fastq, "--full-length-fastq", fastq,
        "--fastq-count-file", qc / f"{sample}.full_length_fastq_count.txt",
        "--read-tags", source / "read_tags.tsv",
        "--barcode-validity-tsv", upstream / "barcode_validity_summary.tsv",
        "--transcript-assigns", source / "transcript.tsv",
    ]
    if stats:
        cmd.extend(["--glycine-stats", stats])
        if (source / "glycine.log").is_file():
            cmd.extend(["--glycine-log", source / "glycine.log"])
    subprocess.run(cmd, cwd=qc, check=True)
    for name in ("rna_qc_metrics.tsv", "single_cell_report_metrics.tsv", "per_cell_qc.tsv"):
        (qc / name).rename(qc / f"{sample}.{name}")
    python_stage("rna_violin_plot.py", "--input", qc / f"{sample}.per_cell_qc.tsv",
                 "--output", qc / f"{sample}.rna_violin_plot.png")
    python_stage(
        "generate_knee_plots.py", "--exp-cells", str(args.exp_cells),
        "--counts-3p", upstream / "barcode_counts_3p.tsv", "--counts-5p", upstream / "barcode_counts_5p.tsv",
        "--full-whitelist-3p", "bc3.txt", "--full-whitelist-5p", "bc5.txt",
        "--out-3p", knees / "knee_plot_3p.png", "--out-5p", knees / "knee_plot_5p.png",
        *(["--no-revcomp-whitelist"] if args.no_revcomp_whitelist else []),
    )


def report(args, scratch, stats):
    sample = args.sample
    common = [
        "--sample-id", sample, "--read-qc-json", f"qc/{sample}.read_qc_summary.json",
        "--rna-qc-metrics-tsv", f"qc/{sample}.rna_qc_metrics.tsv",
        "--saturation-tsv", "saturation.tsv",
    ]
    common.extend(["--glycine-stats", stats] if stats else ["--skip-glycine"])
    python_stage("metrics_summary.py", *common, "--species", args.species,
                 "--output-xlsx", scratch / "metrics_summary.xlsx")
    python_stage(
        "build_report.py", *common, "--output-html", scratch / f"{sample}.single_cell_report.html",
        "--report-metrics-tsv", f"qc/{sample}.single_cell_report_metrics.tsv",
        "--parameters-tsv", "parameters.tsv", "--per-cell-qc-tsv", f"qc/{sample}.per_cell_qc.tsv",
        "--rna-cluster-tsv", "cluster.tsv", "--rna-violin-png", f"qc/{sample}.rna_violin_plot.png",
        "--barcode-counts-3p-tsv", "upstream/barcode_counts_3p.tsv",
        "--barcode-counts-5p-tsv", "upstream/barcode_counts_5p.tsv",
        "--whitelist-3p", "upstream/whitelist_3p.csv", "--whitelist-5p", "upstream/whitelist_5p.csv",
        "--barcode-to-cell", "upstream/barcode_to_cell.csv",
        "--knee-plot-3p", "knees/knee_plot_3p.png", "--knee-plot-5p", "knees/knee_plot_5p.png",
        "--saturation-png", "saturation.png",
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    stages = parser.add_subparsers(dest="stage", required=True)
    qc = stages.add_parser("metrics")
    qc.add_argument("--sample", required=True)
    qc.add_argument("--threads", type=int, default=1)
    qc.add_argument("--exp-cells", type=int, default=5000)
    qc.add_argument("--no-revcomp-whitelist", action="store_true")
    html = stages.add_parser("report")
    html.add_argument("--sample", required=True)
    html.add_argument("--species", required=True)
    args = parser.parse_args()
    if not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9._-]*", args.sample):
        parser.error("Invalid sample ID")
    if args.stage == "metrics" and min(args.threads, args.exp_cells) < 1:
        parser.error("--threads and --exp-cells must be positive")

    stats = Path.cwd() / "glycine.stats"
    if not os.path.lexists(stats) and not os.path.lexists("glycine.log"):
        stats = None
    elif not stats.is_file() or not stats.stat().st_size:
        parser.error("Missing or empty glycine.stats for Glycine input")
    if args.stage == "metrics":
        run, outputs = metrics, ("qc", "knees")
    else:
        run, outputs = report, ("metrics_summary.xlsx", f"{args.sample}.single_cell_report.html")
    for name in outputs:
        if os.path.lexists(name):
            parser.error(f"Refusing to overwrite task output {name}")
    with tempfile.TemporaryDirectory(prefix=".flora-qc-", dir=Path.cwd()) as temp:
        scratch = Path(temp)
        run(args, scratch, stats)
        for name in outputs:
            (scratch / name).rename(name)


if __name__ == "__main__":
    main()
