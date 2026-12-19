"""Validate single-sample inputs and bind each local task to the tools it uses."""
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import sys

ROOT = Path(__file__).resolve().parents[1]
BIN = ROOT / "target/release"
CPUS = os.cpu_count() or 1
DEFAULTS = dict(
    fastq_dir=None, fastq=None, full_length_fastq=None, barcode_list_10bp=str(ROOT / "BC_1536.txt"),
    ref_dir=None, genome_mmi=None, isoform_gtf=None, outdir="results", sample_id="sample",
    mode="light", ont_mode="chromosome", ont_writeback=None, genome_aligner="bonefish", bonefish_bin=None,
    stringtie_bin=None, stringtie_opts="-c 2", ont_jobs=1, ont_temp_dir=None,
    threads=min(32, CPUS), cluster_threads=min(16, CPUS), glycine_threads=min(64, CPUS),
    glycine_jobs=10, min_len=300, umi_len=41, glycine_err="0.2,0.25", glycine_shift="200,200",
    tso_seq="AAGACCGCTTGGCCTCCGACTTTCTGCG", rtp_seq="GAGGTCCATGAAGTGAGCATCTTCTGCG",
    exp_cells=5000, min_q=2, max_ed=2, pair_min=None, auto_pair_min_floor=10,
    auto_pair_min_quantile=0.1, top1_alpha=0.1, top1_alpha_umi=0.3, dominance_min=0.8,
    drop_umia_ratio_gt=0.5, require_pass_both_ends=False, no_revcomp_whitelist=False,
    gene_assign_mapq=30, ref_interval=1000, cell_gene_max_reads=0, ont_inline_cb_ur=False,
)


def checked_file(name):
    path = Path(name).expanduser().resolve()
    if not path.is_file() or not path.stat().st_size:
        raise ValueError(f"Missing or empty input: {path}")
    return str(path)


def executable(name, override=None, managed=None):
    tools = Path(os.environ.get("FLORA_TOOLS_DIR") or
                 Path(os.environ.get("XDG_DATA_HOME") or Path.home() / ".local/share") / "flora/tools")
    installed = tools / "bin" / (managed or name)
    selected = override or (installed if managed and installed.is_file() else name)
    program = shutil.which(str(selected))
    if not program:
        raise ValueError(f"Cannot find executable {selected}. Check PATH, cargo build --release --locked --bins and flora setup-tools.")
    return str(Path(program).absolute())


def resolve(options):
    unknown = options.keys() - DEFAULTS.keys()
    if unknown:
        raise ValueError(f"Unknown Flora parameter(s): {', '.join(sorted(unknown))}")
    p = DEFAULTS | options
    sample = str(p["sample_id"])
    if not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9._-]*", sample):
        raise ValueError("sample_id must start with a letter or digit and use only letters, digits, _ . -")
    p["sample_id"] = sample
    for key in ("threads", "cluster_threads", "glycine_threads", "glycine_jobs", "ont_jobs",
                "exp_cells", "ref_interval", "gene_assign_mapq", "cell_gene_max_reads",
                "min_len", "umi_len", "max_ed", "min_q", "pair_min", "auto_pair_min_floor"):
        if key == "pair_min" and p[key] is None:
            continue
        if not str(p[key]).isdigit():
            raise ValueError(f"Invalid integer for {key}")
        p[key] = int(p[key])
        if not p[key] and key in ("threads", "cluster_threads", "glycine_threads", "glycine_jobs",
                                  "ont_jobs", "exp_cells", "ref_interval"):
            raise ValueError(f"{key} must be positive")
    if p["gene_assign_mapq"] > 255:
        raise ValueError("gene_assign_mapq must be in 0..255")
    if p["ont_jobs"] > p["cluster_threads"]:
        raise ValueError("ont_jobs cannot exceed the cluster_threads budget")
    for key in ("dominance_min", "drop_umia_ratio_gt", "auto_pair_min_quantile", "top1_alpha", "top1_alpha_umi"):
        try:
            value = float(p[key])
        except (ValueError, TypeError):
            raise ValueError(f"{key} must be a number") from None
        if not 0 <= value <= 1:
            raise ValueError(f"{key} must be in 0..1")
        p[key] = value
    for key in ("no_revcomp_whitelist", "require_pass_both_ends", "ont_inline_cb_ur"):
        if not isinstance(p[key], bool):
            raise ValueError(f"{key} must be true or false")
    if p["ont_writeback"] is None:
        p["ont_writeback"] = "stream" if p["ont_mode"] == "chromosome" else "sqlite"
    for key, choices in [("mode", ("light", "checkpoint")), ("ont_mode", ("stage", "chromosome")),
                         ("ont_writeback", ("stream", "sqlite")),
                         ("genome_aligner", ("bonefish", "minimap2"))]:
        if p[key] not in choices:
            raise ValueError(f"{key} must be one of {choices}")
    if p["ont_mode"] == "stage" and p["ont_writeback"] != "sqlite":
        raise ValueError("ont_mode stage requires ont_writeback sqlite")
    if sum(bool(p[k]) for k in ("fastq", "fastq_dir", "full_length_fastq")) != 1:
        raise ValueError("Supply exactly one of --fastq, --fastq_dir and --full_length_fastq")
    if not p["ref_dir"]:
        raise ValueError("Supply --ref_dir containing genome.fa, genes.bed and genes.gtf")
    ref = Path(p["ref_dir"]).expanduser().resolve()
    p["ref_dir"] = str(ref)
    p["gene_fasta"] = checked_file(ref / "genome.fa")
    p["junction_bed"] = checked_file(ref / "genes.bed")
    p["isoform_gtf"] = checked_file(p["isoform_gtf"] or ref / "genes.gtf")
    p["barcode_list_10bp"] = checked_file(p["barcode_list_10bp"])
    out = Path(p.pop("outdir")).absolute()
    for previous in (out / "qc").glob("*.parameters.tsv"):
        if previous.name != f"{sample}.parameters.tsv":
            raise ValueError(f"--outdir already contains a different sample ({previous.name}). Choose a separate directory.")
    p["out_dir"] = str(out)
    skip = bool(p["full_length_fastq"])
    reads = []
    if skip:
        p["full_length_fastq"] = checked_file(p["full_length_fastq"])
    elif p["fastq_dir"]:
        folder = Path(p["fastq_dir"]).expanduser().resolve()
        reads = sorted(checked_file(f) for f in folder.iterdir()
                       if f.is_file() and f.name.lower().endswith((".fq.gz", ".fastq.gz")))
        if not reads:
            raise ValueError(f"No .fq.gz or .fastq.gz files in {folder}")
        p["fastq"] = str(folder)
    else:
        inputs = p["fastq"] if isinstance(p["fastq"], list) else [p["fastq"]]
        reads = [checked_file(f) for f in inputs]
        p["fastq"] = ";".join(reads)
    if len({Path(f).name for f in reads}) != len(reads):
        raise ValueError("Raw FASTQ basenames must be unique")
    if not skip:
        p["full_length_fastq"] = str(Path(p["out_dir"]) / "glycine" / (sample + ".full-length-plus-rescued.fq.gz"))
    if p["genome_mmi"]:
        p["genome_mmi"] = checked_file(p["genome_mmi"])
        if p["genome_aligner"] == "bonefish":
            p["mode"] = "checkpoint"
    if p["ont_temp_dir"]:
        p["ont_temp_dir"] = str(Path(p["ont_temp_dir"]).expanduser().resolve())
    if p["genome_aligner"] == "bonefish":
        p["bonefish_bin"] = executable("bonefish", p["bonefish_bin"], "bonefish")
    p["stringtie_bin"] = executable("stringtie", p["stringtie_bin"], "stringtie-2.2.2-same-start")
    p.update(feature_backend="ont", skip_glycine=int(skip), light_output=1, skip_isoform=0,
             alignment_input="streamed" if p["mode"] == "light" else "persisted")

    def flags(keys, separator="-"):
        args = []
        for key in keys.split():
            value = p[key]
            flag = "--" + key.replace("_", separator)
            if isinstance(value, bool):
                if value:
                    args.append(flag)
            elif value is not None:
                args.extend([flag, str(value)])
        return shlex.join(args)

    gly = flags("tso_seq rtp_seq min_len umi_len", "_") + " " + shlex.join([
        "--err", str(p["glycine_err"]), "--shift", str(p["glycine_shift"]), "--jobs", str(p["glycine_jobs"])])
    analyze = flags("exp_cells min_q max_ed pair_min auto_pair_min_floor auto_pair_min_quantile "
                    "top1_alpha top1_alpha_umi dominance_min drop_umia_ratio_gt require_pass_both_ends no_revcomp_whitelist")
    align = flags("genome_aligner bonefish_bin") + (" --mmi" if p["genome_mmi"] else "")
    temp = shlex.join(["--temp-dir", p["ont_temp_dir"]]) if p["ont_temp_dir"] else ""
    ont = shlex.join(["--mapq", str(p["gene_assign_mapq"]), "--stringtie-opts=" + str(p["stringtie_opts"]),
                      "--stringtie-bin", p["stringtie_bin"], "--temp-dir", p["ont_temp_dir"] or "."])
    if p["ont_mode"] == "chromosome":
        ont += " --writeback " + p["ont_writeback"]
    # Task hashes must also reflect tools called via absolute paths outside the task directory.
    files = {name: executable(BIN / name) for name in (
        "flora", "generate_26bp_whitelists", "prepare_read_tags", "add_cb_ur_tags", "cluster_umis_allbam",
        "cell_umi_gene_table", "isoform_expression", "rna_qc_metrics", "saturation")}
    files.update({name: executable(name) for name in ("samtools", "minimap2", "gffread", "gffcompare")})
    files["stringtie"] = p["stringtie_bin"]
    if p["genome_aligner"] == "bonefish":
        files["bonefish"] = p["bonefish_bin"]
    for name in ("ont_features.py", "ont_read_ids.py", "ont_matrices.py", "rna_cluster_analysis.py", "rna_violin_plot.py",
                 "Saturation.py", "generate_knee_plots.py", "build_report.py", "metrics_summary.py",
                 "report_template.html", "plotly-2.26.0.min.js"):
        files[name] = ROOT / "scripts" / name
    for name in ("upstream.py", "qc.py"):
        files[name] = ROOT / "nextflow" / name
    hashes = {}
    for name, path in files.items():
        with open(path, "rb") as handle:
            hashes[name] = hashlib.file_digest(handle, "sha256").hexdigest()
    hashes["python"] = sys.version
    for package in ("pysam", "pandas", "numpy", "scipy", "matplotlib", "seaborn", "scanpy", "anndata", "leidenalg", "igraph"):
        try:
            hashes[package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            hashes[package] = "missing"
    p["species"] = ref.name
    for value in p.values():
        if any(c in str(value) for c in "\n\r\t"):
            raise ValueError("Tabs and line breaks are not allowed in paths or parameter values")
    table = "Parameter\tValue\n" + "".join(f"{k}\t{'' if v is None else v}\n" for k, v in sorted(p.items()))
    return dict(p=p, reads=reads, gly=gly, analyze=analyze, align=align, ont=ont, temp=temp,
                knee=flags("exp_cells no_revcomp_whitelist"), hashes=hashes, table=shlex.quote(table),
                species=shlex.quote(ref.name), root=shlex.quote(str(ROOT)))


if __name__ == "__main__":
    try:
        print(json.dumps(resolve(json.load(sys.stdin))))
    except (ValueError, OSError, TypeError) as error:
        sys.exit(f"Flora: {error}")
