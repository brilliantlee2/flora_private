"""Run Flora's upstream stages in an isolated Nextflow task directory."""

import argparse
from contextlib import ExitStack
import os
from pathlib import Path
import shlex
import signal
import subprocess
import sys
import tempfile
import time


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("stream", "analyze", "align"))
    parser.add_argument("--bin-dir", type=Path, default=Path(__file__).resolve().parents[1] / "target/release")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--temp-dir", type=Path)
    parser.add_argument("--exp-cells", type=int, default=5000)
    parser.add_argument("--min-q", type=int, default=2)
    parser.add_argument("--max-ed", type=int, default=2)
    parser.add_argument("--pair-min", type=int)
    parser.add_argument("--auto-pair-min-floor", type=int, default=10)
    parser.add_argument("--auto-pair-min-quantile", type=float, default=0.1)
    parser.add_argument("--top1-alpha", type=float, default=0.1)
    parser.add_argument("--top1-alpha-umi", type=float, default=0.3)
    parser.add_argument("--dominance-min", type=float, default=0.8)
    parser.add_argument("--drop-umia-ratio-gt", "--drop-umiA-ratio-gt", type=float, default=0.5)
    parser.add_argument("--no-revcomp-whitelist", action="store_true")
    parser.add_argument("--require-pass-both-ends", action="store_true")
    parser.add_argument("--genome-aligner", choices=("bonefish", "minimap2"), default="bonefish")
    parser.add_argument("--bonefish-bin")
    parser.add_argument("--mmi", action="store_true")
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be positive")
    if args.stage == "stream" and args.genome_aligner == "bonefish" and args.mmi:
        parser.error("Bonefish may reopen cDNA with a multipart MMI. Run analyze then align instead.")
    return args


def analyze_command(args, upstream, fastq, threads):
    command = [
        str(args.bin_dir / "flora"), "analyze", "full.fq.gz",
        "--full-bc-whitelist-3p", "bc3.txt", "--full-bc-whitelist-5p", "bc5.txt",
        "--out_dir", str(upstream), "--threads", str(threads),
        "--light-output", "--skip-clean-csv", "--alignment-fastq", str(fastq),
        "--assignment-output", str(upstream / "read_assigned_cell.csv.gz"),
        "--exp_cells", str(args.exp_cells), "--minQ", str(args.min_q), "--max_ed", str(args.max_ed),
        "--auto_pair_min_floor", str(args.auto_pair_min_floor),
        "--auto_pair_min_quantile", str(args.auto_pair_min_quantile),
        "--TOP1_ALPHA", str(args.top1_alpha), "--TOP1_ALPHA_UMI", str(args.top1_alpha_umi),
        "--dominance_min", str(args.dominance_min), "--drop_umiA_ratio_gt", str(args.drop_umia_ratio_gt),
    ]
    if args.pair_min is not None:
        command.extend(["--PAIR_MIN", str(args.pair_min)])
    if args.require_pass_both_ends:
        command.append("--require_pass_both_ends")
    if args.no_revcomp_whitelist:
        command.append("--no-revcomp-whitelist")
    return command


def bonefish_executable(explicit):
    data = Path(os.environ.get("XDG_DATA_HOME") or Path.home() / ".local/share")
    managed = Path(os.environ.get("FLORA_TOOLS_DIR") or data / "flora/tools").expanduser() / "bin/bonefish"
    exe = explicit or (str(managed) if os.access(managed, os.X_OK) else "bonefish")
    version = subprocess.check_output([exe, "--version"], text=True).strip()
    if version != "bonefish 0.5.0":
        raise ValueError(f"Expected bonefish 0.5.0 at {exe}, found {version!r}")
    return exe


def alignment_commands(args, bam, threads):
    # Keep CPU pools within the allocation where possible. Each view is serial.
    sort_threads = max(1, threads // 4)
    mapper_threads = max(1, threads - sort_threads - 2)
    if args.genome_aligner == "bonefish":
        mapper = [bonefish_executable(args.bonefish_bin), "-a", "-x", "cdna", "-u", "f"]
    else:
        mapper = ["minimap2", "-ax", "splice", "-uf", "--cap-kalloc", "100m"]
    reference = "genome.mmi" if args.mmi else "genome.fa"
    if not Path(reference).is_file() or not Path(reference).stat().st_size:
        raise ValueError(f"Missing or empty reference: {reference}")
    mapper.extend(["--MD", "-I", "16G", "-t", str(mapper_threads), "-K", "10M",
                   "--junc-bed", "genes.bed", reference, "-" if args.stage == "stream" else "cdna.fastq.gz"])
    return [
        mapper,
        ["samtools", "view", "-uh", "--no-PG", "-"],
        ["samtools", "view", "-uh", "-F", "256", "-"],
        ["samtools", "sort", "--no-PG", "-@", str(sort_threads), "--write-index",
         "-o", f"{bam}##idx##{bam}.bai", "-"],
    ]


def run_pipeline(producer, commands, fifo, scratch):
    """Supervise both ends of the FIFO, including failures before either opens it."""
    children = []
    env = {**os.environ, "FLORA_TRIM_CACHE_DIR": str(scratch), "TMPDIR": str(scratch),
           "BONEFISH_SEAM_RETRY": "0"}

    def start(command, **kwargs):
        print("+", shlex.join(command), file=sys.stderr, flush=True)
        process = subprocess.Popen(command, env=env, **kwargs)
        children.append(process)
        return process

    with ExitStack() as handles:
        guard = source = None
        if fifo is not None:
            os.mkfifo(fifo)
            # Keep the pipe open until Flora exits, even if the mapper starts first.
            guard = handles.enter_context(open(fifo, "r+b", buffering=0))
            source = handles.enter_context(open(fifo, "rb", buffering=0))
        try:
            for index, command in enumerate(commands):
                output = subprocess.PIPE if index + 1 < len(commands) else None
                child = start(command, stdin=source, stdout=output)
                if source is not None:
                    source.close()
                source = child.stdout
            writer = start(producer) if producer else None
            while True:
                failed = [child for child in children if child.poll() not in (None, 0)]
                if failed:
                    # A downstream error can also break every pipe feeding that command.
                    child = next((p for p in failed if p.returncode != -signal.SIGPIPE), failed[0])
                    raise subprocess.CalledProcessError(child.returncode, child.args)
                if guard is not None and not guard.closed:
                    if children[0].returncode == 0:
                        raise RuntimeError("Genome aligner stopped before the cDNA stream finished")
                    if writer.returncode == 0:
                        guard.close()
                if all(child.returncode == 0 for child in children):
                    return
                time.sleep(0.05)
        finally:
            if source is not None:
                source.close()
            for child in children:
                if child.poll() is None:
                    child.terminate()
            for child in children:
                try:
                    child.wait(timeout=2)
                except subprocess.TimeoutExpired:
                    child.kill()
                    child.wait()


def run(args, scratch):
    stream = args.stage == "stream"
    fifo = scratch / "cdna.pipe" if stream else None
    barcode_threads = max(1, args.threads // 3) if stream else args.threads
    align_threads = max(1, args.threads - barcode_threads) if stream else args.threads
    producer, commands = None, []
    outputs, required = [], []
    if args.stage != "align":
        producer = analyze_command(args, scratch / "upstream", fifo or scratch / "cdna.fastq.gz", barcode_threads)
        outputs.append("upstream")
        required.extend(["upstream/read_assigned_cell.csv.gz", "upstream/barcode_validity_summary.tsv",
                         "upstream/barcode_to_cell.csv", "upstream/read_qc_summary.json",
                         "upstream/full_length_fastq_count.txt"])
        if not stream:
            outputs.append("cdna.fastq.gz")
            required.append("cdna.fastq.gz")
    if args.stage != "analyze":
        commands = alignment_commands(args, scratch / "aligned.bam", align_threads)
        outputs.extend(["aligned.bam", "aligned.bam.bai"])
        required.extend(["aligned.bam", "aligned.bam.bai"])
    for name in outputs:
        if os.path.lexists(name):
            raise FileExistsError(f"Refusing to overwrite task output {name}")
    # Keep deliverables on the work filesystem for atomic rename. The large
    # read spools, UMI spill and sort runs can use a separate local volume.
    if args.temp_dir:
        args.temp_dir.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix="flora-spill-", dir=args.temp_dir.resolve()) as temp:
            if commands:
                commands[-1][2:2] = ["-T", str(Path(temp) / "sort")]
            run_pipeline(producer, commands, fifo, Path(temp))
    else:
        run_pipeline(producer, commands, fifo, scratch)
    for name in required:
        path = scratch / name
        if not path.is_file() or not path.stat().st_size:
            raise RuntimeError(f"Missing or empty output: {name}")
    for name in outputs:
        (scratch / name).rename(name)


def terminate(signum, frame):
    raise SystemExit(128 + signum)


if __name__ == "__main__":
    signal.signal(signal.SIGTERM, terminate)
    try:
        args = parse_args()
        with tempfile.TemporaryDirectory(prefix=".flora-upstream-", dir=Path.cwd()) as directory:
            run(args, Path(directory))
    except subprocess.CalledProcessError as error:
        print(error, file=sys.stderr)
        sys.exit(error.returncode if error.returncode > 0 else 128 - error.returncode)
    except (OSError, ValueError, RuntimeError) as error:
        sys.exit(f"Flora upstream: {error}")
