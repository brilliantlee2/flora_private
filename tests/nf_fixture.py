"""Synthetic two-contig input and reference comparisons for the real DSL2 workflow."""
import csv
import gzip
import random
import shutil
import subprocess
import zipfile
from pathlib import Path


def make_fixture(root: Path):
    source = Path(__file__).parent / "fixtures/workflows/single"
    ref, raw = root / "ref", root / "raw"
    ref.mkdir(parents=True, exist_ok=True)
    raw.mkdir(exist_ok=True)
    shutil.copyfile(source / "barcodes_10bp.txt", root / "barcodes.txt")
    template = (source / "raw_reads.fastq").read_text().splitlines()[1]
    # Keep both adapters and dual barcode/UMI regions from the synthetic input.
    # The default Glycine setting expects the 41-base tag between poly(A) and RTP.
    left, right = template.split("ACGTTGCA" * 15)
    suffix = right[41:51] + right[:41] + right[51:]
    rng = random.Random(42)
    with (
        (ref / "genome.fa").open("w") as fa,
        (ref / "genes.gtf").open("w") as gtf,
        (ref / "genes.bed").open("w") as bed,
        (ref / "chrom_sizes.tsv").open("w") as sizes,
    ):
        for index in (1, 2):
            chrom = f"chr{index}"
            genome = "".join(rng.choices("ACGT", k=5000))
            genome = genome[:1300] + "GT" + genome[1302:1598] + "AG" + genome[1600:]
            fa.write(f">{chrom}\n{genome}\n")
            sizes.write(f"{chrom}\t{len(genome)}\n")
            bed.write(f"{chrom}\t1000\t2000\tT{index}\t0\t+\t1000\t2000\t0\t2\t300,400\t0,600\n")
            attrs = f'gene_id "G{index}"; gene_name "GENE{index}";'
            for feature, start, end in (("gene", 1001, 2000), ("transcript", 1001, 2000),
                                        ("exon", 1001, 1300), ("exon", 1601, 2000)):
                tags = attrs if feature == "gene" else attrs + f' transcript_id "T{index}";'
                gtf.write(f"{chrom}\tfixture\t{feature}\t{start}\t{end}\t.\t+\t.\t{tags}\n")
            seq = left + genome[1000:1300] + genome[1600:2000] + suffix
            with gzip.open(raw / f"reads{index}.fq.gz", "wt") as reads:
                for read in range(24):
                    reads.write(f"@fixture_{index}_{read}\n{seq}\n+\n{'I' * len(seq)}\n")


def run_original(root: Path, binary: Path):
    subprocess.run([
        binary, "--fastq", *sorted((root / "raw").glob("*.fq.gz")),
        "--barcode-list-10bp", root / "barcodes.txt",
        "--ref-dir", root / "ref", "--out-dir", root / "baseline", "--sample-id", "tiny",
        "--exp-cells", "1", "--pair-min", "1", "--threads", "2", "--cluster-threads", "2",
        "--glycine-threads", "2", "--glycine-jobs", "1",
    ], check=True, timeout=300)


def _content(root, relative):
    path = root / relative
    if not path.is_file() or not path.stat().st_size:
        raise AssertionError(f"Missing or empty output: {path}")
    if path.suffix == ".gz":
        return gzip.decompress(path.read_bytes())
    return path.read_bytes()


def _decoded_bam(root):
    import pysam

    path = root / "matrix/tiny.filtered.tagged.sorted.bam"
    with pysam.AlignmentFile(path, require_index=True) as bam:
        # Alignment command lines contain run-specific paths. Compare the reference
        # dictionary, fields and all tags, ignoring order within tied coordinates.
        records = sorted(read.to_string() for read in bam)
        counts = {chrom: bam.count(chrom) for chrom in bam.references}
        if counts != {"chr1": 24, "chr2": 24} or len(records) != 48:
            raise AssertionError(f"Unexpected indexed read counts for {path}: {counts}")
        return bam.references, bam.lengths, records


def compare_results(expected: Path, actual: Path):
    """Compare a tiny baseline and a published workflow run, including all BAM tags."""
    tables = [
        "upstream/barcode_to_cell.csv",
        "matrix/tiny.gene_expression.tsv",
        "matrix/tiny.isoform_expression.tsv",
        "matrix/tiny.rna_cluster.tsv",
        "qc/tiny.saturation.tsv",
        "transcriptome/tiny.transcriptome.fa.gz",
        "transcriptome/tiny.transcriptome.gtf.gz",
        "transcriptome/assignment_summary.json",
        "qc/tiny.rna_qc_metrics.tsv",
        "qc/tiny.per_cell_qc.tsv",
        "qc/tiny.single_cell_report_metrics.tsv",
        "qc/tiny.single_cell_report.html",
    ]
    for kind in ("gene", "transcript"):
        for mode in ("raw", "processed"):
            directory = f"matrix/tiny.{kind}_{mode}_feature_bc_matrix"
            for item in ("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz"):
                tables.append(f"{directory}/{item}")
    try:
        for relative in tables:
            if _content(expected, relative) != _content(actual, relative):
                raise AssertionError(f"Different output: {relative}")
        # The ZIP envelope may contain creation times. Compare the actual Excel values.
        with zipfile.ZipFile(expected / "qc/metrics_summary.xlsx") as old, \
                zipfile.ZipFile(actual / "qc/metrics_summary.xlsx") as new:
            sheet = "xl/worksheets/sheet1.xml"
            if old.read(sheet) != new.read(sheet):
                raise AssertionError("Different Excel metrics")
        with (actual / "qc/tiny.rna_qc_metrics.tsv").open() as f:
            metrics = dict(csv.reader(f, delimiter="\t"))
        for key, value in (("Input reads", 48), ("Full length reads", 48),
                           ("Estimated number of cells", 1), ("Gene assigned reads", 48),
                           ("Transcript assigned reads", 48), ("Unique genes", 2), ("Unique isoforms", 2)):
            if metrics.get(key) != str(value):
                raise AssertionError(f"{key}: expected {value}, found {metrics.get(key)}")
        if _decoded_bam(expected) != _decoded_bam(actual):
            raise AssertionError("Different BAM references, alignments or tags")
    except (OSError, ValueError, EOFError) as exc:
        raise AssertionError(f"Invalid workflow output: {exc}") from exc
