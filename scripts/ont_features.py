"""Flora feature assignment using wf-single-cell v3.3.0 historical rules.

Independent implementation. Keep read-sized indexes on disk and process one
chromosome at a time; transcriptome secondary alignments are needed for ranking.
"""

from __future__ import annotations

import argparse
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing, contextmanager, nullcontext
import csv
from dataclasses import dataclass
from functools import lru_cache
import gzip
import hashlib
import itertools
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import sqlite3
import subprocess
import sys
import tempfile
import time


REFERENCE_VERSION = "wf-single-cell v3.3.0"
REFERENCE_COMMIT = "d46f92121c79c28a02105cf2444029e91dc4b609"
REFERENCE_CONTAINER = "ontresearch/wf-single-cell:shab5b0dea0efc4685f74c8b4f91c979c587e23a020"
REFERENCE_WITHDRAWN = True
EXCLUDED_CLASSES = {"i", "y", "p", "s"}
BATCH_SIZE = 10000
READ_TAG_CACHE_KIB = 32768
READ_TAG_COLUMNS = (
    "read_id", "cell_id", "umi_for_clustering", "barcode_dual",
    "barcode_5p", "barcode_3p", "umi_primary", "umi_backup",
)
BAM_READ_TAGS = ("CB", "UR", "CR", "C5", "C3", "U5", "U3")


@dataclass(frozen=True)
class Hit:
    gene: str
    transcript: str
    score: int
    query_coverage: float
    transcript_coverage: float
    mapq: int


def select_features(hits, genome_mapq, min_mapq=30, min_read_cov=0.4, min_tr_cov=0.4):
    if not hits:
        return "-", "-"
    ranked = sorted(hits, key=lambda h: (h.score, h.query_coverage, h.transcript_coverage), reverse=True)
    best = ranked[0]
    gene = best.gene if genome_mapq >= min_mapq else "-"
    if len(ranked) == 1:
        return (gene, best.transcript) if best.mapq > 0 else ("-", "-")
    second = ranked[1]
    score_or_query_diff = best.score != second.score or best.query_coverage != second.query_coverage
    sufficient_coverage = best.query_coverage >= min_read_cov and best.transcript_coverage >= min_tr_cov
    coverage_tiebreak = best.transcript_coverage != second.transcript_coverage and best.transcript_coverage > 0.8
    keep = sufficient_coverage if score_or_query_diff else coverage_tiebreak
    return gene, best.transcript if keep else "-"


def log(message):
    print(f"[ont_features] {message}", file=sys.stderr, flush=True)


def log_disk_space(label, path):
    try:
        free = shutil.disk_usage(path).free / (1024 ** 3)
    except OSError as error:
        log(f"{label}: unavailable for {path} ({error})")
    else:
        log(f"{label}: {free:.1f} GiB ({path})")


def open_scratch_database(path, genome_path=None, *, ordered=False):
    db = sqlite3.connect(path)
    # Disposable scratch only: a failed run is rebuilt, never resumed from this DB.
    db.execute("PRAGMA journal_mode=MEMORY")
    db.execute("PRAGMA synchronous=OFF")
    db.execute("PRAGMA cache_size=-32768")
    db.execute("PRAGMA temp_store=MEMORY")
    if ordered:
        db.execute("CREATE TABLE features(pos INTEGER PRIMARY KEY,gene TEXT,transcript TEXT,reason TEXT)")
    else:
        db.execute("CREATE TABLE features(chrom TEXT,read_id TEXT,gene TEXT,transcript TEXT,reason TEXT,PRIMARY KEY(chrom,read_id)) WITHOUT ROWID")
    if genome_path is None:
        db.execute("CREATE TABLE genome(read_id TEXT PRIMARY KEY,mapq INTEGER) WITHOUT ROWID")
    else:
        # MAPQ lookup data can be discarded without retaining/freeing its pages in features.
        db.execute("ATTACH DATABASE ? AS maps", (str(genome_path),))
        db.execute("PRAGMA maps.journal_mode=MEMORY")
        db.execute("PRAGMA maps.synchronous=OFF")
        db.execute("PRAGMA main.cache_size=-16384")
        db.execute("PRAGMA maps.cache_size=-16384")
        if ordered:
            # Append in primary BAM order. The covering index also returns the rowid,
            # so the MAPQ lookup supplies a compact key for each assignment.
            db.execute("CREATE TABLE maps.genome(read_id TEXT,mapq INTEGER)")
            db.execute("CREATE INDEX maps.by_read ON genome(read_id,mapq)")
        else:
            db.execute("CREATE TABLE maps.genome(read_id TEXT PRIMARY KEY,mapq INTEGER) WITHOUT ROWID")
    return db


class ChromosomeFeatureLookup:
    """Keep at most one read-only chromosome index open during coordinate-order output."""

    def __init__(self, paths):
        self.paths = paths
        self.chrom = None
        self.db = None

    def lookup(self, chrom, names):
        path = self.paths.get(chrom)
        if path is None:
            return {}
        if chrom != self.chrom:
            self.close()
            self.db = sqlite3.connect(Path(path).resolve().as_uri() + "?mode=ro", uri=True)
            self.db.execute("PRAGMA cache_size=-32768")
            self.db.execute("PRAGMA temp_store=MEMORY")
            self.chrom = chrom
        return lookup_batch(self.db, "features", names, chrom)

    def close(self):
        if self.db is not None:
            self.db.close()
        self.chrom = None

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


class OrderedFeatureLookup:
    """Read one chromosome at a time. Tagged BAM may omit reads without CB/UR."""

    def __init__(self, paths):
        self.paths = paths
        self.chrom = None
        self.handle = None

    def lookup(self, chrom, names):
        path = self.paths.get(chrom)
        if path is None:  # Unannotated contig or no assembled transcripts.
            return {}
        if self.chrom != chrom:
            self.close()
            self.handle = gzip.open(path, "rt", newline="")
            self.rows = csv.reader(self.handle, delimiter="\t", strict=True)
            self.chrom = chrom
        result = {}
        for name in names:
            for read_id, gene, tx, reason in self.rows:
                if read_id == name:
                    result[name] = gene, tx, reason
                    break
            else:
                raise ValueError(f"BAM / feature order mismatch on {chrom} at read {name}")
        return result

    def close(self):
        if self.handle is not None:
            self.handle.close()
            self.handle = None
        self.chrom = None


@lru_cache(maxsize=16)
def feature_lookup_sql(count):
    placeholders = ",".join("?" for _ in range(count))
    return ("SELECT read_id,gene,transcript,reason FROM features "
            f"WHERE chrom=? AND read_id IN ({placeholders})")


def lookup_features(db, names, chrom):
    keys = sorted(set(names))
    max_variables = db.getlimit(sqlite3.SQLITE_LIMIT_VARIABLE_NUMBER) if hasattr(db, "getlimit") else 999
    chunk_size = min(10_000, max_variables - 1)
    result = {}
    for start in range(0, len(keys), chunk_size):
        chunk = keys[start:start + chunk_size]
        for read_id, gene, transcript, reason in db.execute(feature_lookup_sql(len(chunk)), (chrom, *chunk)):
            result[read_id] = gene, transcript, reason
    return result


def lookup_batch(db, table, names, chrom=None, *, ordered=False):
    if table == "features":
        return lookup_features(db, names, chrom)
    if table != "genome":
        raise ValueError(f"Invalid lookup table: {table}")
    db.execute("CREATE TEMP TABLE IF NOT EXISTS lookup_reads(read_id TEXT PRIMARY KEY) WITHOUT ROWID")
    db.execute("DELETE FROM lookup_reads")
    db.executemany("INSERT INTO lookup_reads VALUES (?)", ((n,) for n in sorted(set(names))))
    # Read requests in key order for locality; one join per batch, not one SELECT/read.
    if ordered:
        rows = db.execute("SELECT r.read_id,g.mapq,g.rowid FROM lookup_reads r "
                          "CROSS JOIN genome g ON g.read_id=r.read_id")
        # Keep the last primary's MAPQ, just as INSERT OR REPLACE did. Retained
        # duplicate names will fail the global check, even across chromosomes.
        result = {}
        for name, mapq, pos in rows:
            if name not in result or result[name][1] < pos:
                result[name] = mapq, pos
        return result
    rows = db.execute("SELECT r.read_id,g.mapq FROM lookup_reads r CROSS JOIN genome g ON g.read_id=r.read_id")
    return {row[0]: row[1:] for row in rows}


def iter_valid_read_tags(path):
    with open(path, encoding="utf-8", newline="") as handle:
        rows = csv.reader(handle, delimiter="\t", strict=True)
        header = next(rows, [])
        try:
            columns = [header.index(name) for name in READ_TAG_COLUMNS]
        except ValueError as error:
            raise ValueError(f"Missing read tag column in {path}: {error}") from error
        for row in rows:
            if not row:
                continue
            if len(row) != len(header):
                raise ValueError(f"Invalid number of read tag columns in {path} at line {rows.line_num}")
            values = tuple(row[index].strip() for index in columns)
            if all(values[:3]):
                yield values


@contextmanager
def open_read_tag_index(tags_path, db_path):
    """Index the first valid tag row per read in a disposable, bounded-cache database."""
    started = time.monotonic()
    with closing(sqlite3.connect(db_path)) as db:
        # This database is built from scratch, outside the GN/TX duplicate-check transaction.
        journal_mode = db.execute("PRAGMA journal_mode=OFF").fetchone()[0]
        db.execute("PRAGMA synchronous=OFF")
        db.execute(f"PRAGMA cache_size=-{READ_TAG_CACHE_KIB}")
        db.execute("PRAGMA temp_store=FILE")
        db.execute("""
            CREATE TABLE read_tags (
                read_id TEXT PRIMARY KEY, cb TEXT, ur TEXT, cr TEXT,
                c5 TEXT, c3 TEXT, u5 TEXT, u3 TEXT
            ) WITHOUT ROWID
        """)
        with closing(iter_valid_read_tags(tags_path)) as rows:
            while batch := list(itertools.islice(rows, BATCH_SIZE)):
                db.executemany("INSERT OR IGNORE INTO read_tags VALUES (?,?,?,?,?,?,?,?)", batch)
                db.commit()
        count = db.total_changes
    log(f"Stage index_read_tags elapsed: {time.monotonic() - started:.2f}s; "
        f"reads={count}; bytes={Path(db_path).stat().st_size}; "
        f"cache_KiB={READ_TAG_CACHE_KIB}; journal_mode={journal_mode}")
    uri = Path(db_path).resolve().as_uri() + "?mode=ro"
    with closing(sqlite3.connect(uri, uri=True)) as db:
        db.execute(f"PRAGMA cache_size=-{READ_TAG_CACHE_KIB}")
        db.execute("PRAGMA temp_store=FILE")
        yield db


@lru_cache(maxsize=16)
def read_tag_lookup_sql(count):
    placeholders = ",".join("?" for _ in range(count))
    return f"SELECT * FROM read_tags WHERE read_id IN ({placeholders})"


def lookup_read_tags(db, names):
    keys = sorted(set(names))
    max_variables = db.getlimit(sqlite3.SQLITE_LIMIT_VARIABLE_NUMBER) if hasattr(db, "getlimit") else 999
    chunk_size = min(BATCH_SIZE, max_variables)
    result = {}
    for start in range(0, len(keys), chunk_size):
        chunk = keys[start:start + chunk_size]
        result.update((row[0], row[1:]) for row in db.execute(read_tag_lookup_sql(len(chunk)), chunk))
    return result


def apply_read_tags(record, values):
    updates = {tag: value for tag, value in zip(BAM_READ_TAGS, values) if value}
    if not any(record.has_tag(tag) for tag in updates):
        for tag, value in updates.items():
            record.set_tag(tag, value, value_type="Z", replace=False)
        return
    # The native tagger updates existing Z tags in place and appends new ones.
    tags = []
    for tag, value, kind in record.get_tags(with_value_type=True):
        if tag in updates:
            if kind != "Z":
                raise ValueError(f"Cannot replace non-string {tag} tag on read {record.query_name}")
            value = updates.pop(tag)
        elif kind == "I" and value < 0:
            # Pysam's bulk tag reader may expose unsigned BAM integers as signed.
            value += 1 << 32
        tags.append((tag, value) if kind == "B" else (tag, value, kind))
    tags.extend((tag, value, "Z") for tag, value in updates.items())
    record.set_tags(tags)


def validate_read_ids(db, names):
    db.execute("SAVEPOINT validate_ids")
    try:
        db.executemany("INSERT INTO counted_reads VALUES (?)", ((n,) for n in sorted(names)))
    except sqlite3.IntegrityError:
        db.execute("ROLLBACK TO validate_ids")
        # Error path only: replay to report the same offending input name.
        for name in names:
            try:
                db.execute("INSERT INTO counted_reads VALUES (?)", (name,))
            except sqlite3.IntegrityError as error:
                raise ValueError(f"Duplicate primary read name: {name}; input FASTQ read IDs must be unique") from error
        raise
    finally:
        db.execute("RELEASE validate_ids")


def ordered_parallel_map(function, items, jobs):
    if jobs == 1:
        yield from map(function, items)
        return
    items = iter(items)
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        pending = deque(pool.submit(function, item) for item in itertools.islice(items, jobs))
        try:
            while pending:
                result = pending.popleft().result()
                item = next(items, None)
                if item is not None:
                    pending.append(pool.submit(function, item))
                yield result
        finally:
            for future in pending:
                future.cancel()


def fastq_bytes(record):
    import pysam

    name = record.query_name
    sequence = record.get_forward_sequence()
    if sequence is None:
        raise ValueError(f"Missing sequence for {name}")
    qualities = record.get_forward_qualities() if record.query_qualities is not None else None
    quality = pysam.array_to_qualitystring(qualities) if qualities is not None else "B" * len(sequence)
    return f"@{name}\n{sequence}\n+\n{quality}\n".encode()


def execution_layout(threads, jobs):
    if threads < 1 or jobs < 1:
        raise ValueError("threads and jobs must be positive")
    effective = min(jobs, max(1, threads // 8))
    return effective, threads // effective


def process_chromosome(item, args, root, genome, threads):
    number, chrom, gtf = item
    started = time.monotonic()
    directory = root / f"chrom_{number:05d}"
    directory.mkdir()
    genome_db = directory / "genome.sqlite"
    ordered = getattr(args, "writeback", "sqlite") == "stream"
    db = open_scratch_database(directory / "features.sqlite", genome_path=genome_db, ordered=ordered)
    try:
        assembly_kwargs = {}
        if getattr(args, "stringtie_bin", None):
            assembly_kwargs["stringtie_bin"] = stringtie_executable(args.stringtie_bin)
        assemble(args.bam, chrom, gtf, genome, directory, threads, args.stringtie_opts, f"flora_chr{number}", **assembly_kwargs)
        fasta = directory / "transcriptome.fa"
        if fasta.exists() and fasta.stat().st_size:
            remap_chromosome(db, args.bam, chrom, fasta, directory / "transcript.bam", threads)
            candidates = load_candidates(directory / "gffcompare.stringtie.gff.tmap", gtf)
            assign_chromosome(db, chrom, directory / "transcript.bam", candidates, args.mapq, ordered=ordered)
        db.commit()
        if ordered:
            export_ordered_features(db, directory / "features.tsv.gz", chrom)
    finally:
        db.close()
    genome_db.unlink()
    log(f"Stage chromosome ({chrom}) elapsed: {time.monotonic() - started:.2f}s (includes its internal stages)")
    return directory, chrom, gtf


def timed_run(command):
    started = time.monotonic()
    log(shlex.join([str(x) for x in command]))
    subprocess.run(command, check=True)
    log(f"Stage {command[0]} elapsed: {time.monotonic() - started:.2f}s")


def open_text(path):
    # A workflow may stage a compressed annotation under a fixed genes.gtf name.
    with open(path, "rb") as source:
        compressed = source.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if compressed else open(path)


def attributes(text):
    return dict(re.findall(r'(\w+)\s+"([^"]*)"', text))


def split_annotation(gtf, root):
    paths = {}
    last_chrom = None
    handle = None
    try:
        with open_text(gtf) as source:
            for line in source:
                if line.startswith("#") or not line.strip():
                    continue
                fields = line.split("\t")
                if len(fields) != 9:
                    raise ValueError("Reference annotation must be a nine-column GTF")
                chrom = fields[0]
                if chrom not in paths:
                    paths[chrom] = root / f"chrom_{len(paths):05d}.gtf"
                if chrom != last_chrom:
                    if handle:
                        handle.close()
                    handle = paths[chrom].open("a")
                    last_chrom = chrom
                handle.write(line)
    finally:
        if handle:
            handle.close()
    return paths


def reference_transcripts(gtf):
    transcripts, gene_names, exon_names = {}, {}, {}
    with open_text(gtf) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            attr = attributes(fields[8])
            feature = fields[2].lower()
            gene_id = attr.get("gene_id")
            if gene_id in {"", "-", ".", "NA"}:
                gene_id = None
            name = next((attr[key] for key in ("gene_name", "genename")
                         if attr.get(key) not in {None, "", "-", ".", "NA"}), None)
            if gene_id and name:
                if feature == "gene":
                    gene_names.setdefault(gene_id, name)
                elif feature == "exon":
                    exon_names.setdefault(gene_id, name)
            tx = attr.get("transcript_id")
            if tx and feature in {"transcript", "mrna"}:
                transcripts[tx] = (gene_id, name)
    result = {}
    # Resolve after the full scan: gene/exon names may follow transcript records.
    for tx, (gene_id, name) in transcripts.items():
        gene = name or gene_names.get(gene_id) or exon_names.get(gene_id) or gene_id
        if not gene:
            raise ValueError(f"Reference transcript {tx} has no gene_name or gene_id in {gtf}")
        result[tx] = gene
    return result


def load_candidates(tmap, gtf):
    reference = reference_transcripts(gtf)
    result = {}
    with open(tmap) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            tx = row["ref_id"]
            # ONT counts only assembled candidates linked to reference transcripts.
            if tx not in reference:
                continue
            assigned_tx = "-" if row["class_code"] in EXCLUDED_CLASSES else tx
            result[row["qry_id"]] = (reference[tx], assigned_tx)
    return result


def make_hit(record, candidates, lengths):
    pair = candidates.get(record.reference_name)
    if pair is None:
        return None
    read_length = record.infer_read_length() or 0
    if not read_length:
        return None
    return Hit(
        pair[0], pair[1], record.get_tag("AS") if record.has_tag("AS") else 0,
        record.query_alignment_length / read_length,
        (record.reference_end - record.reference_start) / lengths[record.reference_name],
        record.mapping_quality,
    )


def assign_chromosome(db, chrom, transcript_bam, candidates, min_mapq, *, ordered=False):
    import pysam

    started = time.monotonic()
    processed = 0
    last_progress = started
    with pysam.AlignmentFile(transcript_bam, "rb", check_sq=False) as bam:
        lengths = dict(zip(bam.references, bam.lengths))
        batch = []
        def flush():
            mapqs = lookup_batch(db, "genome", [name for name, _ in batch], ordered=ordered)
            pending = []
            for name, hits in batch:
                if name not in mapqs:
                    continue
                gene, tx = select_features(hits, mapqs[name][0], min_mapq)
                reason = "candidate" if hits else "no_reference_candidate"
                if hits and gene == "-" and tx == "-":
                    reason = "ambiguous_or_zero_transcript_mapq"
                key = (mapqs[name][1],) if ordered else (chrom, name)
                pending.append((*key, gene, tx, reason))
            sql = "VALUES (?,?,?,?)" if ordered else "VALUES (?,?,?,?,?)"
            db.executemany("INSERT OR REPLACE INTO features " + sql, pending)
            db.commit()
            batch.clear()
        for name, records in itertools.groupby(bam, key=lambda a: a.query_name):
            hits = [make_hit(a, candidates, lengths) for a in records
                    if not a.is_unmapped and not a.is_supplementary]
            hits = [h for h in hits if h is not None]
            batch.append((name, hits))
            processed += 1
            if len(batch) >= BATCH_SIZE:
                flush()
                now = time.monotonic()
                if processed % 1000000 == 0 or now - last_progress >= 30:
                    log(f"feature_assignment ({chrom}): {processed} reads, {processed / max(now - started, 0.001):.0f} reads/s")
                    last_progress = now
        if batch:
            flush()
    log(f"Stage feature_assignment ({chrom}) elapsed: {time.monotonic() - started:.2f}s; reads={processed}")


def stringtie_executable(value):
    # Preserve explicit ./name paths: Path('./name') otherwise stringifies to name.
    return str(Path(value).expanduser().resolve()) if value is not None else "stringtie"


def assembly_command(binary, gtf, output, threads, options, label):
    return [str(binary), "-L", *shlex.split(options), "-p", str(threads),
            "-G", str(gtf), "-l", label, "-o", str(output), "-"]


def assemble(bam, chrom, gtf, genome, directory, threads, options, label, stringtie_bin="stringtie"):
    started = time.monotonic()
    view = subprocess.Popen(["samtools", "view", "-h", str(bam), chrom], stdout=subprocess.PIPE)
    command = assembly_command(stringtie_bin, gtf, directory / "stringtie.gff", threads, options, label)
    log(shlex.join(command))
    try:
        result = subprocess.run(command, stdin=view.stdout)
    finally:
        view.stdout.close()
        view_code = view.wait()
    if view_code:
        raise subprocess.CalledProcessError(view_code, view.args)
    result.check_returncode()
    log(f"Stage stringtie ({chrom}) elapsed: {time.monotonic() - started:.2f}s")
    # An empty assembly is a valid outcome for sparse chromosomes.
    with (directory / "stringtie.gff").open() as handle:
        has_exons = any(not line.startswith("#") and "\texon\t" in line for line in handle)
    if not has_exons:
        log(f"No assembled transcripts on {chrom}")
        return
    timed_run(["gffread", "-g", str(genome), "-w", str(directory / "transcriptome.fa"),
               str(directory / "stringtie.gff")])
    timed_run(["gffcompare", "-o", str(directory / "gffcompare"), "-r", str(gtf),
               str(directory / "stringtie.gff")])


def remap_chromosome(db, bam_path, chrom, fasta, output, threads):
    import pysam

    started = time.monotonic()
    sort_threads = min(3, max(1, threads // 4))
    view_threads = int(threads >= 8)
    mm = ["minimap2", "-ax", "map-ont", "--cap-kalloc", "100m", "--cap-sw-mem", "50m",
          "--end-bonus", "10", "-p", "0.9", "-N", "3", "-t", str(max(threads - sort_threads - view_threads, 1)), str(fasta), "-"]
    log(shlex.join(mm))
    processes = []
    try:
        aligner = subprocess.Popen(mm, stdin=subprocess.PIPE, stdout=subprocess.PIPE)
        processes.append(aligner)
        viewer = subprocess.Popen(["samtools", "view", "-h", "-@", str(view_threads), "-u", "-F", "2052", "-"],
                                  stdin=aligner.stdout, stdout=subprocess.PIPE)
        processes.append(viewer)
        aligner.stdout.close()
        sorter = subprocess.Popen(["samtools", "sort", "-n", "-@", str(sort_threads), "--no-PG", "-o", str(output), "-"],
                                  stdin=viewer.stdout)
        processes.append(sorter)
        viewer.stdout.close()
        pending = []
        buffer = bytearray()
        n_reads = 0
        with pysam.AlignmentFile(bam_path, "rb", threads=1) as bam:
            for record in bam.fetch(chrom):
                if record.is_unmapped or record.is_secondary or record.is_supplementary:
                    continue
                buffer.extend(fastq_bytes(record))
                if len(buffer) >= 1024 * 1024:
                    aligner.stdin.write(buffer)
                    buffer.clear()
                pending.append((record.query_name, record.mapping_quality))
                n_reads += 1
                if len(pending) >= BATCH_SIZE:
                    db.executemany("INSERT OR REPLACE INTO genome VALUES (?,?)", pending)
                    # Bound the in-memory rollback journal when building the index.
                    db.commit()
                    pending.clear()
        if buffer:
            aligner.stdin.write(buffer)
        db.executemany("INSERT OR REPLACE INTO genome VALUES (?,?)", pending)
        db.commit()
        aligner.stdin.close()
        log(f"Stage transcript_input ({chrom}) elapsed: {time.monotonic() - started:.2f}s; reads={n_reads} (includes pipe backpressure)")
        codes = [p.wait() for p in processes]
        for p, code in zip(processes, codes):
            if code:
                raise subprocess.CalledProcessError(code, p.args)
    except BaseException:
        for p in processes:
            if p.poll() is None:
                p.terminate()
        for p in processes:
            p.wait()
        raise
    log(f"Stage transcript_remapping ({chrom}) elapsed: {time.monotonic() - started:.2f}s")


def write_tagged_assignments(db, tagged_bam, output_bam, gene_tsv, transcript_tsv, min_mapq, threads,
                             feature_lookup=None, read_tag_db=None, read_ids=None):
    import pysam
    from collections import Counter

    stats = Counter()
    started = time.monotonic()
    processed = 0
    lookup_seconds = 0.0
    id_seconds = 0.0
    tag_lookup_seconds = 0.0
    last_progress = started
    log("Starting tagged_assignment_output: bounded batches, primary records only")
    if read_ids is None:
        db.execute("CREATE TABLE IF NOT EXISTS counted_reads(read_id TEXT PRIMARY KEY) WITHOUT ROWID")
    with pysam.AlignmentFile(tagged_bam, "rb", threads=max(1, min(threads // 4, 2))) as source, \
            pysam.AlignmentFile(output_bam, "wb", template=source, threads=max(1, min(threads, 8))) as dest, \
            open(gene_tsv, "w") as genes, open(transcript_tsv, "w") as transcripts:
        primary = (r for r in source if not (r.is_secondary or r.is_supplementary or r.is_unmapped))
        while batch := list(itertools.islice(primary, BATCH_SIZE)):
            if read_tag_db is not None:
                phase = time.monotonic()
                read_tags = lookup_read_tags(read_tag_db, (r.query_name for r in batch))
                batch = [r for r in batch if r.query_name in read_tags]
                tag_lookup_seconds += time.monotonic() - phase
                if not batch:
                    continue
            phase = time.monotonic()
            names = [r.query_name for r in batch]
            if read_ids is None:
                validate_read_ids(db, names)
                db.commit()
            else:
                read_ids.add(names)
            id_seconds += time.monotonic() - phase
            phase = time.monotonic()
            by_chrom = {}
            for record, name in zip(batch, names):
                by_chrom.setdefault(record.reference_name, []).append(name)
            features = {chrom: (feature_lookup.lookup(chrom, names) if feature_lookup is not None
                                else lookup_batch(db, "features", names, chrom))
                        for chrom, names in by_chrom.items()}
            lookup_seconds += time.monotonic() - phase
            gene_lines, tx_lines = [], []
            for record, rid in zip(batch, names):
                if read_tag_db is not None:
                    apply_read_tags(record, read_tags[rid])
                gene, tx, reason = features[record.reference_name].get(rid, ("-", "-", "no_reference_candidate"))
                status = "Assigned" if gene != "-" else (
                    "Unassigned_mapq" if record.mapping_quality < min_mapq else "Unassigned_no_features")
                if gene == "-" and reason == "ambiguous_or_zero_transcript_mapq" and record.mapping_quality >= min_mapq:
                    status = "Unassigned_ambiguous"
                tx_status = "Assigned" if tx != "-" else (
                    "Unassigned_ambiguous" if reason != "no_reference_candidate" else "Unassigned_no_features")
                gene_out, tx_out = (gene if gene != "-" else "NA"), (tx if tx != "-" else "NA")
                gene_lines.append(f"{rid}\t{status}\t{record.mapping_quality}\t{gene_out}\n")
                tx_lines.append(f"{rid}\t{tx_status}\t{record.mapping_quality}\t{gene_out}\t{tx_out}\n")
                record.set_tag("GN", gene_out, value_type="Z")
                record.set_tag("TX", tx_out, value_type="Z")
                dest.write(record)
                stats[f"gene:{status}"] += 1
                stats[f"transcript:{tx_status}"] += 1
                stats[f"reason:{reason}"] += 1
            genes.writelines(gene_lines)
            transcripts.writelines(tx_lines)
            processed += len(batch)
            now = time.monotonic()
            if processed % 1000000 == 0 or now - last_progress >= 30:
                log(f"tagged_assignment_output: {processed} reads, {processed / max(now - started, 0.001):.0f} reads/s")
                last_progress = now
    if read_ids is not None:
        phase = time.monotonic()
        read_ids.finish()
        id_seconds += time.monotonic() - phase
    log(f"Stage validate_primary_ids elapsed: {id_seconds:.2f}s (included in tagged_assignment_output)")
    if read_tag_db is not None:
        log(f"Stage batched_read_tag_lookup elapsed: {tag_lookup_seconds:.2f}s (included in tagged_assignment_output)")
    log(f"Stage batched_feature_lookup elapsed: {lookup_seconds:.2f}s (included in tagged_assignment_output)")
    log(f"Stage tagged_assignment_output elapsed: {time.monotonic() - started:.2f}s; reads={processed}")
    started = time.monotonic()
    pysam.index("-@", str(max(1, min(threads, 8))), str(output_bam))
    log(f"Stage feature_bam_index elapsed: {time.monotonic() - started:.2f}s")
    return dict(stats)


def tool_versions(args):
    selected_stringtie = stringtie_executable(getattr(args, "stringtie_bin", None))
    for name in ("minimap2", "samtools", selected_stringtie, "gffread", "gffcompare"):
        if shutil.which(name) is None:
            raise RuntimeError(f"Missing required tool: {name}; update the Flora conda environment")
    versions = {"behavior_reference": REFERENCE_VERSION, "reference_commit": REFERENCE_COMMIT,
                "reference_container": REFERENCE_CONTAINER, "reference_withdrawn": REFERENCE_WITHDRAWN}
    for name, flag in [("minimap2", "--version"), ("samtools", "--version"),
                       ("stringtie", "--version"), ("gffread", "--version"), ("gffcompare", "--version")]:
        command_name = selected_stringtie if name == "stringtie" else name
        p = subprocess.run([command_name, flag], capture_output=True, text=True, errors="replace")
        versions[name] = ((p.stdout + p.stderr).strip().splitlines() or ["unknown"])[0]
    stringtie_path = Path(shutil.which(selected_stringtie)).resolve()
    versions["stringtie_executable"] = str(stringtie_path)
    versions["stringtie_sha256"] = hashlib.sha256(stringtie_path.read_bytes()).hexdigest()
    versions["stringtie_input_lookup_requested"] = os.environ.get("STRINGTIE_INPUT_LOOKUP", "default")
    if versions["stringtie"] != "2.2.2":
        raise RuntimeError("The ONT 3.3.0 comparison backend requires StringTie 2.2.2; update the pinned Flora conda environment")
    log("ONT 3.3.0 was withdrawn upstream; using the recorded historical source commit for comparison")
    log(f"Behavior reference: {REFERENCE_VERSION}; {json.dumps(versions)}")
    return versions


def indexed_genome(path, root):
    if Path(str(path) + ".fai").is_file():
        # A workflow may have staged the FASTA and index as separate symlinks.
        return path.absolute()
    genome = path.resolve()
    if Path(str(genome) + ".fai").is_file():
        return genome
    linked = root / "reference.fa"
    linked.symlink_to(genome)
    timed_run(["samtools", "faidx", str(linked)])
    return linked


def chromosome_work(args, root):
    import pysam

    annotations = split_annotation(args.gtf, root)
    if not reference_transcripts(args.gtf):
        raise ValueError("ONT feature assignment requires reference transcript/mRNA records with transcript_id and gene_name or gene_id in the GTF")
    with pysam.AlignmentFile(args.bam, "rb") as bam:
        mapped = {s.contig for s in bam.get_index_statistics() if s.mapped}
    # Keep the original GTF ordinal, including gaps for contigs without reads.
    return [(n, chrom, path) for n, (chrom, path) in enumerate(annotations.items()) if chrom in mapped]


@contextmanager
def transcriptome_outputs(out, sample):
    with gzip.open(out / f"{sample}.transcriptome.fa.gz", "wt") as fa_out, \
            gzip.open(out / f"{sample}.transcriptome.gtf.gz", "wt") as gtf_out:
        yield fa_out, gtf_out


def append_transcriptome(directory, outputs):
    for name, dest in zip(("transcriptome.fa", "gffcompare.annotated.gtf"), outputs):
        source = directory / name
        if source.exists():
            with source.open() as handle:
                shutil.copyfileobj(handle, dest)


def finish_assignments(args, root, out, db, feature_paths):
    read_tags = getattr(args, "read_tags", None)
    source_bam = args.bam if read_tags is not None else args.tagged_bam
    tag_index = (open_read_tag_index(read_tags, root / "read_tags.sqlite")
                 if read_tags is not None else nullcontext())
    if getattr(args, "writeback", "sqlite") == "stream":
        # This helper is only needed for Nextflow gather, not the standalone runtime.
        if __package__:
            from .ont_read_ids import PartitionedReadIds
        elif __name__ == "__main__":
            from ont_read_ids import PartitionedReadIds
        else:
            from scripts.ont_read_ids import PartitionedReadIds
        checker = PartitionedReadIds(root)
        lookup = closing(OrderedFeatureLookup(feature_paths))
    else:
        checker = nullcontext()
        lookup = ChromosomeFeatureLookup(feature_paths)
    with lookup as feature_lookup, tag_index as read_tag_db, checker as read_ids:
        stats = write_tagged_assignments(db, source_bam, args.output_bam, args.gene_assigns,
                                         args.transcript_assigns, args.mapq, args.threads,
                                         feature_lookup=feature_lookup, read_tag_db=read_tag_db, read_ids=read_ids)
    (out / "assignment_summary.json").write_text(json.dumps(stats, indent=2) + "\n")


def run(args):
    out = args.output_dir.resolve()
    out.mkdir(parents=True, exist_ok=True)
    versions = tool_versions(args)
    (out / "tool_versions.json").write_text(json.dumps(versions, indent=2) + "\n")
    jobs, worker_threads = execution_layout(args.threads, getattr(args, "jobs", 1))
    scratch_parent = Path(getattr(args, "temp_dir", None) or out / ".flora-scratch").resolve()
    scratch_parent.mkdir(parents=True, exist_ok=True)
    log(f"Scheduling: requested_jobs={getattr(args, 'jobs', 1)} effective_jobs={jobs} total_threads={args.threads} threads_per_job={worker_threads}; auxiliary tool threads may be additional")
    with tempfile.TemporaryDirectory(prefix="ont-work-", dir=scratch_parent) as temp:
        root = Path(temp)
        log(f"Scratch directory: {root}; disposable databases are not resumable")
        log_disk_space("Scratch free space", root)
        genome = indexed_genome(args.genome, root)
        saved_run = out / "intermediates" / root.name
        if args.save_intermediate:
            saved_run.mkdir(parents=True)
        db = open_scratch_database(root / "assignments.sqlite")
        try:
            feature_root = root / "feature_index"
            feature_root.mkdir()
            feature_paths = {}
            work = chromosome_work(args, root)
            def worker(item):
                return process_chromosome(item, args, root, genome, worker_threads)
            with transcriptome_outputs(out, args.sample) as outputs:
                for directory, chrom, gtf in ordered_parallel_map(worker, work, jobs):
                    append_transcriptome(directory, outputs)
                    phase = time.monotonic()
                    feature_paths[chrom] = feature_root / f"{directory.name}.sqlite"
                    (directory / "features.sqlite").rename(feature_paths[chrom])
                    log(f"Stage register_feature_index ({chrom}) elapsed: {time.monotonic() - phase:.2f}s; no database copy")
                    if args.save_intermediate:
                        shutil.copyfile(gtf, directory / "reference.gtf")
                        shutil.move(str(directory), str(saved_run / directory.name))
                    else:
                        shutil.rmtree(directory)
            finish_assignments(args, root, out, db, feature_paths)
        except (OSError, sqlite3.DatabaseError, subprocess.CalledProcessError):
            log_disk_space("Scratch free space at failure", root)
            log_disk_space("Output free space at failure", out)
            log("Check filesystem space and quota. Use --ont-temp-dir in Flora to select a larger scratch filesystem.")
            raise
        finally:
            db.close()


@contextmanager
def staged_directory(destination):
    """Publish a completed task directory in one rename, never append to old shards."""
    if destination.exists() and (not destination.is_dir() or any(destination.iterdir())):
        raise FileExistsError(f"Task output is not empty: {destination}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".ont-stage-", dir=destination.parent) as temp:
        result = Path(temp) / "result"
        result.mkdir()
        yield result
        result.rename(destination)


@contextmanager
def task_scratch(args):
    parent = args.temp_dir or args.output_dir.parent
    parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="ont-work-", dir=parent) as temp:
        try:
            yield Path(temp)
        except (OSError, sqlite3.DatabaseError, subprocess.CalledProcessError):
            log_disk_space("Scratch free space at failure", temp)
            log_disk_space("Output free space at failure", args.output_dir.parent)
            raise


def file_digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def prepare(args):
    import pysam

    with staged_directory(args.output_dir) as plan:
        work = chromosome_work(args, plan)
        manifest = {
            "version": 1, "bam_bytes": args.bam.stat().st_size, "gtf_sha256": file_digest(args.gtf),
            "chromosomes": [{"number": number, "chrom": chrom} for number, chrom, _ in work],
            "annotation_sha256": {gtf.name: file_digest(gtf) for _, _, gtf in work},
        }
        # Check the small BAM index across tasks without repeatedly scanning the BAM.
        bai = Path(str(args.bam) + ".bai")
        if bai.is_file():
            manifest["bai_sha256"] = file_digest(bai)
        if args.genome is not None:
            # Index once under the staged plan. Never write beside a shared FASTA.
            link = plan / "reference.fa"
            link.symlink_to(args.genome.resolve(strict=True))
            pysam.faidx(str(link))
            link.unlink()
            manifest["genome_bytes"] = args.genome.stat().st_size
            manifest["fai_sha256"] = file_digest(plan / "reference.fa.fai")
        (plan / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


def load_plan(args):
    path = args.plan / "manifest.json"
    plan = json.loads(path.read_text())
    if plan["version"] != 1 or plan["bam_bytes"] != args.bam.stat().st_size:
        raise ValueError("Plan version or alignment size mismatch")
    if "bai_sha256" in plan and file_digest(Path(str(args.bam) + ".bai")) != plan["bai_sha256"]:
        raise ValueError("Plan BAM index mismatch")
    if getattr(args, "gtf", None) and plan["gtf_sha256"] != file_digest(args.gtf):
        raise ValueError("Plan GTF mismatch")
    if "genome_bytes" in plan:
        if (plan["genome_bytes"] != args.genome.stat().st_size or
                plan["fai_sha256"] != file_digest(args.plan / "reference.fa.fai")):
            raise ValueError("Plan genome or index mismatch")
    work = {}
    seen = set()
    previous = -1
    for entry in plan["chromosomes"]:
        number, chrom = entry["number"], entry["chrom"]
        if type(number) is not int or number <= previous or not chrom or chrom in seen:
            raise ValueError("Invalid chromosome order or duplicate entry in plan")
        work[number] = chrom
        seen.add(chrom)
        previous = number
    if getattr(args, "number", None) in work:
        gtf = args.plan / f"chrom_{args.number:05d}.gtf"
        if file_digest(gtf) != plan["annotation_sha256"][gtf.name]:
            raise ValueError(f"Chromosome GTF mismatch: {gtf}")
    # Task paths may change across workers. Bind shards to the plan and tool identities.
    versions = tool_versions(args)
    signature = {
        "plan_sha256": file_digest(path), "mapq": args.mapq, "stringtie_opts": args.stringtie_opts,
        "tools": {k: v for k, v in versions.items() if k != "stringtie_executable"},
    }
    # Keep compatibility with existing read-ID-sorted TSVs. An ordered shard
    # must never be interpreted as a legacy index, or vice versa.
    if args.writeback == "stream":
        signature["writeback"] = "bam-order-v1"
    return work, signature, versions


def export_ordered_features(db, path, chrom):
    """Include a row even if the primary read did not align to a transcript."""
    started = time.monotonic()
    rows = db.execute("""
        SELECT g.read_id, COALESCE(f.gene,'-'), COALESCE(f.transcript,'-'),
               COALESCE(f.reason,'no_reference_candidate')
        FROM maps.genome g LEFT JOIN features f ON f.pos=g.rowid
        ORDER BY g.rowid
    """)
    with gzip.open(path, "wt", compresslevel=1, newline="") as handle:
        csv.writer(handle, delimiter="\t", lineterminator="\n").writerows(rows)
    log(f"Stage ordered_feature_export ({chrom}) elapsed: {time.monotonic() - started:.2f}s")


def export_features(directory, out, chrom):
    # Never pass a disposable, synchronous=OFF database to another task.
    uri = (directory / "features.sqlite").resolve().as_uri() + "?mode=ro"
    with closing(sqlite3.connect(uri, uri=True)) as db, \
            gzip.open(out / "features.tsv.gz", "wt", compresslevel=1, newline="") as handle:
        rows = db.execute("SELECT read_id, gene, transcript, reason FROM features "
                          "WHERE chrom = ? ORDER BY read_id", (chrom,))
        csv.writer(handle, delimiter="\t", lineterminator="\n").writerows(rows)


SHARD_FILES = ("features.tsv.gz", "transcriptome.fa", "gffcompare.annotated.gtf")


def chromosome(args):
    work, signature, _ = load_plan(args)
    if args.number not in work:
        raise ValueError(f"Unscheduled chromosome number: {args.number}")
    chrom = work[args.number]
    gtf = args.plan / f"chrom_{args.number:05d}.gtf"
    with staged_directory(args.output_dir) as out, task_scratch(args) as root:
        index = args.plan / "reference.fa.fai"
        if index.is_file():
            genome = root / "reference.fa"
            genome.symlink_to(args.genome.resolve(strict=True))
            (root / "reference.fa.fai").symlink_to(index.resolve())
        else:
            genome = indexed_genome(args.genome, root)
        directory, _, _ = process_chromosome((args.number, chrom, gtf), args, root, genome, args.threads)
        if args.writeback == "stream":
            shutil.move(str(directory / "features.tsv.gz"), str(out / "features.tsv.gz"))
        else:
            export_features(directory, out, chrom)
        for name in SHARD_FILES[1:]:
            source = directory / name
            if source.is_file():
                shutil.copyfile(source, out / name)
            else:
                # A chromosome with no assembled transcripts contributes empty files.
                (out / name).touch()
        if args.save_intermediate:
            (directory / "features.sqlite").unlink()
            shutil.copyfile(gtf, directory / "reference.gtf")
            shutil.move(str(directory), str(out / "intermediates"))
        metadata = {"signature": signature, "number": args.number, "chrom": chrom,
                    "files": {name: file_digest(out / name) for name in SHARD_FILES}}
        (out / "complete.json").write_text(json.dumps(metadata, indent=2) + "\n")


def verify_shard(shard, number, chrom, signature):
    metadata = json.loads((shard / "complete.json").read_text())
    if (metadata["signature"], metadata["number"], metadata["chrom"]) != (signature, number, chrom):
        raise ValueError(f"Chromosome or parameter mismatch in {shard}")
    for name in SHARD_FILES:
        if file_digest(shard / name) != metadata["files"][name]:
            raise ValueError(f"Checksum mismatch for {shard / name}")


def import_shard(shard, chrom, database):
    # Restore sorted rows into a local, bounded-memory index for the existing BAM lookup.
    with closing(open_scratch_database(database)) as db, gzip.open(shard / "features.tsv.gz", "rt", newline="") as handle:
        rows = csv.reader(handle, delimiter="\t", strict=True)
        db.executemany("INSERT INTO features VALUES (?,?,?,?,?)", ((chrom, *row) for row in rows))
        db.commit()


def gather(args):
    import pysam

    work, signature, versions = load_plan(args)
    expected = {f"shard_{n:05d}" for n in work}
    actual = {path.name for path in args.shards.iterdir() if path.name.startswith("shard_")}
    if expected != actual:
        raise ValueError(f"Missing shards: {sorted(expected - actual)}; unexpected shards: {sorted(actual - expected)}")
    with staged_directory(args.output_dir) as out, task_scratch(args) as root:
        (out / "tool_versions.json").write_text(json.dumps(versions, indent=2) + "\n")
        ordered = args.writeback == "stream"
        started = time.monotonic()
        log(f"GN/TX writeback: {args.writeback}")
        feature_paths = {}
        with transcriptome_outputs(out, args.sample) as outputs:
            for number, chrom in work.items():
                shard = args.shards / f"shard_{number:05d}"
                verify_shard(shard, number, chrom, signature)
                if ordered:
                    if (shard / "transcriptome.fa").stat().st_size:
                        feature_paths[chrom] = shard / "features.tsv.gz"
                else:
                    database = root / f"chrom_{number:05d}.sqlite"
                    import_shard(shard, chrom, database)
                    feature_paths[chrom] = database
                append_transcriptome(shard, outputs)
                if args.save_intermediate:
                    shutil.copytree(shard / "intermediates", out / "intermediates" / f"chrom_{number:05d}")
        log(f"Stage gather_shards elapsed: {time.monotonic() - started:.2f}s; chromosomes={len(work)}")
        # Write outside the result paths until all primary IDs have been checked globally.
        staged = argparse.Namespace(**vars(args))
        staged.output_bam = out.parent / "tagged.bam"
        staged.gene_assigns = out.parent / "genes.tsv"
        staged.transcript_assigns = out.parent / "transcripts.tsv"
        with (nullcontext() if ordered else closing(open_scratch_database(root / "assignments.sqlite"))) as db:
            finish_assignments(staged, root, out, db, feature_paths)
        with pysam.AlignmentFile(staged.output_bam, "rb") as bam:
            bam.check_index()
        for field in ("output_bam", "gene_assigns", "transcript_assigns"):
            shutil.move(str(getattr(staged, field)), str(getattr(args, field)))
        shutil.move(str(staged.output_bam) + ".bai", str(args.output_bam) + ".bai")


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    stages = {"prepare": prepare, "chromosome": chromosome, "gather": gather}
    stage = stages[argv.pop(0)] if argv and argv[0] in stages else run
    p = argparse.ArgumentParser(description=__doc__,
                                epilog="Use prepare, chromosome or gather as the first argument for sharded execution.")
    paths = ["bam", "output-dir"]
    if stage is not chromosome:
        paths.append("gtf")
    if stage in (chromosome, gather):
        paths.append("plan")
        p.add_argument("--writeback", choices=("stream", "sqlite"), default="sqlite",
                       help="Feature order and global ID validation used by chromosome/gather")
    if stage is chromosome:
        p.add_argument("--number", required=True, type=int)
    if stage is gather:
        paths.append("shards")
    if stage in (run, gather):
        paths.extend(["output-bam", "gene-assigns", "transcript-assigns"])
        source = p.add_mutually_exclusive_group(required=True)
        source.add_argument("--tagged-bam", type=Path, help="Existing CB/UR-tagged BAM")
        source.add_argument("--read-tags", type=Path, help="Index the read tags TSV in scratch and tag the input BAM inline")
        p.add_argument("--sample", required=True)
        p.add_argument("--jobs", type=int, default=1, help="Concurrent chromosome jobs in standalone mode")
    for name in paths:
        p.add_argument(f"--{name}", required=True, type=Path)
    if stage is prepare:
        p.add_argument("--genome", type=Path, help="Build a private FASTA index shared by all shards")
        return prepare(p.parse_args(argv))
    p.add_argument("--genome", required=True, type=Path)
    p.add_argument("--threads", type=int, default=16)
    p.add_argument("--mapq", type=int, default=30)
    p.add_argument("--stringtie-opts", default="-c 2")
    p.add_argument("--stringtie-bin", type=Path, help="Explicit isolated StringTie 2.2.2 executable; otherwise use PATH")
    p.add_argument("--save-intermediate", action="store_true")
    p.add_argument("--temp-dir", type=Path, help="Scratch parent directory")
    args = p.parse_args(argv)
    if args.threads < 1 or getattr(args, "jobs", 1) < 1 or not 0 <= args.mapq <= 255:
        p.error("threads/jobs must be positive and MAPQ must be between 0 and 255")
    stage(args)


if __name__ == "__main__":
    main()
