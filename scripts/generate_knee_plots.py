#!/usr/bin/env python3
import argparse
from contextlib import ExitStack
import csv
import gzip
import io
import stat
import zipfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

if __name__ in ("__main__", "__mp_main__") and not __package__:
    import flora_io
else:
    from scripts import flora_io


_RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq):
    return seq.strip().translate(_RC)[::-1]


def _whitelist_member(archive):
    entries = archive.infolist()
    if len(entries) != 1:
        raise ValueError("Expected one file inside the whitelist ZIP")
    member = entries[0]
    # Validate the original name. ZipInfo can truncate a name at a NUL.
    name = member.orig_filename
    parts = name.split("/")
    if (name != member.filename or name.startswith("/") or ":" in name
            or parts[-1] in ("", ".")):
        raise ValueError("Expected a relative whitelist file in ZIP")
    for part in parts:
        if part not in ("", "."):  # Accept ./ and nested directory prefixes.
            flora_io.filename(part)

    # Some ZIP producers only set permission bits. Reject explicit Unix
    # links, devices and other special entries, and the DOS directory bit.
    unix_type = stat.S_IFMT(member.external_attr >> 16) if member.create_system == 3 else 0
    if member.external_attr & 0x10 or unix_type not in (0, stat.S_IFREG):
        raise ValueError("Expected a regular whitelist file in ZIP")
    return member


def read_whitelist(path, reverse_complement=True):
    path = flora_io.local_path(path)
    with ExitStack() as stack:
        stream = stack.enter_context(flora_io.open_input(path))
        if path.suffix == ".zip":
            archive = stack.enter_context(zipfile.ZipFile(stream))
            # Read by validated ZipInfo, never extract by member name.
            stream = stack.enter_context(archive.open(_whitelist_member(archive)))
        elif path.suffix == ".gz":
            stream = stack.enter_context(gzip.GzipFile(fileobj=stream, mode="rb"))
        lines = stack.enter_context(io.TextIOWrapper(stream, encoding="utf-8"))
        return {revcomp(value) if reverse_complement else value
                for value in map(str.strip, lines) if value}


def read_counts(path):
    counts = {}
    with flora_io.open_input(path, "r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            barcode = (row.get("barcode") or "").strip()
            if not barcode:
                continue
            counts[barcode] = int(row.get("count") or 0)
    return counts


def threshold(counts, exp_cells):
    if not counts:
        return 0.0
    top = np.sort(np.array(list(counts), dtype=float))[::-1][: max(int(exp_cells), 1)]
    return float(np.quantile(top, 0.95) / 20.0)


def knee_plot(counts, threshold_value, out_fn):
    sorted_counts = sorted(counts, reverse=True)
    plt.figure(figsize=(8, 8))
    plt.title("Barcode rank plot (from high-quality putative BC)")
    plt.loglog(sorted_counts, marker="o", linestyle="", alpha=1, markersize=6)
    plt.xlabel("Barcodes")
    plt.ylabel("Read counts")
    plt.axhline(y=threshold_value, color="r", linestyle="--", label="cell calling threshold")
    plt.legend()
    plt.savefig(flora_io.output_path(out_fn))
    plt.close()


def plot_one(counts_path, whitelist_path, out_path, exp_cells, reverse_complement):
    counts = read_counts(counts_path)
    whitelist = read_whitelist(whitelist_path, reverse_complement=reverse_complement)
    filtered_counts = [count for barcode, count in counts.items() if barcode in whitelist]
    t = threshold(filtered_counts, exp_cells)
    knee_plot(filtered_counts, t, out_path)


def parse_args():
    parser = argparse.ArgumentParser(
        description="Generate Flora barcode knee plots with the validated cell-calling threshold logic."
    )
    parser.add_argument("--counts-3p", required=True)
    parser.add_argument("--counts-5p", required=True)
    parser.add_argument("--full-whitelist-3p", required=True)
    parser.add_argument("--full-whitelist-5p", required=True)
    parser.add_argument("--out-3p", required=True)
    parser.add_argument("--out-5p", required=True)
    parser.add_argument("--exp-cells", type=int, default=5000)
    parser.add_argument("--no-revcomp-whitelist", action="store_true")
    return parser.parse_args()


def main():
    args = parse_args()
    reverse_complement = not args.no_revcomp_whitelist
    plot_one(args.counts_3p, args.full_whitelist_3p, args.out_3p, args.exp_cells, reverse_complement)
    plot_one(args.counts_5p, args.full_whitelist_5p, args.out_5p, args.exp_cells, reverse_complement)


if __name__ == "__main__":
    main()
