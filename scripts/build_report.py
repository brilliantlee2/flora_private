#!/usr/bin/env python3
import argparse
import base64
import csv
import hashlib
import heapq
import html
import io
import json
import math
import os
import re
import sqlite3
import sys
import tempfile
from collections import Counter, defaultdict
from decimal import Decimal, InvalidOperation
from html.parser import HTMLParser
from importlib.machinery import PathFinder
from importlib.util import module_from_spec
from pathlib import Path

import pandas as pd


BARCODE_RANK_MAX_POINTS = 20000
BEAD_CHUNK_ROWS = 1_000_000
MEAN_READS_PER_CELL_METRIC = "Reads per cell (mean)"
BARNYARD_ASSIGNMENTS = (
    "human_singlet",
    "mouse_singlet",
    "mixed",
    "unclassified",
)
BARNYARD_REQUIRED_COLUMNS = (
    "cell_id",
    "assignment",
    "umi_human",
    "umi_mouse",
    "umi_total",
)
BARNYARD_MAX_POINTS = 100_000
BARNYARD_MAX_POINTS_PER_CLASS = 25_000
BARNYARD_CHUNK_ROWS = 100_000
JS_MAX_SAFE_INTEGER = 9_007_199_254_740_991
_RUNTIME_INTEGER_DIGIT_LIMIT = sys.get_int_max_str_digits()
BARNYARD_MAX_INTEGER_DIGITS = min(
    _RUNTIME_INTEGER_DIGIT_LIMIT or sys.int_info.default_max_str_digits,
    sys.int_info.default_max_str_digits,
)
BARNYARD_SUMMARY_METRICS = (
    ("total_cells", "Cells after ambient filter", "count"),
    ("human_singlet_cells", "Human singlets", "count"),
    ("mouse_singlet_cells", "Mouse singlets", "count"),
    ("mixed_cells", "Mixed cells", "count"),
    ("unclassified_cells", "Unclassified cells", "count"),
    (
        "cross_species_doublet_rate_among_classified",
        "Cross-species doublet rate",
        "rate",
    ),
)
BARNYARD_FILTER_METRICS = (
    ("cells_before_ambient_filter", "Cells before filter", "count"),
    ("cells_removed_by_ambient_filter", "Cells removed", "count"),
)
BARNYARD_PURITY_METRICS = (
    ("human_mean_purity", "Human singlets", "rate"),
    ("mouse_mean_purity", "Mouse singlets", "rate"),
    ("overall_purity", "Overall purity", "rate"),
)
BARNYARD_CROSS_SPECIES_METRICS = (
    ("human_singlet_mouse_fraction_median", "Mouse in human (median)", "rate"),
    ("human_singlet_mouse_fraction_p95", "Mouse in human (P95)", "rate"),
    ("mouse_singlet_human_fraction_median", "Human in mouse (median)", "rate"),
    ("mouse_singlet_human_fraction_p95", "Human in mouse (P95)", "rate"),
)
SCRIPT_DIR = Path(__file__).resolve().parent
REPORT_TEMPLATE_PATH = SCRIPT_DIR / "report_template.html"
PLOTLY_JS_PATH = SCRIPT_DIR / "plotly-2.26.0.min.js"
PARAMETER_DISPLAY_ORDER = [
    "sample_id",
    "fastq",
    "full_length_fastq",
    "tso_seq",
    "rtp_seq",
    "ref_dir",
    "out_dir",
    "threads",
    "cluster_threads",
    "exp_cells",
]


def load_metrics_summary():
    # Source and standalone .pyc releases are siblings, even with PYTHONSAFEPATH.
    spec = PathFinder.find_spec("metrics_summary", [str(SCRIPT_DIR)])
    if spec is None:
        raise ImportError(f"Missing metrics_summary in {SCRIPT_DIR}")
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


metrics_summary = load_metrics_summary()


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--output-html", required=True)
    parser.add_argument("--report-metrics-tsv", required=True)
    parser.add_argument("--rna-qc-metrics-tsv", required=True)
    parser.add_argument("--saturation-tsv", required=True)
    parser.add_argument("--read-qc-json", required=True)
    parser.add_argument("--parameters-tsv", required=True)
    parser.add_argument("--per-cell-qc-tsv", required=True)
    parser.add_argument("--rna-cluster-tsv", required=True)
    parser.add_argument("--barcode-counts-3p-tsv", default=None)
    parser.add_argument("--barcode-counts-5p-tsv", default=None)
    parser.add_argument("--whitelist-3p", default=None)
    parser.add_argument("--whitelist-5p", default=None)
    parser.add_argument("--read-assigned-cell", default=None)
    parser.add_argument("--barcode-to-cell", default=None)
    # Older workflow scripts pass this option. Only the upstream QC stage needs the file.
    parser.add_argument("--barcode-validity-tsv", help=argparse.SUPPRESS)
    parser.add_argument("--glycine-stats", default=None)
    parser.add_argument("--skip-glycine", action="store_true")
    parser.add_argument("--knee-plot-3p", default=None)
    parser.add_argument("--knee-plot-5p", default=None)
    parser.add_argument("--saturation-png", default=None)
    parser.add_argument("--rna-violin-png", default=None)
    parser.add_argument("--barnyard-summary-tsv", default=None)
    parser.add_argument("--barnyard-per-cell-tsv", default=None)
    return parser.parse_args()


def read_tsv(path, required=True):
    if not path or not Path(path).exists():
        if required:
            raise FileNotFoundError(path)
        return pd.DataFrame()
    return pd.read_csv(path, sep="\t").fillna("")


def value_to_float(value):
    if value is None:
        return None
    text = str(value).strip().replace(",", "")
    if text == "":
        return None
    if text.endswith("%"):
        text = text[:-1]
    try:
        return float(text)
    except ValueError:
        return None


def metric(report_df, qc_df, name, section=None):
    if not report_df.empty and {"Metric", "Value"}.issubset(report_df.columns):
        sub = report_df[report_df["Metric"].astype(str) == name]
        if section is not None and "Section" in sub.columns:
            sub = sub[sub["Section"].astype(str) == section]
        if not sub.empty:
            return value_to_float(sub.iloc[0]["Value"])
    if not qc_df.empty and {"Metric", "Value"}.issubset(qc_df.columns):
        sub = qc_df[qc_df["Metric"].astype(str) == name]
        if not sub.empty:
            return value_to_float(sub.iloc[0]["Value"])
    return None


def metric_text(report_df, qc_df, name, section=None):
    if not report_df.empty and {"Metric", "Formatted_value"}.issubset(report_df.columns):
        sub = report_df[report_df["Metric"].astype(str) == name]
        if section is not None and "Section" in sub.columns:
            sub = sub[sub["Section"].astype(str) == section]
        if not sub.empty and str(sub.iloc[0]["Formatted_value"]).strip():
            return str(sub.iloc[0]["Formatted_value"])
    value = metric(report_df, qc_df, name, section)
    return format_number(value)


def format_number(value, digits=2):
    value = value_to_float(value)
    if value is None or not math.isfinite(value):
        return "NA"
    if float(value).is_integer():
        return f"{int(value):,}"
    return f"{value:,.{digits}f}"


def format_integer(value):
    value = value_to_float(value)
    if value is None or not math.isfinite(value):
        return "NA"
    return f"{int(round(value)):,}"


def format_percent(value, digits=2):
    value = value_to_float(value)
    if value is None or not math.isfinite(value):
        return "NA"
    return f"{value * 100:.{digits}f}%"


def compact_number(value):
    value = value_to_float(value)
    if value is None or not math.isfinite(value):
        return "NA"
    abs_value = abs(value)
    if abs_value >= 1_000_000:
        return f"{value / 1_000_000:.2f}M"
    if abs_value >= 1_000:
        return f"{value / 1_000:.1f}K"
    if float(value).is_integer():
        return str(int(value))
    return f"{value:.2f}"


def read_parameters(path):
    df = read_tsv(path, required=False)
    if df.empty or not {"Parameter", "Value"}.issubset(df.columns):
        return {}
    return {
        str(row["Parameter"]): str(row["Value"])
        for _, row in df.iterrows()
        if str(row["Parameter"]).strip()
    }


def html_table(rows, headers=("Metric", "Value"), class_name="report-table"):
    header_html = "".join(f"<th>{html.escape(str(h))}</th>" for h in headers)
    body = []
    for row in rows:
        body.append(
            "<tr>"
            + "".join(f"<td>{html.escape(str(row.get(h, '')))}</td>" for h in headers)
            + "</tr>"
        )
    return f"<table class=\"{class_name}\"><thead><tr>{header_html}</tr></thead><tbody>{''.join(body)}</tbody></table>"


def load_report_template():
    text = REPORT_TEMPLATE_PATH.read_text(encoding="utf-8", errors="ignore")

    # The PBMC-derived template includes one malformed style/script splice and a
    # large "Relocated from body" CSS blob that breaks HTML parsing in some
    # browsers, causing a blank white report page.
    text = re.sub(
        r"""
        \s*/\*\s*Relocated\ from\ body\s*\*/.*?
        </script><script>"use\ strict";\s*
        </style>
        """,
        "\n    </style>\n",
        text,
        count=1,
        flags=re.S | re.X,
    )

    # The template shell should have a real <body>; some captured PBMC exports
    # omit it and rely on browser recovery, which is fragile once we inject our
    # own report body and scripts.
    head_end = text.find("</head>")
    if head_end != -1:
        body_after_head = re.search(r"<body\b", text[head_end:], flags=re.I)
        if body_after_head is None:
            text = text.replace("</head>", "</head>\n<body>", 1)

    required_markers = ["__SAMPLE__", "__REPORT_BODY__", "__PLOTLY_LOADER__"]
    missing = [marker for marker in required_markers if marker not in text]
    if missing:
        raise ValueError("report template is missing: " + ", ".join(missing))
    return text


def embedded_plotly_loader():
    if not PLOTLY_JS_PATH.is_file():
        raise FileNotFoundError(f"missing bundled Plotly runtime: {PLOTLY_JS_PATH}")
    return f"<script>{PLOTLY_JS_PATH.read_text(encoding='utf-8')}</script>"


def pbmc_metric_rows(rows):
    body = "".join(
        f"""
        <tr>
          <td>{html.escape(str(row.get("Metric", "")))}</td>
          <td class="metric-value">{html.escape(str(row.get("Value", "")))}</td>
        </tr>
        """
        for row in rows
    )
    return f'<div class="stats-table-container"><table class="stats-table"><tbody>{body}</tbody></table></div>'


def pbmc_metric_rows_3col(rows):
    body = "".join(
        f"""
        <tr>
          <td>{html.escape(str(row.get("Metric", "")))}</td>
          <td class="metric-value read-count-value">{html.escape(str(row.get("Read count", "")))}</td>
          <td class="metric-value percent-value">{html.escape(str(row.get("Percent", "")))}</td>
        </tr>
        """
        for row in rows
    )
    return (
        '<div class="stats-table-container"><table class="stats-table sequencing-table">'
        '<colgroup><col class="metric-column"><col class="read-count-column">'
        '<col class="percent-column"></colgroup>'
        '<thead><tr><th>Metric</th><th>Read count</th><th>% of raw</th></tr></thead>'
        f"<tbody>{body}</tbody></table></div>"
    )


def pbmc_summary_cards(card_rows):
    return "".join(
        f"""
        <div class="summary-card">
          <div class="summary-card-content">
            <div class="value">{html.escape(str(row.get("value", "NA")))}</div>
            <div class="label">{html.escape(str(row.get("label", "")))}</div>
          </div>
        </div>
        """
        for row in card_rows
    )


def summary_violin_cards(cards):
    blocks = []
    for card in cards:
        plot_id = str(card.get("plot_id", "")).strip()
        image_html = (
            f'<div id="{html.escape(plot_id)}" class="summary-violin-plot"></div>'
            if plot_id
            else f'<div class="empty-plot">{html.escape(card.get("title", "NA"))}</div>'
        )
        blocks.append(
            f"""
            <div class="summary-plot-col">
              <div class="violin-wrap">
                {image_html}
              </div>
            </div>
            """
        )
    return "".join(blocks)


def pbmc_title_block(title, help_id, help_html, sample_id=None):
    title_text = f"{title} : {sample_id}" if sample_id else title
    return f"""
        <div class="section-heading">
            <h2>{html.escape(title_text)}</h2>
            <button class="help-button" type="button" onclick="show('{html.escape(help_id)}')" aria-label="Show definitions for {html.escape(title)}" aria-controls="{html.escape(help_id)}" aria-expanded="false">?</button>
            <div id="{html.escape(help_id)}" class="help-panel">
                {help_html}
            </div>
        </div>
    """


def pbmc_section_bar(title, help_id, help_html, width_px=240):
    return f"""
        <div class="section-heading">
            <h2>{html.escape(title)}</h2>
            <button class="help-button" type="button" onclick="show('{html.escape(help_id)}')" aria-label="Show definitions for {html.escape(title)}" aria-controls="{html.escape(help_id)}" aria-expanded="false">?</button>
            <div id="{html.escape(help_id)}" class="help-panel">
                {help_html}
            </div>
        </div>
    """


def help_dl(items):
    parts = ['<dl class="help-list">']
    for title, desc in items:
        parts.append(f"<dt>{html.escape(title)}</dt>")
        parts.append(f"<dd>{html.escape(desc)}</dd>")
    parts.append("</dl>")
    return "".join(parts)


def barnyard_report_section(payload):
    if payload is None:
        return ""
    ambient = payload.get("ambientThreshold")
    cutoff = f"{ambient:,} UMIs" if ambient else "the ambient threshold"
    filter_help = (
        "Ambient filtering was disabled for this run."
        if ambient == 0 else
        f"A cell is removed only if its human and mouse counts are both below {cutoff}. "
        "Cells meeting the cutoff in either species are retained. This filter applies only to Barnyard QC."
    )
    singlet = payload.get("singletThreshold", "NA")
    dominance = singlet if singlet != "NA" else "the configured singlet threshold"
    help_items = [
        ("UMI axes", "Human UMI counts are on the x-axis and Mouse UMI counts on the y-axis. "
         "Each distinct combination of cell, gene and UMI counts once."),
        ("Class colors", "Human singlets are green, mouse singlets are blue, mixed cells are red, and unclassified cells are gray."),
        ("Ambient filtering", filter_help),
        ("Singlets", f"A cell is a singlet when one species’ UMI fraction reaches {dominance}. "
         "The denominator includes human, mouse and other UMIs in the cell."),
        ("Mixed cells", "Human and mouse UMIs are both present, and both fractions fall below the singlet threshold."),
        ("Unclassified cells", "Retained cells that meet neither the singlet nor the mixed-cell criteria."),
        ("Cross-species doublet rate", "Mixed cells divided by the sum of human singlets, mouse singlets and mixed cells. "
         "Unclassified cells are excluded. This rate cannot detect same-species doublets. "
         "If there are no classified cells, the rate is NA."),
    ]
    if payload.get("purityRows"):
        help_items.append((
            "Singlet purity",
            "For each species, divide its UMI count in its singlets by all UMIs in those singlets. "
            "Overall purity pools both groups, weighting each cell by its total UMI count. A zero denominator gives NA.",
        ))
    if payload.get("crossSpeciesRows"):
        help_items.append((
            "Cross-species UMI fractions",
            "Mouse in human is the mouse UMI fraction in each human singlet. Human in mouse reverses the species. "
            "The median and P95 (95th percentile) summarize these per-cell fractions. NA means the statistic is unavailable.",
        ))
    help_items.append((
        "Display sampling",
        f"Above {BARNYARD_MAX_POINTS:,} valid cells, display sampling retains up to "
        f"{BARNYARD_MAX_POINTS_PER_CLASS:,} cells per class. Legend counts and summary values use the full data.",
    ))
    help_html = help_dl(help_items)
    summary_table = pbmc_metric_rows(payload.get("summaryRows", []))
    panels = [
        f'<div class="table-panel"><h4 class="plot-title">{title}</h4>{pbmc_metric_rows(payload[key])}</div>'
        for key, title in (
            ("filterRows", "Filtering and classification"),
            ("purityRows", "Singlet purity"),
            ("crossSpeciesRows", "Cross-species UMI fractions"),
        )
        if payload.get(key)
    ]
    details = ""
    if panels:
        columns = {1: "one", 2: "two", 3: "three"}[len(panels)]
        details = f'<div class="report-grid {columns} barnyard-details" style="margin-top: 1rem">{"".join(panels)}</div>'
    if payload.get("displayed", 0):
        plot_content = """
          <div id="barnyard-umi" class="dynamic-plot-wide barnyard-plot"></div>
          <div class="dynamic-note" id="barnyard-sampling-note"></div>
        """
    else:
        plot_content = """
          <div class="barnyard-empty-state" role="status">
            No valid Barnyard cells were available for plotting.
          </div>
        """
    return f"""
    <section class="section-card report-section barnyard-section" data-library-content="gene-expression">
      {pbmc_section_bar("Barnyard QC", "barnyard-detail", help_html, width_px=220)}
      <div class="report-grid two barnyard-grid">
        <div class="table-panel barnyard-summary-table">{summary_table}</div>
        <div class="plot-panel barnyard-plot-panel">
          <h4 class="plot-title">Barnyard by UMI</h4>
          {plot_content}
        </div>
      </div>
      {details}
    </section>
    """


def build_sample_rows(params):
    rows = []
    for key in PARAMETER_DISPLAY_ORDER:
        if key in params and params[key] != "":
            rows.append({"Metric": key, "Value": params[key]})
    return rows


def parse_glycine_read_counts(path):
    if not path or not Path(path).exists():
        raise ValueError(f"Glycine statistics file does not exist: {path}")

    lines = Path(path).read_text(encoding="utf-8", errors="ignore").splitlines()
    try:
        summary_start = next(i for i, line in enumerate(lines) if line.strip() == "Summary")
        table_start = next(
            i
            for i in range(summary_start + 1, len(lines))
            if lines[i].strip().split("\t")[:2] == ["Type", "Read_count"]
        )
    except StopIteration as exc:
        raise ValueError(f"Missing Glycine Summary read-count table in {path}") from exc

    values = {}
    for line in lines[table_start + 1 :]:
        stripped = line.strip()
        if not stripped:
            break
        parts = stripped.split("\t")
        if len(parts) < 2:
            break
        try:
            count = int(parts[1].replace(",", ""))
        except ValueError as exc:
            raise ValueError(
                f"Invalid Glycine Summary read count for {parts[0]!r} in {path}"
            ) from exc
        values[parts[0].strip()] = count

    required = {"Total", "Length-filtered", "QC-filtered"}
    missing = required - set(values)
    if missing:
        raise ValueError(
            f"Glycine Summary is missing required rows in {path}: {', '.join(sorted(missing))}"
        )
    return values["Total"], values["Length-filtered"], values["QC-filtered"]


def parse_glycine_clean_reads(path):
    total, length_filtered, qc_filtered = parse_glycine_read_counts(path)
    return max(0, total - length_filtered - qc_filtered)


def build_read_summary(report_df, qc_df, skip_glycine, glycine_stats):
    ordered = [
        ("Full length", "Full length"),
        ("Barcode-valid", "Barcode-valid"),
        ("Cell-assigned", "Cell-assigned"),
        ("Gene assigned", "Gene assigned"),
        ("Transcript assigned", "Transcript assigned"),
    ]
    full_length = metric(report_df, qc_df, "Full length", "Read assignment summary")
    if full_length is None:
        full_length = metric(report_df, qc_df, "Full length reads")
    raw_reads = metric(report_df, qc_df, "Input reads")
    if skip_glycine:
        if raw_reads is None:
            raw_reads = full_length
        clean_reads = int(full_length) if full_length is not None else raw_reads
    else:
        glycine_total, length_filtered, qc_filtered = parse_glycine_read_counts(glycine_stats)
        if raw_reads is None:
            raw_reads = glycine_total
        clean_reads = max(0, int(raw_reads) - length_filtered - qc_filtered)

    if raw_reads is None:
        raw_reads = clean_reads or full_length

    rows = [{"Metric": "Raw reads", "Read count": format_number(raw_reads),
             "Percent": "100.00%" if raw_reads else "NA"}]
    if clean_reads is not None:
        clean_ratio = clean_reads / raw_reads if raw_reads else None
        rows.append({
            "Metric": "Clean reads",
            "Read count": format_number(clean_reads),
            "Percent": format_percent(clean_ratio),
        })
    denominator = raw_reads
    for label, metric_name in ordered:
        count = (full_length if metric_name == "Full length"
                 else metric(report_df, qc_df, metric_name, "Read assignment summary"))
        percent = count / denominator if count is not None and denominator else None
        rows.append(
            {
                "Metric": label,
                "Read count": format_number(count),
                "Percent": format_percent(percent),
            }
        )
    return rows, denominator


def load_whitelist(path):
    if not path or not Path(path).exists():
        return None
    return {
        line.strip().split(",")[0]
        for line in Path(path).read_text(encoding="utf-8", errors="ignore").splitlines()
        if line.strip()
    }


def count_data_rows(path):
    with open(path, "r", encoding="utf-8", errors="ignore") as handle:
        total = sum(1 for _ in handle)
    return max(0, total - 1)


def barcode_rank_payload(path, whitelist_path):
    if not path or not Path(path).exists():
        return None
    total = count_data_rows(path)
    if total <= BARCODE_RANK_MAX_POINTS:
        keep_ranks = set(range(1, total + 1))
    else:
        log_start = 0.0
        log_end = math.log(total)
        keep_ranks = {
            max(1, min(total, int(round(math.exp(log_start + (log_end - log_start) * i / (BARCODE_RANK_MAX_POINTS - 1))))))
            for i in range(BARCODE_RANK_MAX_POINTS)
        }
        keep_ranks.add(1)
        keep_ranks.add(total)

    whitelist = load_whitelist(whitelist_path)
    ranks = []
    counts = []
    is_true = []
    true_points = 0
    noise_points = 0
    with open(path, "r", encoding="utf-8", errors="ignore", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for rank, row in enumerate(reader, start=1):
            barcode = str(row.get("barcode", "")).strip()
            count = value_to_float(row.get("count", 0)) or 0.0
            called = whitelist is not None and barcode in whitelist
            if called:
                true_points += 1
            else:
                noise_points += 1
            if rank in keep_ranks:
                ranks.append(rank)
                counts.append(count)
                is_true.append(called)
    return {
        "rank": ranks,
        "count": counts,
        "is_true": is_true if whitelist is not None else None,
        "displayed_points": len(ranks),
        "original_points": total,
        "true_points": true_points if whitelist is not None else None,
        "noise_points": noise_points if whitelist is not None else None,
    }


def _barnyard_warning(message):
    print(f"WARNING: {message}", file=sys.stderr)


def _finite_nonnegative_integer(value):
    try:
        number = Decimal(str(value).strip())
    except (InvalidOperation, TypeError, ValueError):
        return None
    if not number.is_finite() or number < 0 or number != number.to_integral_value():
        return None
    integer_digits = 1 if number.is_zero() else number.adjusted() + 1
    if integer_digits > BARNYARD_MAX_INTEGER_DIGITS:
        return None
    return int(number)


def barnyard_metric_values(path, *, optional=False):
    path = Path(path) if path else None
    if path is None or not path.is_file():
        if optional:
            return {}
        _barnyard_warning(f"Barnyard summary TSV is missing: {path}")
        return None
    try:
        frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    except (OSError, UnicodeError, pd.errors.ParserError, ValueError) as exc:
        _barnyard_warning(f"cannot read Barnyard summary TSV {path}: {exc}")
        return None
    if not {"metric", "value"}.issubset(frame.columns):
        _barnyard_warning(f"Barnyard summary TSV {path} must contain metric and value columns")
        return None

    duplicates = frame["metric"].duplicated(keep=False)
    required = {name for name, _, _ in BARNYARD_SUMMARY_METRICS}
    duplicate_names = required.intersection(frame.loc[duplicates, "metric"])
    if duplicate_names and not optional:
        _barnyard_warning(
            "Barnyard summary contains duplicate selected metric(s): "
            + ", ".join(sorted(duplicate_names))
        )
        return None
    # Never pick one of several conflicting values for an optional field.
    return dict(zip(frame.loc[~duplicates, "metric"], frame.loc[~duplicates, "value"]))


def barnyard_rate(raw_value):
    try:
        value = float(str(raw_value).strip())
    except (TypeError, ValueError):
        return "NA"
    return format_percent(value) if 0 <= value <= 1 else "NA"


def barnyard_rows(values, metrics, *, optional=False):
    invalid_count = 0
    rows = []
    for name, label, value_type in metrics:
        if optional and name not in values:
            continue
        raw_value = values.get(name)
        if value_type == "count":
            value = _finite_nonnegative_integer(raw_value)
            formatted = f"{value:,}" if value is not None else "NA"
        else:
            formatted = barnyard_rate(raw_value)
        # A blank rate is the expected output when there are no classified cells.
        undefined_rate = (
            name == "cross_species_doublet_rate_among_classified"
            and raw_value == ""
            and all(
                _finite_nonnegative_integer(values.get(key)) == 0
                for key in ("human_singlet_cells", "mouse_singlet_cells", "mixed_cells")
            )
        )
        if formatted == "NA" and not optional and not undefined_rate:
            invalid_count += 1
        rows.append({"Metric": label, "Value": formatted})

    if invalid_count:
        _barnyard_warning(f"{invalid_count} invalid Barnyard summary values displayed as NA")
    return rows


def barnyard_summary_rows(path):
    values = barnyard_metric_values(path)
    return None if values is None else barnyard_rows(values, BARNYARD_SUMMARY_METRICS)


def barnyard_details(summary_path, summary, singlet_threshold):
    directory = Path(summary_path).parent
    filters = barnyard_metric_values(directory / "barnyard_filter_summary.tsv", optional=True) or {}
    purity = barnyard_metric_values(directory / "barnyard_overall_purity.tsv", optional=True) or {}
    filter_rows = barnyard_rows(filters, BARNYARD_FILTER_METRICS, optional=True)
    ambient = _finite_nonnegative_integer(filters.get("ambient_umi_threshold_each_species"))
    if filters.get("ambient_filter_enabled", "").strip().lower() in ("false", "0"):
        ambient = 0
    if ambient is not None:
        filter_rows.append({
            "Metric": "UMI cutoff per species",
            "Value": f"{ambient:,} UMIs" if ambient else "Disabled",
        })
    singlet = barnyard_rate(singlet_threshold)
    if singlet != "NA":
        filter_rows.append({"Metric": "Singlet threshold", "Value": singlet})
    return {
        "ambientThreshold": ambient,
        "singletThreshold": singlet,
        "filterRows": filter_rows,
        "purityRows": barnyard_rows(purity, BARNYARD_PURITY_METRICS, optional=True),
        "crossSpeciesRows": barnyard_rows(summary, BARNYARD_CROSS_SPECIES_METRICS, optional=True),
    }


class BarnyardPointSampler:
    def __init__(self):
        self._points = []
        self._heaps = {assignment: [] for assignment in BARNYARD_ASSIGNMENTS}
        self.class_counts = {assignment: 0 for assignment in BARNYARD_ASSIGNMENTS}
        self.sampled = False
        self.max_retained_count = 0

    @staticmethod
    def _priority(cell_id):
        digest = hashlib.blake2b(cell_id.encode("utf-8"), digest_size=16).digest()
        return int.from_bytes(digest, "big")

    @property
    def retained_count(self):
        if self.sampled:
            return sum(len(heap) for heap in self._heaps.values())
        return len(self._points)

    @property
    def heap_sizes_by_class(self):
        return {assignment: len(heap) for assignment, heap in self._heaps.items()}

    def _heap_add(self, point):
        cell_id, assignment, _, _, _ = point
        priority = self._priority(cell_id)
        heap = self._heaps[assignment]
        entry = (-priority, point)
        if len(heap) < BARNYARD_MAX_POINTS_PER_CLASS:
            heapq.heappush(heap, entry)
        elif priority < -heap[0][0]:
            heapq.heapreplace(heap, entry)

    def add(self, point):
        assignment = point[1]
        self.class_counts[assignment] += 1
        if not self.sampled and len(self._points) < BARNYARD_MAX_POINTS:
            self._points.append(point)
        else:
            if not self.sampled:
                self.sampled = True
                for retained_point in self._points:
                    self._heap_add(retained_point)
                self._points = []
            self._heap_add(point)
        self.max_retained_count = max(self.max_retained_count, self.retained_count)

    def finish(self):
        grouped = {assignment: [] for assignment in BARNYARD_ASSIGNMENTS}
        if self.sampled:
            for assignment, heap in self._heaps.items():
                grouped[assignment] = [
                    entry[1]
                    for entry in sorted(heap, key=lambda entry: (-entry[0], entry[1][0]))
                ]
        else:
            for point in self._points:
                grouped[point[1]].append(point)

        traces = {}
        for assignment in BARNYARD_ASSIGNMENTS:
            points = grouped[assignment]
            traces[assignment] = {
                "cell_id": [point[0] for point in points],
                "umi_human": [point[2] for point in points],
                "umi_mouse": [point[3] for point in points],
                "umi_total": [point[4] for point in points],
            }
        return traces


def barnyard_payload(summary_path, per_cell_path, *, singlet_threshold=None):
    if not summary_path and not per_cell_path:
        return None
    if not summary_path or not per_cell_path:
        _barnyard_warning("both Barnyard summary and per-cell TSVs are required")
        return None

    summary = barnyard_metric_values(summary_path)
    if summary is None:
        return None

    per_cell_path = Path(per_cell_path)
    if not per_cell_path.is_file():
        _barnyard_warning(f"Barnyard per-cell TSV is missing: {per_cell_path}")
        return None

    database_fd = None
    database_path = None
    connection = None
    sampler = BarnyardPointSampler()
    duplicate_count = 0
    unknown_assignment_count = 0
    invalid_row_count = 0
    try:
        database_fd, database_path = tempfile.mkstemp(
            prefix="flora-barnyard-seen-", suffix=".sqlite3"
        )
        os.close(database_fd)
        database_fd = None
        connection = sqlite3.connect(database_path)
        connection.execute("PRAGMA journal_mode=OFF")
        connection.execute("PRAGMA synchronous=OFF")
        connection.execute("CREATE TABLE seen (cell_id TEXT PRIMARY KEY)")

        chunks = pd.read_csv(
            per_cell_path,
            sep="\t",
            dtype=str,
            keep_default_na=False,
            usecols=list(BARNYARD_REQUIRED_COLUMNS),
            chunksize=BARNYARD_CHUNK_ROWS,
        )
        for chunk in chunks:
            for raw_point in chunk.itertuples(index=False, name=None):
                row = dict(zip(chunk.columns, raw_point))
                cell_id = str(row["cell_id"]).strip()
                assignment = str(row["assignment"]).strip()
                if not cell_id:
                    invalid_row_count += 1
                    continue
                if assignment not in BARNYARD_ASSIGNMENTS:
                    unknown_assignment_count += 1
                    continue
                umi_values = [
                    _finite_nonnegative_integer(row[column])
                    for column in ("umi_human", "umi_mouse", "umi_total")
                ]
                if any(
                    value is None or value > JS_MAX_SAFE_INTEGER
                    for value in umi_values
                ):
                    invalid_row_count += 1
                    continue

                try:
                    connection.execute("INSERT INTO seen(cell_id) VALUES (?)", (cell_id,))
                except sqlite3.IntegrityError:
                    duplicate_count += 1
                    continue
                sampler.add((cell_id, assignment, *umi_values))
        connection.commit()
    except (OSError, UnicodeError, ValueError, KeyError, sqlite3.Error, pd.errors.ParserError) as exc:
        _barnyard_warning(f"cannot build Barnyard per-cell payload from {per_cell_path}: {exc}")
        return None
    finally:
        if connection is not None:
            connection.close()
        if database_fd is not None:
            os.close(database_fd)
        if database_path is not None:
            try:
                os.unlink(database_path)
            except FileNotFoundError:
                pass

    if duplicate_count:
        _barnyard_warning(f"skipped {duplicate_count} duplicate cell IDs")
    if unknown_assignment_count:
        _barnyard_warning(f"skipped {unknown_assignment_count} unknown assignments")
    if invalid_row_count:
        _barnyard_warning(f"skipped {invalid_row_count} invalid per-cell rows")

    return {
        "summaryRows": barnyard_rows(summary, BARNYARD_SUMMARY_METRICS),
        **barnyard_details(summary_path, summary, singlet_threshold),
        "traces": sampler.finish(),
        "classCounts": sampler.class_counts,
        "totalValid": sum(sampler.class_counts.values()),
        "displayed": sampler.retained_count,
        "sampled": sampler.sampled,
    }


def beads_per_droplet_payload(path, barcode_to_cell_path=None):
    if barcode_to_cell_path and Path(barcode_to_cell_path).exists():
        hist = Counter()
        n_cells = 0
        for chunk in pd.read_csv(
            barcode_to_cell_path,
            chunksize=BEAD_CHUNK_ROWS,
            usecols=["cell", "barcode"],
            dtype=str,
            keep_default_na=False,
        ):
            for cell, barcode_text in zip(chunk["cell"], chunk["barcode"]):
                if not cell.strip():
                    continue
                barcodes = {value.strip() for value in barcode_text.split(";") if value.strip()}
                hist[len(barcodes)] += 1
                n_cells += 1
        xs = sorted(hist)
        return {"x": xs, "y": [hist[x] for x in xs], "n_cells": n_cells}
    if not path or not Path(path).exists():
        return {"x": [], "y": [], "n_cells": 0}
    cell_barcodes = defaultdict(set)
    usecols = None
    header = pd.read_csv(path, nrows=0)
    candidates = [c for c in ["cell_id", "BC5n", "BC3n"] if c in header.columns]
    if {"cell_id", "BC5n", "BC3n"}.issubset(candidates):
        usecols = candidates
    for chunk in pd.read_csv(path, chunksize=BEAD_CHUNK_ROWS, usecols=usecols):
        if not {"cell_id", "BC5n", "BC3n"}.issubset(chunk.columns):
            return {"x": [], "y": [], "n_cells": 0}
        for cell_id, bc5, bc3 in zip(chunk["cell_id"], chunk["BC5n"], chunk["BC3n"]):
            cell = str(cell_id).strip()
            if not cell:
                continue
            for barcode in (bc5, bc3):
                bc = str(barcode).strip()
                if bc and bc.lower() != "nan":
                    cell_barcodes[cell].add(bc)
    hist = Counter(len(v) for v in cell_barcodes.values())
    xs = sorted(hist)
    return {"x": xs, "y": [hist[x] for x in xs], "n_cells": len(cell_barcodes)}


def saturation_payload(df, mean_reads_per_cell):
    if df.empty or "fraction" not in df or mean_reads_per_cell is None:
        return {}
    if not 0 < mean_reads_per_cell <= JS_MAX_SAFE_INTEGER:
        return {}
    try:
        fractions = [Decimal(str(value)) for value in df["fraction"]]
    except InvalidOperation:
        return {}
    if any(not fraction.is_finite() or not 0 <= fraction <= 1 for fraction in fractions):
        return {}

    full_depth = Decimal(str(mean_reads_per_cell))
    depths = [float(fraction * full_depth) for fraction in fractions]
    payload = {col: df[col].tolist() for col in df.columns}
    # TSV missing values are empty strings. Keep gaps explicit so JavaScript
    # cannot turn them into a measured zero when scaling to percent.
    for key in ("genes_per_cell", "umis_per_cell", "saturation"):
        if key in payload:
            values = map(metrics_summary.parse_number, payload[key])
            upper = 1 if key == "saturation" else JS_MAX_SAFE_INTEGER
            payload[key] = [v if v is not None and 0 <= v <= upper else None for v in values]
    payload["mean_reads_per_cell"] = depths
    payload["mean_reads_per_cell_labels"] = [format_integer(depth) for depth in depths]
    return payload


def rna_cluster_payload(path):
    required_columns = [
        "cell",
        "UMAP_1",
        "UMAP_2",
        "leiden",
        "total_counts",
        "status",
    ]
    frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if frame.columns.tolist() != required_columns:
        raise ValueError(
            "RNA cluster TSV must contain exactly: " + ", ".join(required_columns)
        )

    rows = []
    seen_cells = set()
    for row in frame.itertuples(index=False, name=None):
        cell, umap_1, umap_2, leiden, total_counts, status = row
        if not cell or cell in seen_cells:
            raise ValueError("RNA cluster TSV contains a blank or duplicate cell")
        seen_cells.add(cell)
        coordinates = [float(umap_1), float(umap_2)]
        if not all(math.isfinite(value) for value in coordinates):
            raise ValueError("RNA cluster TSV contains a non-finite UMAP coordinate")
        count = int(total_counts)
        if count < 0:
            raise ValueError("RNA cluster TSV contains a negative total_counts value")
        rows.append(
            {
                "cell": cell,
                "UMAP_1": coordinates[0],
                "UMAP_2": coordinates[1],
                "leiden": leiden,
                "total_counts": count,
                "status": status,
            }
        )
    return rows


def script_safe_json(value):
    return (
        json.dumps(value, ensure_ascii=False)
        .replace("&", "\\u0026")
        .replace("<", "\\u003c")
        .replace(">", "\\u003e")
        .replace("\u2028", "\\u2028")
        .replace("\u2029", "\\u2029")
    )


def safe_read_json(path):
    if not path or not Path(path).exists():
        return {}
    return json.loads(Path(path).read_text(encoding="utf-8"))


def fraction_in_cells(qc_df):
    # The Rust export stores a formatted percentage. Older exports use a ratio.
    if {"Metric", "Value"}.issubset(qc_df.columns):
        values = qc_df.loc[qc_df["Metric"] == "Fraction reads in cells", "Value"]
        if not values.empty:
            raw = values.iloc[0]
            value = value_to_float(raw)
            if value is not None:
                return format_percent(value / 100 if str(raw).strip().endswith("%") else value)
    return "NA"


def summary_rows(report_df, qc_df, per_cell):
    items = [
        ("Estimated cells", "Estimated cells"),
        ("Input reads", "Input reads"),
        (MEAN_READS_PER_CELL_METRIC, MEAN_READS_PER_CELL_METRIC),
        ("Mean cell-associated reads per cell", "Mean cell-associated reads per cell"),
        ("Mean UMI counts per cell", "Mean UMI counts per cell"),
        ("UMIs per cell (median)", "UMIs per cell (median)"),
        ("Mean genes per cell", "Mean Genes per cell"),
        ("Genes per cell (median)", "Genes per cell (median)"),
        ("Unique genes", "Unique genes"),
        ("Unique isoforms", "Unique isoforms"),
    ]
    rows = [
        {"Metric": label, "Value": format_number(metric(report_df, qc_df, name))}
        for label, name in items
    ]
    rows.append({"Metric": "Fraction reads in cells", "Value": fraction_in_cells(qc_df)})
    if per_cell.get("mitoMedian") is not None:
        rows.append({"Metric": "Median mitochondrial reads", "Value": format_percent(per_cell["mitoMedian"] / 100)})
    return rows


def mapping_summary(report_df, qc_df):
    # Legacy exports may have both counts only in the report TSV. Never
    # combine one count from each source if the RNA QC pair is incomplete.
    counts = metrics_summary.metric_values(qc_df.to_dict("records"))
    if "Mapped" not in counts and "Unmapped" not in counts:
        counts = metrics_summary.metric_values(report_df.to_dict("records"))
    mapped, unmapped = counts.get("Mapped"), counts.get("Unmapped")
    total, mapping_rate, unmapped_rate = metrics_summary.mapping_rates(mapped, unmapped)
    mapped_percent = format_percent(mapping_rate)
    unmapped_percent = format_percent(unmapped_rate)
    rows = [
        {"Metric": "Mapping rate", "Value": mapped_percent},
        {"Metric": "Unmapped rate", "Value": unmapped_percent},
        {"Metric": "Unique genes", "Value": metric_text(report_df, qc_df, "Unique genes")},
        {"Metric": "Unique isoforms", "Value": metric_text(report_df, qc_df, "Unique isoforms")},
    ]
    mapped_help = (
        "Percentage of reads submitted for genome alignment that mapped to the reference. "
        "Calculated as Mapped / (Mapped + Unmapped), where Mapped counts primary alignments only. "
        "Both rates exclude secondary and supplementary alignments."
    )
    unmapped_help = (
        "Percentage of reads submitted for genome alignment that did not map to the reference. "
        "Calculated as Unmapped / (Mapped + Unmapped). Both rates exclude reads filtered out before alignment."
    )
    if total:
        mapped_help += f" For this sample, {format_integer(mapped)} ÷ {format_integer(total)} = {mapped_percent}."
        unmapped_help += f" For this sample, {format_integer(unmapped)} ÷ {format_integer(total)} = {unmapped_percent}."
    elif total == 0:
        mapped_help += " Both rates are NA because Mapped + Unmapped is zero."
    else:
        mapped_help += " Both rates are NA because valid alignment counts are unavailable."
    return rows, mapped_help, unmapped_help


def per_cell_payload(path):
    df = read_tsv(path, required=False)
    payload = {"total": len(df), "reads": [], "umis": [], "genes": [], "mito_percent": []}
    if df.empty:
        return payload
    if "mito_percent" in df:
        mito = pd.to_numeric(df["mito_percent"], errors="coerce")
        mito = mito[mito.map(math.isfinite)]
        if not mito.empty:
            payload["mitoMedian"] = float(mito.median())
    if len(df) > 20000:
        df = df.sample(n=20000, random_state=1)
    for col in ["reads", "umis", "genes", "mito_percent"]:
        if col in df:
            values = pd.to_numeric(df[col], errors="coerce")
            payload[col] = values[values.map(math.isfinite)].tolist()
    return payload


def metric_strip(items):
    pairs = "".join(
        f"<div><dt>{html.escape(label)}</dt><dd>{html.escape(value)}</dd></div>"
        for label, value in items
    )
    return f'<dl class="metric-strip">{pairs}</dl>' if pairs else ""


def valid_yield_curve(curve):
    # Older summaries subtracted longer reads and could repeat a cutoff.
    if not isinstance(curve, dict):
        return False
    xs, ys = curve.get("x_kb", []), curve.get("y_gb", [])
    if not isinstance(xs, list) or not isinstance(ys, list) or len(xs) != len(ys):
        return False
    if any(type(v) not in (int, float) or not math.isfinite(v) or v < 0
           for values in (xs, ys) for v in values):
        return False
    points = sorted(zip(xs, ys))
    return all(x1 < x2 and y1 >= y2 for (x1, y1), (x2, y2) in zip(points, points[1:]))


def read_qc_strip(data):
    quality, length, yields = metrics_summary.read_qc_sections(data)
    return metric_strip([
        ("Mean read quality", format_number(quality.get("mean"))),
        ("Median read quality", format_number(quality.get("median"))),
        ("Mean read length (bp)", format_number(length.get("mean"))),
        ("Median read length (bp)", format_number(length.get("median"))),
        ("N50 (bp)", format_integer(yields.get("n50_bp"))),
    ])


def saturation_label(saturation):
    pairs = []
    for depth, rate in zip(saturation.get("fraction", []), saturation.get("saturation", [])):
        fraction, value = value_to_float(depth), value_to_float(rate)
        if fraction is not None and value is not None and 0 <= value <= 1:
            pairs.append((fraction, value))
    if not pairs:
        return ""
    fraction, rate = max(pairs)
    label = ("Full-depth sequencing saturation" if fraction == 1 else
             f"Sequencing saturation at {fraction * 100:g}% depth")
    return f'<div class="depth-stat">{label} <strong>{format_percent(rate)}</strong></div>'


def violin_data_uri(values, color, title, ylabel):
    series = pd.to_numeric(pd.Series(values, dtype=float), errors="coerce")
    series = series[series.notna()]
    if series.empty:
        return ""
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception:
        return ""

    fig, ax = plt.subplots(figsize=(3.5, 5.6), dpi=150)
    violin = ax.violinplot(series.tolist(), showmeans=True, showmedians=True, showextrema=False, widths=0.75)
    for body in violin["bodies"]:
        body.set_facecolor(color)
        body.set_edgecolor(color)
        body.set_alpha(0.70)
    if "cmeans" in violin:
        violin["cmeans"].set_color("#333333")
        violin["cmeans"].set_linewidth(1.2)
    if "cmedians" in violin:
        violin["cmedians"].set_color("#111111")
        violin["cmedians"].set_linewidth(1.3)

    ax.set_title(title, fontsize=11, pad=10)
    ax.set_ylabel(ylabel, fontsize=10)
    ax.set_xticks([])
    ax.grid(axis="y", color="#d9d9d9", linewidth=0.8)
    ax.set_facecolor("white")
    for spine in ["top", "right", "bottom"]:
        ax.spines[spine].set_visible(False)
    ax.spines["left"].set_color("#888888")
    fig.patch.set_facecolor("white")
    fig.tight_layout()

    buffer = io.BytesIO()
    fig.savefig(buffer, format="png", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    encoded = base64.b64encode(buffer.getvalue()).decode("ascii")
    return f"data:image/png;base64,{encoded}"


class ReportTranslations(HTMLParser):
    """Collect translations for the static text actually used in this report."""

    def __init__(self):
        super().__init__()
        self.catalog = json.loads((SCRIPT_DIR / "report_zh.json").read_text(encoding="utf-8"))
        self.translations = {}
        self.patterns = []
        for source, target in self.catalog.items():
            # Only substitute formatted numbers, never sample names or identifiers.
            parts = re.split(r"\{\d+\}", source)
            if len(parts) > 1:
                pattern = r"([\d,]+(?:\.\d+)?%?)".join(map(re.escape, parts))
                self.patterns.append((re.compile(pattern), target))

    def translate(self, text):
        if text in self.catalog:
            return self.catalog[text]
        for pattern, target in self.patterns:
            match = pattern.fullmatch(text)
            if match:
                return target.format(*match.groups())
        return None

    def handle_data(self, data):
        if self.lasttag in ("style", "script") or not data.strip():
            return
        text = " ".join(data.split())
        if text in self.translations:
            return
        # Definitions combine reusable sentences with sample-specific values.
        parts = [self.translate(s) for s in re.split(r"(?<=\.) ", text)]
        if all(parts):
            self.translations[text] = "".join(parts)


def new_report_markup(sections, show_saturation=False):
    read_qc_plots = """
      <div class="report-grid three">
        <div class="plot-panel"><div id="read-qc-quality" class="dynamic-plot"></div></div>
        <div class="plot-panel"><div id="read-qc-length" class="dynamic-plot"></div></div>
        <div class="plot-panel"><div id="read-qc-yield" class="dynamic-plot"></div></div>
      </div>"""
    if sections.get("empty_read_qc"):
        read_qc_plots = '<p class="report-caption" role="status">No full-length reads were available for read QC.</p>'
    if sections.get("has_embedding", True):
        cluster_content = """
      <div class="report-grid two">
        <div class="plot-panel">
          <h4 class="plot-title">RNA Cluster Assignment</h4>
          <div id="rna-cluster-assignment" class="dynamic-plot-wide"></div>
        </div>
        <div class="plot-panel">
          <h4 class="plot-title">UMI Count</h4>
          <div id="rna-umi-counts" class="dynamic-plot-wide"></div>
        </div>
      </div>"""
        if sections.get("cluster_note"):
            cluster_content += f'<p class="report-caption">{sections["cluster_note"]}</p>'
    else:
        cluster_content = """
      <p role="status" class="report-caption"><strong>Clustering unavailable.</strong>
      The data did not support a fitted embedding. Cell-level QC summaries remain available above.</p>"""
    if show_saturation:
        saturation_content = sections.get("saturation_value", "") + """
      <p class="dynamic-note">Mean reads per cell is the Summary value at full
        depth scaled by each downsampling fraction. The curves use
        downsampled reads from the processed read table.</p>
      <div class="report-grid three">
        <div class="plot-panel"><div id="saturation-genes" class="dynamic-plot-lg"></div></div>
        <div class="plot-panel"><div id="saturation-umis" class="dynamic-plot-lg"></div></div>
        <div class="plot-panel"><div id="saturation-rate" class="dynamic-plot-lg"></div></div>
      </div>"""
    else:
        saturation_content = """
      <p class="dynamic-note">Saturation curves are unavailable. A valid Summary
        mean reads per cell and downsampling fractions are required.</p>"""
    return f"""
<style>
  #report-language {{
    display: inline-flex;
    align-items: center;
    align-self: center;
    justify-content: center;
    margin-left: auto;
    gap: 6px;
    min-height: 34px;
    padding: 5px 13px;
    border: 1px solid #cbd9e8;
    border-radius: 8px;
    color: #17568c;
    background: white;
    font-family: inherit;
    font-size: 14px;
    font-weight: 600;
    line-height: 1.5;
    cursor: pointer;
  }}
  #report-language:hover {{ background: #eff6ff; border-color: #76a9dc; }}
  #report-language:focus-visible {{ outline: 2px solid #2563eb; outline-offset: 2px; }}
  html[lang="zh-CN"] body {{ font-family: system-ui, "PingFang SC", "Microsoft YaHei", sans-serif; }}
  .report-section {{ margin-bottom: 1.5rem; }}
  .section-heading {{
    display: flex;
    align-items: center;
    flex-wrap: wrap;
    gap: 0.75rem;
    margin-bottom: 1.25rem;
  }}
  .section-heading h2 {{
    margin: 0;
    font-size: 1.35rem;
    font-weight: 650;
    color: var(--text-primary);
  }}
  .help-button {{
    display: inline-flex;
    align-items: center;
    justify-content: center;
    width: 28px;
    height: 28px;
    padding: 0;
    border: 0;
    border-radius: 50%;
    color: #fff;
    background: var(--gradient-bg);
    box-shadow: 0 2px 8px rgba(32, 85, 138, 0.25);
    font-weight: 700;
  }}
  .help-panel {{
    display: none;
    flex-basis: 100%;
    padding: 1rem 1.1rem;
    border: 1px solid var(--border-color);
    border-radius: 10px;
    background: var(--bg-surface-hover);
    color: var(--text-secondary);
  }}
  .help-list {{ margin: 0; }}
  .help-list dt {{
    margin-top: 0.7rem;
    color: var(--text-primary);
    font-weight: 650;
  }}
  .help-list dt:first-child {{ margin-top: 0; }}
  .help-list dd {{ margin: 0.15rem 0 0; }}
  .summary-cards {{ margin-bottom: 1.5rem; }}
  .report-grid {{
    display: grid;
    gap: 1rem;
    align-items: stretch;
  }}
  .report-grid.two {{ grid-template-columns: repeat(2, minmax(0, 1fr)); }}
  .report-grid.three {{ grid-template-columns: repeat(3, minmax(0, 1fr)); }}
  .summary-detail-grid {{
    display: grid;
    grid-template-columns: minmax(340px, 1fr) minmax(0, 1.75fr);
    gap: 1rem;
    align-items: stretch;
  }}
  .summary-violin-grid {{
    display: grid;
    grid-template-columns: repeat(2, minmax(0, 1fr));
    gap: 0.75rem;
  }}
  .plot-panel,
  .table-panel {{
    box-sizing: border-box;
    min-width: 0;
    max-width: 100%;
    padding: 1rem;
    border: 1px solid var(--border-color);
    border-radius: 10px;
    background: var(--bg-surface);
    box-shadow: var(--shadow-sm);
  }}
  .plot-panel {{ overflow: hidden; }}
  .plot-title {{
    margin: 0 0 0.75rem;
    padding: 0;
    border: 0;
    color: var(--text-primary);
    font-family: Inter, Arial, sans-serif;
    font-size: 1rem;
    font-weight: 600;
    text-align: center;
  }}
  .stats-table-container {{ width: 100%; overflow-x: auto; }}
  .stats-table {{
    width: 100%;
    border-collapse: collapse;
    table-layout: fixed;
  }}
  .stats-table th,
  .stats-table td {{
    padding: 0.75rem 0.65rem;
    text-align: left;
    vertical-align: middle;
  }}
  .stats-table thead tr,
  .stats-table tbody tr {{ border-bottom: 1px solid var(--border-color); }}
  .stats-table th {{
    color: var(--text-secondary);
    font-size: 0.75rem;
    text-transform: uppercase;
    letter-spacing: 0.04em;
  }}
  .stats-table tbody tr:last-child {{ border-bottom: 0; }}
  .stats-table .metric-value {{
    text-align: right;
    color: var(--primary-dark);
    font-weight: 650;
    white-space: nowrap;
  }}
  .stats-table td.metric-value {{ display: table-cell; }}
  .sequencing-table .metric-column {{ width: 50%; }}
  .sequencing-table .read-count-column {{ width: 30%; }}
  .sequencing-table .percent-column {{ width: 20%; }}
  .sequencing-table th:nth-child(2),
  .sequencing-table th:nth-child(3) {{ text-align: right; white-space: nowrap; }}
  .sequencing-table .read-count-value,
  .sequencing-table .percent-value {{ white-space: nowrap; }}
  .dynamic-note {{
    margin-top: 0.5rem;
    color: var(--text-muted);
    font-size: 0.8rem;
  }}
  .barnyard-summary-table .stats-table td,
  .barnyard-summary-table .stats-table th {{
    padding-top: 0.65rem;
    padding-bottom: 0.65rem;
  }}
  .barnyard-plot-panel {{ min-width: 0; }}
  .barnyard-empty-state {{
    min-height: 320px;
    display: flex;
    align-items: center;
    justify-content: center;
    padding: 1.5rem;
    color: var(--text-muted);
    text-align: center;
  }}
  .dynamic-plot,
  .dynamic-plot-wide,
  .dynamic-plot-lg {{
    box-sizing: border-box;
    width: 100%;
    max-width: 100%;
    min-width: 0;
    overflow: hidden;
  }}
  .dynamic-plot .plot-container,
  .dynamic-plot-wide .plot-container,
  .dynamic-plot-lg .plot-container,
  .dynamic-plot .svg-container,
  .dynamic-plot-wide .svg-container,
  .dynamic-plot-lg .svg-container {{ max-width: 100%; }}
  .dynamic-plot {{ height: 360px; }}
  .dynamic-plot-wide,
  .dynamic-plot-lg {{ height: 400px; }}
  .violin-wrap {{
    display: flex;
    align-items: center;
    justify-content: center;
    min-height: 265px;
    max-width: 100%;
    overflow: hidden;
  }}
  .violin-image {{
    display: block;
    width: 100%;
    max-width: 100%;
    height: 390px;
    object-fit: contain;
  }}
  .summary-violin-plot {{
    width: 100%;
    height: 265px;
    min-width: 0;
  }}
  .empty-plot {{ color: var(--text-muted); }}
  .report-caption {{
    color: #52657b; font-size: .87rem; line-height: 1.55; margin: .65rem 0 .9rem;
  }}
  .metric-strip {{
    display: grid; grid-auto-flow: column; grid-auto-columns: minmax(0,1fr);
    background: #f3f7fc; padding: 1rem .3rem; border-radius: .7rem;
    margin: 0 0 1rem; font-variant-numeric: tabular-nums;
  }}
  .metric-strip > div {{ padding: 0 1rem; border-right: 1px solid #d6e0ed; }}
  .metric-strip > div:last-child {{ border: 0; }}
  .metric-strip dt {{ color: #445c76; font-size: .83rem; line-height: 1.4; }}
  .metric-strip dd {{ color: #153d68; font-size: 1.32rem; font-weight: 650; margin-top: .2rem; }}
  .depth-stat {{ color: #334b64; font-size: 1rem; }}
  .depth-stat strong {{ color: #1358a2; margin-left: .45rem; font-size: 1.4rem; }}
  .violin-panel, .summary-plot-col {{ min-width: 0; }}
  .stats-table:not(.sequencing-table) {{ table-layout: auto; }}
  .report-section .stats-table {{ font-size: .91rem; line-height: 1.4; font-variant-numeric: tabular-nums; }}
  .report-section .stats-table .metric-value {{ font-size: .95rem; }}
  .report-section .sequencing-table {{ min-width: 0; }}
  .report-section .sequencing-table .metric-column {{ width: 44%; }}
  .report-section .sequencing-table .read-count-column {{ width: 32%; }}
  .report-section .sequencing-table .percent-column {{ width: 24%; }}
  .report-section .plot-panel:has(#read-qc-yield:empty) {{ display: none; }}
  .report-section .report-grid.three:has(#read-qc-yield:empty) {{ grid-template-columns: repeat(2, minmax(0,1fr)); }}
  /* Keep the report clear of the template's fixed navigation and menu button. */
  @media (min-width: 1201px) and (max-width: 1439px) {{
    body > .container {{ margin-left: 180px; }}
  }}
  @media (max-width: 1200px) {{
    .sample-info-container, .library-selector-container {{ padding-left: 3.5rem; }}
    .sample-info-container {{ flex-wrap: wrap; }}
  }}
  @media (max-width: 1000px) {{
    .metric-strip {{ grid-auto-flow: row; grid-template-columns: repeat(3,1fr); gap: 1rem 0; }}
    .metric-strip > div {{ border: none; }}
  }}
  @media (max-width: 620px) {{
    .sample-info-container .library-topbar-right {{ min-width: 0; max-width: 100%; flex-basis: auto; padding-right: 0; }}
    .metric-strip {{ grid-template-columns: repeat(2, minmax(0,1fr)); }}
    .metric-strip > div {{ padding: 0 .55rem; }}
    .report-section .stats-table td.metric-value {{ font-size: .8rem; }}
    .report-section .sequencing-table {{ min-width: 0; table-layout: auto; }}
    .report-section .sequencing-table th, .report-section .sequencing-table td {{ padding: .45rem .25rem !important; font-size: .73rem; }}
    .report-section .sequencing-table .metric-column {{ width: 39%; }}
    .report-section .sequencing-table .read-count-column {{ width: 37%; }}
    .report-section .sequencing-table .percent-column {{ width: 24%; }}
  }}
  @media (max-width: 900px) {{
    .report-section .report-grid.three:has(#read-qc-yield:empty),
    .report-grid.two,
    .report-grid.three,
    .summary-detail-grid,
    .summary-violin-grid {{ grid-template-columns: 1fr; }}
  }}
</style>
<button id="report-language" type="button" lang="zh-CN" title="切换到中文" aria-label="切换到中文">
  <svg width="16" height="16" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.7" aria-hidden="true">
    <circle cx="12" cy="12" r="10"/><ellipse cx="12" cy="12" rx="4.5" ry="10"/><path d="M2 12h20"/>
  </svg>
  <span>中文</span>
</button>
<div class="tab-content">
  <div class="tab-pane active" id="summary-tab">
    <section class="summary-section report-section" data-library-content="gene-expression">
      {sections["sample_title"]}
      <div class="summary-cards">{sections["summary_cards"]}</div>
    </section>

    <section class="section-card report-section" data-library-content="gene-expression">
      {sections["read_qc_bar"]}
      {sections.get("read_qc_values", "")}
      {read_qc_plots}
    </section>
  </div>

  <div class="tab-pane" id="cells-tab">
    <section class="section-card report-section" data-library-content="gene-expression">
      {sections["summary_bar"]}
      <div class="summary-detail-grid">
        <div class="table-panel">{sections["summary_rows"]}</div>
        <div class="violin-panel">
          <div class="summary-violin-grid">{sections["summary_violin_plots"]}</div>
          <p class="report-caption">{sections.get("sampling_note", "")}</p>
        </div>
      </div>
    </section>

    <section class="section-card report-section" data-library-content="gene-expression">
      {sections["beads_bar"]}
      <div class="report-grid two">
        <div class="plot-panel">
          <h4 class="plot-title">RNA Barcode Rank Plot</h4>
          <div id="barcode-rank" class="dynamic-plot"></div>
          <div class="dynamic-note" id="barcode-rank-note"></div>
        </div>
        <div class="plot-panel">
          <h4 class="plot-title">Bead Count Distribution</h4>
          <div id="beads-per-droplet" class="dynamic-plot"></div>
          <div class="dynamic-note" id="beads-note"></div>
        </div>
      </div>
    </section>

    {sections.get("barnyard_section", "")}

    <section class="section-card report-section" data-library-content="gene-expression">
      {sections["rna_cluster_bar"]}
      {cluster_content}
    </section>
  </div>

  <div class="tab-pane" id="library-tab">
    <section class="section-card report-section" data-library-content="gene-expression">
      {sections["sequencing_bar"]}
      <p class="report-caption">Percentages use raw reads. Gene and transcript assignments are evaluated independently.</p>
      <div class="report-grid two">
        <div class="table-panel" id="ReadSummaryTable">{sections["read_summary_rows"]}</div>
        <div class="plot-panel"><div id="read-assignment-plot" class="dynamic-plot-wide"></div></div>
      </div>
    </section>

    <section class="section-card report-section" data-library-content="gene-expression">
      {sections["mapping_bar"]}
      <div class="table-panel" id="MappingTable">{sections["mapping_rows"]}</div>
    </section>

    <section class="section-card report-section" data-library-content="gene-expression">
      {sections["saturation_bar"]}{saturation_content}
    </section>
  </div>
</div>
"""


def barnyard_report_script(payload):
    barnyard = payload.get("barnyard")
    if not barnyard or not barnyard.get("displayed", 0):
        return ""
    return """
  const barnyard = payload.barnyard;
  const barnyardTraceType = barnyard.displayed > 2000 ? "scattergl" : "scatter";
  const barnyardAssignments = ["human_singlet", "mouse_singlet", "mixed", "unclassified"];
  const barnyardClassLabels = {
    human_singlet: tr("Human singlet", "人源单细胞"),
    mouse_singlet: tr("Mouse singlet", "鼠源单细胞"),
    mixed: tr("Mixed", "混合"),
    unclassified: tr("Unclassified", "未分类")
  };
  const barnyardClassColors = {
    human_singlet: "#2E7D32",
    mouse_singlet: "#1565C0",
    mixed: "#C62828",
    unclassified: "#757575"
  };
  const barnyardTraces = barnyardAssignments.map(assignment => {
    const trace = barnyard.traces[assignment] || {cell_id: [], umi_human: [], umi_mouse: [], umi_total: []};
    const fullCount = barnyard.classCounts[assignment] || 0;
    return {
      x: trace.umi_human,
      y: trace.umi_mouse,
      customdata: trace.cell_id.map((cellId, index) => [cellId, barnyardClassLabels[assignment], trace.umi_total[index]]),
      type: barnyardTraceType,
      mode: "markers",
      name: `${barnyardClassLabels[assignment]} (${fullCount.toLocaleString()})`,
      marker: {color: barnyardClassColors[assignment], size: 5, opacity: 0.68},
      hovertemplate: tr(
        "Cell ID: %{customdata[0]}<br>Assignment: %{customdata[1]}<br>Human UMI: %{x:,.0f}<br>Mouse UMI: %{y:,.0f}<br>Total UMI: %{customdata[2]:,.0f}<extra></extra>",
        "细胞 ID：%{customdata[0]}<br>分类：%{customdata[1]}<br>人源 UMI 数：%{x:,.0f}<br>鼠源 UMI 数：%{y:,.0f}<br>UMI 总数：%{customdata[2]:,.0f}<extra></extra>"
      )
    };
  });
  plotIf("barnyard-umi", barnyardTraces, {
    height: 420,
    margin: {l: 65, r: 25, t: 20, b: 60},
    hovermode: "closest",
    dragmode: "zoom",
    xaxis: {
      title: {text: tr("Human UMI", "人源 UMI 数"), font: {size: 12}},
      rangemode: "nonnegative",
      gridcolor: "lightgray",
      zeroline: true,
      automargin: true
    },
    yaxis: {
      title: {text: tr("Mouse UMI", "鼠源 UMI 数"), font: {size: 12}},
      rangemode: "nonnegative",
      gridcolor: "lightgray",
      zeroline: true,
      automargin: true
    },
    legend: {
      title: {text: tr("Assignment", "分类")},
      font: {size: 10},
      itemsizing: "constant",
      orientation: "v",
      x: 0.98,
      y: 0.98,
      xanchor: "right",
      yanchor: "top",
      bgcolor: "rgba(255,255,255,0.88)",
      bordercolor: "rgba(44,62,80,0.25)",
      borderwidth: 1
    }
  }, {
    responsive: true,
    displaylogo: false,
    displayModeBar: true,
    scrollZoom: true,
    modeBarButtonsToRemove: ["toImage", "sendDataToCloud"]
  });
  const barnyardSamplingNote = document.getElementById("barnyard-sampling-note");
  if (barnyardSamplingNote && barnyard.sampled) {
    barnyardSamplingNote.textContent = tr(
      `Showing ${barnyard.displayed.toLocaleString()} of ${barnyard.totalValid.toLocaleString()} valid unique cells using deterministic per-class display sampling.`,
      `共有 ${barnyard.totalValid.toLocaleString()} 个去重后的有效细胞，按类别固定抽样展示其中 ${barnyard.displayed.toLocaleString()} 个。`
    );
  }
"""


def build_html(args, payload, sections):
    barnyard_script = barnyard_report_script(payload)
    saturation = payload.get("saturation") or {}
    show_saturation = bool(saturation.get("mean_reads_per_cell"))
    template = load_report_template()
    markup = new_report_markup(sections, show_saturation)
    chinese = ReportTranslations()
    chinese.feed(template.replace("__REPORT_BODY__", markup))
    chinese.close()
    report_body = markup + f"""
<script>
  const payload = {script_safe_json(payload)};
  const plotConfig = {{
    responsive: true,
    displaylogo: false,
    displayModeBar: false
  }};
  const reportChinese = {script_safe_json(chinese.translations)};
  {(SCRIPT_DIR / "report_language.js").read_text(encoding="utf-8")}
  const baseTemplate = {{
    layout: {{
      colorway: ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf"],
      font: {{family: "Arial, sans-serif", color: "#2c3e50"}},
      paper_bgcolor: "rgba(0,0,0,0)",
      plot_bgcolor: "rgba(0,0,0,0)",
      hoverlabel: {{align: "left"}},
      title: {{x: 0.05}}
    }}
  }};
  const baseLayout = {{
    autosize: true,
    margin: {{t: 60, l: 60, r: 20, b: 55}},
    template: baseTemplate,
    plot_bgcolor: "rgba(0,0,0,0)",
    paper_bgcolor: "rgba(0,0,0,0)",
    font: {{family: "Arial, sans-serif", color: "#2c3e50"}},
    xaxis: {{
      automargin: true,
      gridcolor: "lightgray",
      zeroline: true,
      zerolinecolor: "gray",
      zerolinewidth: 1,
      title: {{font: {{size: 12}}, standoff: 15}}
    }},
    yaxis: {{
      automargin: true,
      gridcolor: "lightgray",
      zeroline: true,
      zerolinecolor: "gray",
      zerolinewidth: 1,
      title: {{font: {{size: 12}}, standoff: 15}}
    }},
    legend: {{tracegroupgap: 0}}
  }};
  function show(id) {{
    const el = document.getElementById(id);
    if (!el) return;
    const open = el.style.display !== "block";
    el.style.display = open ? "block" : "none";
    el.parentElement.querySelector("button").setAttribute("aria-expanded", String(open));
  }}
  document.querySelectorAll('.nav-tabs a').forEach(link => {{
    link.addEventListener('click', ev => {{
      ev.preventDefault();
      document.querySelectorAll('.nav-tabs li').forEach(li => li.classList.remove('active'));
      link.parentElement.classList.add('active');
      document.querySelectorAll('#myTabContent .tab-pane').forEach(p => p.classList.remove('active', 'in'));
      const target = document.querySelector(link.getAttribute('href'));
      if (target) target.classList.add('active', 'in');
      setTimeout(() => window.dispatchEvent(new Event('resize')), 50);
    }});
  }});
  function plotIf(id, data, layout, config) {{
    const el = document.getElementById(id);
    if (!el) return;
    const resolvedConfig = Object.assign({{}}, plotConfig, config, {{locale: document.documentElement.lang}});
    const resolvedLayout = Object.assign({{uirevision: id}}, baseLayout, layout);
    if (el.data) {{
      // Only labels change. Trace and point order are stable across languages.
      data.forEach((trace, index) => {{
        const previous = el.data[index];
        if (previous.visible !== undefined) trace.visible = previous.visible;
        if (previous.selectedpoints !== undefined) trace.selectedpoints = previous.selectedpoints;
      }});
      Plotly.react(el, data, resolvedLayout, resolvedConfig);
    }} else {{
      Plotly.newPlot(id, data, resolvedLayout, resolvedConfig);
    }}
    requestAnimationFrame(() => {{
      if (el.offsetParent !== null) Plotly.Plots.resize(el);
    }});
  }}
  function resizeReportPlots(container) {{
    (container || document).querySelectorAll(".js-plotly-plot").forEach(plot => {{
      if (plot.offsetParent !== null) Plotly.Plots.resize(plot);
    }});
  }}
  window.addEventListener("resize", () => resizeReportPlots(document));
  if (window.ResizeObserver) {{
    const reportPlotObserver = new ResizeObserver(entries => {{
      entries.forEach(entry => resizeReportPlots(entry.target));
    }});
    document.querySelectorAll(".plot-panel").forEach(panel => reportPlotObserver.observe(panel));
  }}
  function pbmcLineLayout(title, xTitle, yTitle, extra) {{
    return Object.assign({{
      title: {{text: title, font: {{size: 14}}}},
      xaxis: {{title: {{text: xTitle, font: {{size: 12}}}}}},
      yaxis: {{title: {{text: yTitle}}}}
    }}, extra || {{}});
  }}
  function renderPlots() {{
  const assignmentLabels = payload.readSummary.labels.map(label => tr(label, reportChinese[label] || label));
  plotIf("read-assignment-plot", [{{
    x: payload.readSummary.labels,
    y: payload.readSummary.counts,
    customdata: assignmentLabels,
    type: "bar",
    marker: {{color: "rgba(15, 76, 129, 0.8)", line: {{color: "#0F4C81", width: 1}}}},
    hovertemplate: tr("%{{x}}<br>%{{y:,.0f}} reads<extra></extra>", "%{{customdata}}<br>%{{y:,.0f}} 条读段<extra></extra>")
  }}], {{
    height: 400,
    title: {{text: tr("Read assignment summary", "读段分配概览"), font: {{size: 14}}}},
    margin: {{l: 58, r: 25, t: 50, b: 66}},
    xaxis: {{
      tickmode: "array", tickvals: payload.readSummary.labels,
      ticktext: assignmentLabels.map(label => tr(
        label.replace(/[- ]/, "<br>"),
        label.replace(/的读段$/, "").replace(/^(条形码|已分配到)/, "$1<br>")
      )),
      tickangle: 0, tickfont: {{size: 10}}, automargin: true
    }},
    yaxis: {{title: {{text: tr("Reads", "读段数")}}}}
  }});

  const rq = payload.readQc || {{}};
  if (rq.quality) {{
    plotIf("read-qc-quality", [{{x: rq.quality.bins || [], y: rq.quality.counts || [], type: "bar", marker: {{color: "rgba(15, 76, 129, 0.8)", line: {{color: "#0F4C81", width: 1}}}}}}], pbmcLineLayout(tr("Read quality", "读段质量"), tr("Mean Q score", "平均 Q 值"), tr("Reads", "读段数"), {{
      height: 360
    }}));
  }}
  if (rq.length) {{
    plotIf("read-qc-length", [{{x: rq.length.bins_kb || [], y: rq.length.counts || [], type: "bar", marker: {{color: "rgba(46, 124, 188, 0.8)", line: {{color: "#2E7CBC", width: 1}}}}}}], pbmcLineLayout(tr("Read length", "读段长度"), tr("Read length (kb)", "读段长度（kb）"), tr("Reads", "读段数"), {{
      height: 360
    }}));
  }}
  if (rq.yield_above_length && rq.yield_above_length.x_kb?.length) {{
    const cutoffs = rq.yield_above_length.x_kb || [];
    plotIf("read-qc-yield", [{{
      x: cutoffs, y: rq.yield_above_length.y_gb || [], type: "scatter",
      mode: cutoffs.length === 1 ? "markers" : "lines", line: {{color: "#1358A2", width: 3}},
      hovertemplate: tr("Length ≥ %{{x}} kb<br>Yield %{{y}} Gb<extra></extra>", "读段长度 ≥ %{{x}} kb<br>碱基总量：%{{y}} Gb<extra></extra>")
    }}], pbmcLineLayout(tr("Base yield above read length", "达到长度阈值的读段碱基总量"), tr("Read length cutoff (kb)", "读段长度阈值（kb）"), tr("Yield at or above cutoff (Gb)", "达到阈值的碱基总量（Gb）"), {{
      height: 360
    }}));
  }}

  const perCell = payload.perCell || {{}};
  function plotTemplateViolin(id, values, label, percent = false) {{
    const cleanValues = (values || []).filter(value => Number.isFinite(Number(value))).map(Number);
    plotIf(id, [{{
      type: "violin",
      x: cleanValues.map(() => label),
      y: cleanValues,
      box: {{
        visible: true,
        fillcolor: "rgba(255,255,255,0.8)",
        line: {{color: "#2980b9", width: 1}}
      }},
      meanline: {{visible: true, color: "#2980b9", width: 2}},
      points: false,
      fillcolor: "rgba(41, 128, 185, 0.8)",
      line: {{color: "#2980b9"}},
      hoveron: "violins",
      name: "",
      hovertemplate: percent ? "%{{y:.2f}}%<extra></extra>" : "%{{y:,.0f}}<extra></extra>"
    }}], {{
      height: 265,
      margin: {{l: 55, r: 16, t: 40, b: 32}},
      plot_bgcolor: "white",
      paper_bgcolor: "white",
      hovermode: "closest",
      showlegend: false,
      font: {{family: "Arial, sans-serif", size: 9, color: "#2c3e50"}},
      xaxis: {{
        title: {{text: ""}},
        showgrid: false,
        zeroline: false,
        showticklabels: true,
        tickfont: {{size: 12, color: "#2c3e50"}}
      }},
      yaxis: {{
        title: {{text: ""}},
        showgrid: true,
        gridcolor: "rgba(0,0,0,0.1)",
        zeroline: false
      }},
      annotations: [{{
        text: percent ? tr("Percent", "百分比") : tr("Count", "数量"),
        x: 0,
        y: 1,
        yshift: 30,
        xref: "paper",
        yref: "paper",
        showarrow: false,
        xanchor: "left",
        yanchor: "top",
        font: {{family: "Inter", size: 12, color: "#2c3e50"}}
      }}]
    }});
  }}
  plotTemplateViolin("violin-reads", perCell.reads, tr("Reads", "读段数"));
  plotTemplateViolin("violin-umis", perCell.umis, tr("UMIs", "UMI 数"));
  plotTemplateViolin("violin-genes", perCell.genes, tr("Genes", "基因数"));
  plotTemplateViolin("violin-mito", perCell.mito_percent, tr("Mito reads (%)", "线粒体读段占比（%）"), true);

  const rankData = [];
  if (payload.barcodeRank5p && payload.barcodeRank5p.is_true === null) {{
    rankData.push({{
      x: payload.barcodeRank5p.rank, y: payload.barcodeRank5p.count,
      type: "scattergl", mode: "lines+markers", name: tr("Candidates", "候选条形码"),
      marker: {{size: 3}}, line: {{color: "#526780", width: 3}},
      hovertemplate: tr(
        "Rank: %{{x:,.0f}}<br>Read counts: %{{y:,.0f}}<extra></extra>",
        "排名：%{{x:,.0f}}<br>读段数：%{{y:,.0f}}<extra></extra>"
      )
    }});
  }} else if (payload.barcodeRank5p) {{
    const rankMask = payload.barcodeRank5p.is_true || [];
    rankData.push({{
      x: payload.barcodeRank5p.rank,
      y: payload.barcodeRank5p.count.map((value, index) => rankMask[index] ? value : null),
      type: "scattergl",
      mode: "lines+markers", marker: {{size: 3, color: "#1358A2"}},
      name: "TRUE",
      connectgaps: false,
      line: {{color: "#1358A2", width: 3, simplify: false}},
      hovertemplate: tr(
        "TRUE<br>Rank: %{{x:,.0f}}<br>Read counts: %{{y:,.0f}}<extra></extra>",
        "TRUE<br>排名：%{{x:,.0f}}<br>读段数：%{{y:,.0f}}<extra></extra>"
      )
    }});
    rankData.push({{
      x: payload.barcodeRank5p.rank,
      y: payload.barcodeRank5p.count.map((value, index) => rankMask[index] ? null : value),
      type: "scattergl",
      mode: "lines+markers", marker: {{size: 3, color: "#DDDDDD"}},
      name: "NOISE",
      connectgaps: false,
      line: {{color: "#DDDDDD", width: 3, simplify: false}},
      hovertemplate: tr(
        "NOISE<br>Rank: %{{x:,.0f}}<br>Read counts: %{{y:,.0f}}<extra></extra>",
        "NOISE<br>排名：%{{x:,.0f}}<br>读段数：%{{y:,.0f}}<extra></extra>"
      )
    }});
  }}
  plotIf("barcode-rank", rankData, {{
    height: 360,
    margin: {{l: 30, r: 20, t: 36, b: 40}},
    plot_bgcolor: "rgba(0,0,0,0)",
    paper_bgcolor: "white",
    hovermode: "closest",
    xaxis: {{
      type: "log",
      title: {{text: tr("Barcode in Rank-descending Order", "条形码排名（按读段数降序）"), standoff: 12, font: {{size: 12, color: "#2c3e50"}}}},
      tickfont: {{size: 10, color: "#2c3e50"}},
      color: "black",
      showline: true,
      ticks: "outside",
      ticklen: 4,
      tickwidth: 1,
      tickcolor: "black",
      showgrid: true,
      gridcolor: "lightgrey",
      linewidth: 1,
      fixedrange: true,
      automargin: false,
      linecolor: "black"
    }},
    yaxis: {{
      type: "log",
      title: {{text: ""}},
      tickfont: {{size: 10, color: "#2c3e50"}},
      color: "black",
      showline: true,
      ticks: "outside",
      ticklen: 4,
      tickwidth: 1,
      showgrid: true,
      gridcolor: "lightgrey",
      linewidth: 1,
      fixedrange: true,
      automargin: false,
      linecolor: "black"
    }},
    annotations: [{{
      text: tr("Read Counts", "读段数"),
      x: 0,
      y: 1,
      yshift: 30,
      xref: "paper",
      yref: "paper",
      showarrow: false,
      xanchor: "left",
      yanchor: "top",
      font: {{family: "Inter", size: 12, color: "#2c3e50"}}
    }}],
    showlegend: true,
    legend: {{
      orientation: "h",
      x: 0.9,
      y: 1,
      xanchor: "center",
      yanchor: "bottom",
      itemsizing: "constant",
      font: {{family: "Arial", size: 10, color: "black"}},
      bgcolor: "rgba(255,255,255,0)",
      borderwidth: 0
    }}
  }});
  const rankNote = document.getElementById("barcode-rank-note");
  if (rankNote && !payload.barcodeRank5p) {{
    rankNote.textContent = tr("5′ barcode counts unavailable.", "无可用的 5′ 端条形码计数。");
  }} else if (rankNote && payload.barcodeRank5p.is_true === null) {{
    rankNote.textContent = tr("5′ whitelist unavailable. All candidates are shown together.", "无可用的 5′ 端白名单，所有候选条形码合并显示。");
  }} else if (rankNote) {{
    const truePoints = payload.barcodeRank5p.true_points;
    const noisePoints = payload.barcodeRank5p.noise_points;
    rankNote.textContent = tr(
      `5' barcode ranks: TRUE ${{truePoints.toLocaleString()}}, NOISE ${{noisePoints.toLocaleString()}}.`,
      `5′ 端条形码排名：TRUE ${{truePoints.toLocaleString()}}，NOISE ${{noisePoints.toLocaleString()}}。`
    );
  }}

  const beadPalette = [
    "rgba(15, 76, 129, 0.8)",
    "rgba(13, 96, 158, 0.8)",
    "rgba(22, 110, 172, 0.8)",
    "rgba(46, 124, 188, 0.8)",
    "rgba(69, 138, 202, 0.8)",
    "rgba(93, 152, 216, 0.8)",
    "rgba(117, 166, 230, 0.8)",
    "rgba(140, 180, 243, 0.8)",
    "rgba(163, 194, 255, 0.8)"
  ];
  const beadData = (payload.beads.x || []).map((x, i) => ({{
    x: [x],
    y: [payload.beads.y[i] || 0],
    type: "bar",
    width: 0.8,
    name: `${{x}} ${{payload.beads.y[i] || 0}}`,
    marker: {{
      color: beadPalette[i % beadPalette.length],
      line: {{color: beadPalette[i % beadPalette.length].replace("0.8", "1"), width: 1}}
    }},
    hovertemplate: tr(
      `<b>${{x}} beads per droplet</b><br>Count: %{{y:,.0f}}<br><extra></extra>`,
      `<b>每个液滴含 ${{x}} 颗磁珠</b><br>细胞数：%{{y:,.0f}}<br><extra></extra>`
    )
  }}));
  const beadMax = Math.max(1, ...(payload.beads.x || []).map(Number));
  plotIf("beads-per-droplet", beadData, {{
    height: 360,
    margin: {{l: 30, r: 20, t: 36, b: 40}},
    xaxis: {{
      title: {{text: tr("Number of beads per droplet", "每个液滴的磁珠数"), font: {{family: "Inter", size: 12, color: "#2c3e50"}}}},
      showgrid: false,
      zeroline: false,
      tickfont: {{size: 10, color: "#2c3e50"}},
      range: [0.3, beadMax + 0.7],
      dtick: 1,
      tick0: 1
    }},
    yaxis: {{
      title: {{text: ""}},
      showgrid: true,
      gridcolor: "rgba(0,0,0,0.1)",
      zeroline: false,
      tickfont: {{size: 10, color: "#2c3e50"}}
    }},
    plot_bgcolor: "rgba(0,0,0,0)",
    paper_bgcolor: "rgba(0,0,0,0)",
    annotations: [{{
      text: tr("Count", "细胞数"),
      xref: "paper",
      yref: "paper",
      x: 0,
      y: 1,
      showarrow: false,
      font: {{family: "Inter", size: 14, color: "#2c3e50"}},
      xanchor: "left",
      yanchor: "top",
      yshift: 30
    }}],
    showlegend: true,
    legend: {{
      x: 0.98,
      y: 0.98,
      xanchor: "right",
      yanchor: "top",
      bgcolor: "rgba(255,255,255,0.9)",
      bordercolor: "rgba(0,0,0,0.2)",
      borderwidth: 1,
      font: {{size: 10}}
    }},
    font: {{family: "Arial, sans-serif"}},
    bargap: 0.2,
    bargroupgap: 0.1
  }});
  const beadsNote = document.getElementById("beads-note");
  if (beadsNote) beadsNote.textContent = tr(
    `${{(payload.beads.n_cells || 0).toLocaleString()}} cells summarized from final barcode-to-cell assignments.`,
    `根据最终的条形码与细胞对应关系，共统计了 ${{(payload.beads.n_cells || 0).toLocaleString()}} 个细胞。`
  );

{barnyard_script}

  const rnaCells = payload.rnaCluster || [];
  const rnaTraceType = rnaCells.length > 2000 ? "scattergl" : "scatter";
  const clusterLabels = [...new Set(rnaCells.map(row => row.leiden))].sort((a, b) => {{
    if (a === "unassigned") return 1;
    if (b === "unassigned") return -1;
    return String(a).localeCompare(String(b), undefined, {{numeric: true}});
  }});
  const clusterPalette = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf", "#13c2c2", "#bdb76b", "#6a5acd", "#20b2aa", "#ff6347"];
  const clusterLabel = label => label === "unassigned" ? tr(label, "未分配") : label;
  const clusterTraces = clusterLabels.map((label, index) => {{
    const rows = rnaCells.filter(row => row.leiden === label);
    return {{
      x: rows.map(row => row.UMAP_1),
      y: rows.map(row => row.UMAP_2),
      text: rows.map(row => row.cell),
      customdata: rows.map(row => row.total_counts),
      type: rnaTraceType,
      mode: "markers",
      name: label === "unassigned" ? tr("Unassigned", "未分配") : tr(`Cluster ${{label}}`, `细胞簇 ${{label}}`),
      marker: {{
        color: label === "unassigned" ? "#B7BDC5" : clusterPalette[index % clusterPalette.length],
        size: 3,
        opacity: 0.7
      }},
      hovertemplate: tr(
        "Cell: %{{text}}<br>Cluster: " + label + "<br>UMIs: %{{customdata:,.0f}}<extra></extra>",
        "细胞：%{{text}}<br>细胞簇：" + clusterLabel(label) + "<br>UMI 数：%{{customdata:,.0f}}<extra></extra>"
      )
    }};
  }});
  const umapLayout = {{
    height: 400,
    margin: {{l: 40, r: 20, t: 20, b: 60}},
    plot_bgcolor: "rgba(0,0,0,0)",
    paper_bgcolor: "rgba(0,0,0,0)",
    font: {{family: "Arial, sans-serif"}},
    xaxis: {{
      title: {{text: "UMAP_1", font: {{size: 12, color: "#2c3e50"}}}},
      showgrid: true,
      gridcolor: "lightgray",
      zeroline: false,
      tickfont: {{size: 10, color: "#2c3e50"}}
    }},
    yaxis: {{
      title: {{text: "UMAP_2", font: {{size: 12, color: "#2c3e50"}}}},
      showgrid: true,
      gridcolor: "lightgray",
      zeroline: false,
      tickfont: {{size: 10, color: "#2c3e50"}}
    }}
  }};
  plotIf("rna-cluster-assignment", clusterTraces, Object.assign({{}}, umapLayout, {{
    showlegend: true,
    legend: {{
      title: {{text: tr("Cluster", "细胞簇"), font: {{size: 12}}}},
      font: {{size: 10, family: "Arial"}},
      itemsizing: "constant",
      x: 1.02,
      y: 1,
      xanchor: "left",
      yanchor: "top"
    }}
  }}));
  plotIf("rna-umi-counts", [{{
    x: rnaCells.map(row => row.UMAP_1),
    y: rnaCells.map(row => row.UMAP_2),
    text: rnaCells.map(row => row.cell),
    customdata: rnaCells.map(row => clusterLabel(row.leiden)),
    type: rnaTraceType,
    mode: "markers",
    showlegend: false,
    marker: {{
      color: rnaCells.map(row => row.total_counts),
      colorscale: "Viridis",
      size: 3,
      opacity: 0.8,
      colorbar: {{
        title: {{text: "nUMI", font: {{size: 12}}}},
        thickness: 15,
        len: 0.8,
        x: 1.02,
        tickfont: {{size: 10}}
      }}
    }},
    hovertemplate: tr(
      "Cell: %{{text}}<br>Cluster: %{{customdata}}<br>UMIs: %{{marker.color:,.0f}}<extra></extra>",
      "细胞：%{{text}}<br>细胞簇：%{{customdata}}<br>UMI 数：%{{marker.color:,.0f}}<extra></extra>"
    )
  }}], Object.assign({{}}, umapLayout, {{
    margin: {{l: 40, r: 30, t: 20, b: 60}},
    showlegend: false
  }}));

  const sat = payload.saturation || {{}};
  const meanReadsPerCell = sat.mean_reads_per_cell || [];
  const meanReadsPerCellLabels = sat.mean_reads_per_cell_labels || [];
  const saturationPercent = (sat.saturation || []).map(v => Number.isFinite(v) ? v * 100 : null);
  const curveMode = values => values?.length > 1 && values.every(Number.isFinite) ? "lines" : "lines+markers";
  const saturationXAxis = {{title: {{text: tr("Mean Reads per Cell", "每个细胞的平均读段数"), font: {{size: 12}}}}, tickformat: "~s"}};
  const saturationHover = tr(
    "Mean reads per cell %{{customdata}}<br>Median %{{y:,.1f}}<extra></extra>",
    "每个细胞的平均读段数：%{{customdata}}<br>中位数：%{{y:,.1f}}<extra></extra>"
  );
  plotIf("saturation-genes", [{{x: meanReadsPerCell, customdata: meanReadsPerCellLabels, y: sat.genes_per_cell || [], type: "scatter", mode: curveMode(sat.genes_per_cell), line: {{color: "#1358A2", width: 3}}, showlegend: false, hovertemplate: saturationHover}}], {{
    height: 400,
    title: {{text: tr("Median Genes per Cell", "每个细胞的基因数中位数"), font: {{size: 14}}}},
    xaxis: saturationXAxis,
    yaxis: {{title: {{text: tr("Median Genes per Cell", "每个细胞的基因数中位数"), standoff: 0}}}}
  }});
  plotIf("saturation-umis", [{{x: meanReadsPerCell, customdata: meanReadsPerCellLabels, y: sat.umis_per_cell || [], type: "scatter", mode: curveMode(sat.umis_per_cell), line: {{color: "#1358A2", width: 3}}, showlegend: false, hovertemplate: saturationHover}}], {{
    height: 400,
    title: {{text: tr("Median UMI counts per cell", "每个细胞的 UMI 数中位数"), font: {{size: 14}}}},
    xaxis: saturationXAxis,
    yaxis: {{title: {{text: tr("Median UMI Counts per Cell", "每个细胞的 UMI 数中位数")}}}}
  }});
  const saturationRateHover = tr(
    "Mean reads per cell %{{customdata}}<br>Saturation %{{y:.2f}}%<extra></extra>",
    "每个细胞的平均读段数：%{{customdata}}<br>饱和度：%{{y:.2f}}%<extra></extra>"
  );
  plotIf("saturation-rate", [{{x: meanReadsPerCell, customdata: meanReadsPerCellLabels, y: saturationPercent, type: "scatter", mode: curveMode(saturationPercent), line: {{color: "#1358A2", width: 3}}, showlegend: false, hovertemplate: saturationRateHover}}], {{
    height: 400,
    title: {{text: tr("Sequencing saturation", "测序饱和度"), font: {{size: 14}}}},
    xaxis: saturationXAxis,
    yaxis: {{title: {{text: tr("Sequencing saturation (%)", "测序饱和度（%）")}}, ticksuffix: "%", range: [0, 100]}}
  }});
  }}
  renderPlots();
</script>
"""
    # Replace template markers once, without reinterpreting user-supplied text.
    replacements = {
        "__SAMPLE__": html.escape(args.sample_id),
        "__PLOTLY_LOADER__": embedded_plotly_loader(),
        "__REPORT_BODY__": report_body,
    }
    return re.sub("|".join(replacements), lambda m: replacements[m[0]], template)


def main():
    args = parse_args()
    report_df = read_tsv(args.report_metrics_tsv)
    qc_df = read_tsv(args.rna_qc_metrics_tsv)
    saturation_df = read_tsv(args.saturation_tsv)
    params = read_parameters(args.parameters_tsv)
    skip_isoform = params.get("skip_isoform", "").lower() in {"1", "true", "yes"}
    if skip_isoform:
        # Ignore any transcript counts left in reused input tables.
        excluded = {"Transcript assigned", "Unique isoforms"}
        report_df = report_df[~report_df["Metric"].isin(excluded)]
        qc_df = qc_df[~qc_df["Metric"].isin(excluded)]
    read_qc = safe_read_json(args.read_qc_json)
    read_qc_values = read_qc_strip(read_qc)
    if not valid_yield_curve(read_qc.get("yield_above_length", {})):
        read_qc.pop("yield_above_length")
        read_qc_values += (
            '<p class="report-caption" role="status">The stored yield curve is inconsistent with '
            'minimum read-length cutoffs. Regenerate the read QC summary from the full-length FASTQ.</p>'
        )
    rna_clusters = rna_cluster_payload(args.rna_cluster_tsv)
    barnyard = barnyard_payload(
        args.barnyard_summary_tsv,
        args.barnyard_per_cell_tsv,
        singlet_threshold=params.get("singlet_threshold"),
    )

    read_summary_rows, _ = build_read_summary(report_df, qc_df, args.skip_glycine, args.glycine_stats)
    mapping_rows, mapped_help, unmapped_help = mapping_summary(report_df, qc_df)
    per_cell = per_cell_payload(args.per_cell_qc_tsv)
    summary_violin_rows = summary_violin_cards([
        {
            "title": "Reads per cell",
            "plot_id": "violin-reads",
        },
        {
            "title": "UMIs per cell",
            "plot_id": "violin-umis",
        },
        {
            "title": "Genes per cell",
            "plot_id": "violin-genes",
        },
    ])

    if per_cell["mito_percent"]:
        summary_violin_rows += summary_violin_cards([{"plot_id": "violin-mito"}])
    summary = summary_rows(report_df, qc_df, per_cell)
    summary_card_rows = []
    for source_label, display_label, formatter in [
        ("Estimated cells", "Estimated number of cells", format_integer),
        ("UMIs per cell (median)", "Median UMI counts per cell", format_number),
        ("Genes per cell (median)", "Median genes per cell", format_number),
        (MEAN_READS_PER_CELL_METRIC, "Mean reads per cell", format_integer),
    ]:
        value = formatter(metric(report_df, qc_df, source_label))
        summary_card_rows.append({"label": display_label, "value": value})

    assignments = []
    for row in read_summary_rows:
        if row["Metric"] in {"Raw reads", "Clean reads"}:
            continue
        count = value_to_float(row["Read count"])
        if count is not None and math.isfinite(count):
            assignments.append((row["Metric"], count))
    payload = {
        "readSummary": {
            "labels": [label for label, _ in assignments],
            "counts": [count for _, count in assignments],
        },
        "readQc": read_qc,
        "perCell": per_cell,
        "saturation": saturation_payload(
            saturation_df, metric(report_df, qc_df, MEAN_READS_PER_CELL_METRIC)
        ),
        "barcodeRank5p": barcode_rank_payload(args.barcode_counts_5p_tsv, args.whitelist_5p),
        "beads": beads_per_droplet_payload(args.read_assigned_cell, args.barcode_to_cell),
        "rnaCluster": rna_clusters,
    }
    if barnyard is not None:
        payload["barnyard"] = barnyard

    mixed = args.barnyard_summary_tsv is not None or "singlet_threshold" in params
    cell_def = "Distinct cell IDs in the final cell–UMI–gene table, before processed-matrix and species-specific filters. A cell may combine multiple barcodes."
    input_def = ("Reads in the supplied full-length FASTQ. Glycine was skipped." if args.skip_glycine
                 else "All input reads before Glycine filtering, including reads from all input FASTQ files.")
    depth_def = "Input reads divided by estimated cells. This measures sequencing effort, including reads that never reach a cell."
    umi_def = "Distinct corrected UMI sequences per cell on known genes. A sequence shared by multiple genes in one cell counts once."
    genes_def = "Distinct known gene labels per cell. Missing labels and unannotated genomic intervals are excluded."
    unique_def = "Distinct known gene labels across all final cells. A gene observed in multiple cells counts once. Also called Total genes detected."
    isoform_def = "Distinct transcript IDs among transcript-assigned reads in final cells."
    if params.get("feature_backend") == "ont":
        isoform_def += " ONT mode counts assignments linked to reference transcripts."
    full_def = ("Reads in the supplied full-length FASTQ." if args.skip_glycine else
                "Downstream full-length FASTQ records, including rescued reads.")
    if mixed and not args.skip_glycine:
        full_def += " In mixed runs the Glycine log’s Full-length count takes precedence when available."
    skip_note = ('<p class="report-caption">Isoform analysis was skipped. NA indicates an unmeasured result.</p>'
                 if skip_isoform else "")
    filtered_cells = sum(row["status"] == "unassigned" for row in rna_clusters)
    fitted = any(row["status"] == "scanpy" for row in rna_clusters)
    cluster_help = [
        ("RNA clusters", "Leiden communities based on normalized gene expression, shown on a UMAP embedding. Cluster numbers identify groups and do not assign cell types."),
        ("UMI count", "Sum of raw counts in the gene-expression matrix before normalization. A UMI shared by two genes contributes to each gene, while Summary counts that sequence once."),
        ("Unassigned", "Cells with zero expression counts are excluded from model fitting and placed separately at the bottom for display."),
    ] if fitted else [
        ("Clustering unavailable", "The expression matrix did not support a fitted embedding. This can occur with fewer than four informative cells or insufficient variation. Placeholder coordinates and group labels are omitted."),
    ]
    n_cells = per_cell["total"]
    sampling = (f"Violin plots show 20,000 of {n_cells:,} cells sampled at random. The table uses all cells."
                if n_cells > 20000 else f"Violin plots summarize {n_cells:,} cells.")
    cell_help = [
        ("Estimated cells", cell_def),
        ("Input reads", input_def),
        (MEAN_READS_PER_CELL_METRIC, depth_def),
        ("Mean cell-associated reads per cell", "Mean number of distinct read IDs observed per cell in the final table. The Reads violin shows this distribution."),
        ("Mean UMI counts per cell", umi_def + " The mean includes cells with zero known-gene UMIs."),
        ("UMIs per cell (median)", "Median of the same UMI counts across all final cells, including zero counts."),
        ("Mean genes per cell", genes_def + " The mean includes cells with zero known genes."),
        ("Genes per cell (median)", "Median of the same known-gene counts across all final cells, including zero counts."),
        ("Unique genes", unique_def),
        ("Unique isoforms", isoform_def),
        ("Fraction reads in cells", "Distinct read IDs in the final cell table divided by Full length reads. The numerator includes reads without a known gene. Cell-assigned uses the earlier read-tag table and its percentage uses raw reads."),
    ]
    if per_cell["mito_percent"]:
        cell_help.append(("Median mitochondrial reads", "Median across cells of mitochondrial gene records divided by distinct read IDs in each cell, expressed as a percentage."))
    cell_help.append(("Violin plots", "Width shows cell density. The box shows the median and quartiles. The dashed line marks the mean. " + sampling))
    sections = {
        "empty_read_qc": read_qc.get("n_reads") == 0,
        "sample_title": pbmc_title_block("Summary", "sample-information", help_dl([
            ("Estimated number of cells", cell_def),
            ("Median UMI counts per cell", umi_def + " The median includes zero counts."),
            ("Median genes per cell", genes_def + " The median includes zero counts."),
            ("Mean reads per cell", depth_def),
        ])),
        "summary_cards": pbmc_summary_cards(summary_card_rows),
        "summary_bar": pbmc_section_bar("Summary", "summary-detail", help_dl(cell_help)),
        "summary_rows": pbmc_metric_rows(summary) + skip_note,
        "summary_violin_plots": summary_violin_rows,
        "sampling_note": sampling,
        "read_qc_bar": pbmc_section_bar("Read QC", "read-qc-detail", help_dl([
            ("Read quality", "For each full-length read, the mean base error probability is converted to a Phred score. For reads at least 100 bp long, the first and last 10 bases are excluded from quality scoring."),
            ("Mean read quality", "Arithmetic mean of per-read Phred scores. Higher scores indicate lower estimated error probabilities."),
            ("Median read quality", "Middle per-read Phred score when reads are ordered by quality."),
            ("Read length", "Full-length FASTQ records before barcode trimming. The histogram ends at the larger of 0.5 kb and the 99.5th percentile. Longer reads share the last bin."),
            ("Mean read length", "Total bases divided by the number of full-length FASTQ records. Length statistics use the full distribution in base pairs."),
            ("Median read length", "The 50th percentile of read lengths. Each read has equal weight."),
            ("N50", "Read length reached when reads are ordered from longest to shortest and their cumulative bases reach half the total yield."),
            ("Base yield above read length", "Total gigabases in reads at least as long as the selected cutoff in kilobases. Reads at the same length are counted together."),
        ])),
        "read_qc_values": read_qc_values,
        "beads_bar": pbmc_section_bar("Beads to cells", "bead-detail", help_dl([
            ("RNA Barcode Rank Plot", "High-quality 5′ barcode candidates ranked by read count before correction. Both axes use logarithmic scales. Above 20,000 ranks, points are sampled on a log scale and totals use all candidates."),
            ("TRUE and NOISE", "TRUE indicates membership in the sample 5′ whitelist. NOISE marks other candidates. These labels describe barcodes and do not classify cells."),
            ("Bead Count Distribution", "Each bar counts upstream cell IDs grouped with that many distinct barcode sequences. This estimates bead multiplicity from the barcode-to-cell map. The final QC table can contain fewer cells."),
        ])),
        "rna_cluster_bar": pbmc_section_bar("RNA Cluster Analysis", "rna-cluster-detail", help_dl(cluster_help)),
        "has_embedding": fitted,
        "cluster_note": (f"{filtered_cells:,} zero-count cells appear separately below the embedding."
                         if fitted and filtered_cells else ""),
        "sequencing_bar": pbmc_section_bar("Sequencing", "sequence-detail", help_dl([
            ("Raw reads", input_def + " All percentages in the sequencing table use this denominator."),
            ("Clean reads", "Raw reads remaining after subtracting length and quality filter counts. When Glycine is skipped, this equals Full length."),
            ("Full length", full_def),
            ("Barcode-valid", "Reads with a valid 3′ or 5′ barcode after correction. Either end is sufficient. A read valid at both ends counts once, even before UMI and cell checks."),
            ("Cell-assigned", "Distinct read IDs with a cell assignment and a usable UMI in the read-tag table. Further processing can remove some of these reads."),
            ("Gene assigned", "Distinct read IDs in the final cell table with a known gene. Missing gene labels and genomic interval placeholders are excluded."),
            ("Transcript assigned", "Distinct read IDs in the final cell table with an Assigned transcript record and a non-NA transcript ID. Gene and transcript assignments are evaluated independently."),
            ("Exported percentages", "In the report metrics TSV, percentages for Barcode-valid, Cell-assigned, Gene assigned and Transcript assigned use Full length reads as their denominator."),
        ])),
        "read_summary_rows": pbmc_metric_rows_3col(read_summary_rows) + skip_note,
        "mapping_bar": pbmc_section_bar("Mapping & Annotation", "mapping-detail", help_dl([
            ("Mapping rate", mapped_help),
            ("Unmapped rate", unmapped_help),
            ("Unique genes", unique_def),
            ("Unique isoforms", isoform_def),
        ])),
        "mapping_rows": pbmc_metric_rows(mapping_rows) + skip_note,
        "saturation_value": saturation_label(payload["saturation"]),
        "saturation_bar": pbmc_section_bar("Saturation", "saturation-detail", help_dl([
            ("Mean reads per cell", "Full-depth input reads per estimated cell multiplied by the sampling fraction. Subsampling uses rows from the final cell table."),
            ("Median genes per cell", "Median known-gene count among cells represented at this depth. A represented cell with no known gene contributes zero."),
            ("Median UMI counts per cell", "Median distinct UMI sequences per represented cell across all sampled rows, including unannotated regions. The full-depth value can differ from Summary, which uses known genes only."),
            ("Sequencing saturation", "100 × (1 − distinct gene–cell–UMI combinations / sampled rows). This percentage measures how often sampled rows repeat a combination. It does not measure the fraction of all possible genes detected."),
        ])),
    }
    if barnyard is not None:
        sections["barnyard_section"] = barnyard_report_section(barnyard)
    html_text = build_html(args, payload, sections)
    Path(args.output_html).write_text(html_text, encoding="utf-8")
    print(f"Wrote report: {args.output_html}")


if __name__ == "__main__":
    main()
