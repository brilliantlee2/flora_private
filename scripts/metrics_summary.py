#!/usr/bin/env python3
"""Build Flora's compact, dependency-free Excel metrics summary."""

import argparse
import csv
import json
import math
import zipfile
from pathlib import Path
from xml.sax.saxutils import escape


SHEET_NS = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--species", required=True)
    parser.add_argument("--read-qc-json", required=True, type=Path)
    parser.add_argument("--rna-qc-metrics-tsv", required=True, type=Path)
    parser.add_argument("--saturation-tsv", required=True, type=Path)
    parser.add_argument("--output-xlsx", required=True, type=Path)
    parser.add_argument("--glycine-stats", type=Path)
    parser.add_argument("--skip-glycine", action="store_true")
    return parser.parse_args()


def parse_number(value):
    text = str(value if value is not None else "").strip().replace(",", "")
    if not text:
        return None
    is_percent = text.endswith("%")
    if is_percent:
        text = text[:-1]
    try:
        number = float(text)
    except ValueError:
        return None
    return number / 100.0 if is_percent else number


def metric_values(rows):
    """Use identical count and percentage parsing in the HTML and workbook."""
    values = {}
    for row in rows:
        metric = str(row.get("Metric") or "").strip()
        if not metric:
            continue
        value = row.get("Value")
        if metric in ("Mapped", "Unmapped") and str(value).strip().endswith("%"):
            value = None
        values[metric] = parse_number(value)
    return values


def load_rna_metrics(path):
    with path.open(encoding="utf-8", errors="replace", newline="") as handle:
        return metric_values(csv.DictReader(handle, delimiter="\t"))


def parse_glycine_counts(path):
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    start = next(
        (
            index
            for index, line in enumerate(lines)
            if line.strip().split("\t")[:2] == ["Type", "Read_count"]
        ),
        None,
    )
    if start is None:
        raise ValueError(f"Glycine statistics table not found in {path}")
    values = {}
    for line in lines[start + 1 :]:
        if not line.strip():
            break
        fields = line.split("\t")
        if len(fields) < 2:
            break
        try:
            values[fields[0].strip()] = int(fields[1].replace(",", ""))
        except ValueError:
            break
    required = {"Total", "Length-filtered", "QC-filtered"}
    missing = required - values.keys()
    if missing:
        raise ValueError(f"Glycine statistics missing rows: {', '.join(sorted(missing))}")
    return values


def clean_reads(metrics, glycine_stats, skip_glycine):
    full_length = metrics.get("Full length reads")
    if skip_glycine:
        return full_length
    if glycine_stats is None:
        raise ValueError("--glycine-stats is required unless --skip-glycine is set")
    counts = parse_glycine_counts(Path(glycine_stats))
    raw = metrics.get("Input reads")
    if raw is None:
        raw = counts["Total"]
    return max(0, raw - counts["Length-filtered"] - counts["QC-filtered"])


def full_depth_saturation(path):
    best_fraction = -1.0
    best_value = None
    with path.open(encoding="utf-8", errors="replace", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            fraction = parse_number(row.get("fraction"))
            saturation = parse_number(row.get("saturation"))
            if (fraction is not None and 0 <= fraction <= 1 and fraction >= best_fraction
                    and saturation is not None and 0 <= saturation <= 1):
                best_fraction = fraction
                best_value = saturation
    return best_value


def ratio(numerator, denominator):
    if numerator is None or denominator in (None, 0):
        return None
    return numerator / denominator


def mapping_rates(mapped, unmapped):
    """SeqKit bam -s counts primary mapped and unmapped records as TotalReads."""
    if any(n is None or not math.isfinite(n) or n < 0 or not float(n).is_integer()
           for n in (mapped, unmapped)):
        return None, None, None
    total = mapped + unmapped
    return total, ratio(mapped, total), ratio(unmapped, total)


def read_qc_sections(read_qc):
    # Both QC generators write placeholder zeros for an empty FASTQ.
    if not isinstance(read_qc, dict) or read_qc.get("n_reads") == 0:
        return {}, {}, {}
    return tuple(
        section if isinstance(section, dict) else {}
        for section in (read_qc.get(key) for key in ("quality", "length", "yield_above_length"))
    )


def metric_rows(sample_id, species, read_qc, metrics, saturation, clean_count):
    quality, length, yield_data = read_qc_sections(read_qc)
    raw_reads = metrics.get("Input reads")
    _, mapping_rate, unmapped_rate = mapping_rates(metrics.get("Mapped"), metrics.get("Unmapped"))
    rows = [
        ("SampleName", sample_id, "text", False),
        ("species", species, "text", False),
        ("Mean read quality", quality.get("mean"), "decimal", True),
        ("Median read quality", quality.get("median"), "decimal", True),
        ("Mean read length (b)", length.get("mean"), "decimal", True),
        ("Median read length(b)", length.get("median"), "decimal", True),
        ("N50(b)", yield_data.get("n50_bp"), "integer", True),
        ("Estimated number of cell", metrics.get("Estimated number of cells"), "integer", False),
        (
            "Mean reads per cell",
            ratio(raw_reads, metrics.get("Estimated number of cells")),
            "decimal",
            False,
        ),
        ("Mean UMI counts per cell", metrics.get("Mean UMI counts per cell"), "decimal", False),
        ("Median UMI counts per cell", metrics.get("Median UMI counts per cell"), "decimal", False),
        ("Total genes detected", metrics.get("Total genes detected"), "integer", False),
        ("Mean genes per cell", metrics.get("Mean Genes per cell"), "decimal", False),
        ("Median genes per cell", metrics.get("Median Genes per cell"), "decimal", False),
        ("Sequencing saturation", saturation, "percent", False),
        ("Fraction Reads in cell", metrics.get("Fraction reads in cells"), "percent", False),
        ("Raw reads", raw_reads, "integer", False),
        ("Clean reads", clean_count, "integer", False),
        ("Full length", metrics.get("Full length reads"), "integer", False),
        ("Barcode-valid", metrics.get("Barcode-valid reads"), "integer", False),
        ("Cell-assigned", metrics.get("Reads assigned to final cells"), "integer", False),
        ("Gene assigned", metrics.get("Gene assigned reads"), "integer", False),
        ("Transcript assigned", metrics.get("Transcript assigned reads"), "integer", False),
        ("Mapping rate", mapping_rate, "percent", False),
        ("Unmapped rate", unmapped_rate, "percent", False),
        ("Unique genes", metrics.get("Unique genes"), "integer", False),
        ("Unique isoforms", metrics.get("Unique isoforms"), "integer", False),
    ]
    return rows


def cell(reference, value, kind, style):
    if value is None or (isinstance(value, float) and not math.isfinite(value)):
        return f'<c r="{reference}" s="{style}" t="inlineStr"><is><t></t></is></c>'
    if kind == "text":
        return (
            f'<c r="{reference}" s="{style}" t="inlineStr"><is><t>'
            f"{escape(str(value))}</t></is></c>"
        )
    number = int(value) if kind == "integer" else float(value)
    return f'<c r="{reference}" s="{style}"><v>{number}</v></c>'


def excel_column_name(index):
    name = ""
    while index > 0:
        index, remainder = divmod(index - 1, 26)
        name = chr(ord("A") + remainder) + name
    return name


def worksheet_xml(rows):
    styles = {"text": 2, "integer": 3, "decimal": 4, "percent": 5}
    header_cells = []
    value_cells = []
    column_specs = []
    for index, (label, value, kind, _highlight) in enumerate(rows, start=1):
        column = excel_column_name(index)
        header_cells.append(cell(f"{column}1", label, "text", 1))
        value_cells.append(cell(f"{column}2", value, kind, styles[kind]))
        width = min(max(len(label) + 2, 14), 34)
        column_specs.append(
            f'<col min="{index}" max="{index}" width="{width}" customWidth="1"/>'
        )
    last_column = excel_column_name(len(rows))
    return f'''<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<worksheet xmlns="{SHEET_NS}">
  <sheetViews><sheetView workbookViewId="0"><pane ySplit="1" topLeftCell="A2" activePane="bottomLeft" state="frozen"/></sheetView></sheetViews>
  <cols>{''.join(column_specs)}</cols>
  <sheetData><row r="1" ht="30" customHeight="1">{''.join(header_cells)}</row><row r="2">{''.join(value_cells)}</row></sheetData>
  <autoFilter ref="A1:{last_column}2"/>
</worksheet>'''


def write_xlsx(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    parts = {
        "[Content_Types].xml": '''<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
  <Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>
  <Default Extension="xml" ContentType="application/xml"/>
  <Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>
  <Override PartName="/xl/worksheets/sheet1.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>
  <Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>
</Types>''',
        "_rels/.rels": '''<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/>
</Relationships>''',
        "xl/workbook.xml": f'''<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<workbook xmlns="{SHEET_NS}" xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">
  <sheets><sheet name="Metrics Summary" sheetId="1" r:id="rId1"/></sheets>
</workbook>''',
        "xl/_rels/workbook.xml.rels": '''<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet1.xml"/>
  <Relationship Id="rId2" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/>
</Relationships>''',
        "xl/styles.xml": f'''<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<styleSheet xmlns="{SHEET_NS}">
  <fonts count="2"><font><sz val="11"/><name val="Arial"/></font><font><b/><sz val="11"/><name val="Arial"/></font></fonts>
  <fills count="2"><fill><patternFill patternType="none"/></fill><fill><patternFill patternType="gray125"/></fill></fills>
  <borders count="2"><border><left/><right/><top/><bottom/><diagonal/></border><border><left style="thin"><color rgb="FFD9D9D9"/></left><right style="thin"><color rgb="FFD9D9D9"/></right><top style="thin"><color rgb="FFD9D9D9"/></top><bottom style="thin"><color rgb="FFD9D9D9"/></bottom><diagonal/></border></borders>
  <cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs>
  <cellXfs count="6">
    <xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/>
    <xf numFmtId="0" fontId="1" fillId="0" borderId="1" xfId="0" applyAlignment="1"><alignment horizontal="center" vertical="center" wrapText="1"/></xf>
    <xf numFmtId="0" fontId="0" fillId="0" borderId="1" xfId="0" applyAlignment="1"><alignment horizontal="center"/></xf>
    <xf numFmtId="3" fontId="0" fillId="0" borderId="1" xfId="0" applyNumberFormat="1" applyAlignment="1"><alignment horizontal="center"/></xf>
    <xf numFmtId="4" fontId="0" fillId="0" borderId="1" xfId="0" applyNumberFormat="1" applyAlignment="1"><alignment horizontal="center"/></xf>
    <xf numFmtId="10" fontId="0" fillId="0" borderId="1" xfId="0" applyNumberFormat="1" applyAlignment="1"><alignment horizontal="center"/></xf>
  </cellXfs>
  <cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles>
</styleSheet>''',
        "xl/worksheets/sheet1.xml": worksheet_xml(rows),
    }
    temporary = path.with_name(f".{path.name}.tmp")
    with zipfile.ZipFile(temporary, "w", compression=zipfile.ZIP_DEFLATED) as archive:
        for name, content in parts.items():
            archive.writestr(name, content)
    temporary.replace(path)


def build_metrics_workbook(
    sample_id,
    species,
    read_qc_json,
    rna_qc_metrics_tsv,
    saturation_tsv,
    output_xlsx,
    glycine_stats=None,
    skip_glycine=False,
):
    read_qc = json.loads(Path(read_qc_json).read_text(encoding="utf-8"))
    metrics = load_rna_metrics(Path(rna_qc_metrics_tsv))
    saturation = full_depth_saturation(Path(saturation_tsv))
    clean_count = clean_reads(metrics, glycine_stats, skip_glycine)
    rows = metric_rows(sample_id, species, read_qc, metrics, saturation, clean_count)
    write_xlsx(Path(output_xlsx), rows)


def main():
    args = parse_args()
    build_metrics_workbook(
        sample_id=args.sample_id,
        species=args.species,
        read_qc_json=args.read_qc_json,
        rna_qc_metrics_tsv=args.rna_qc_metrics_tsv,
        saturation_tsv=args.saturation_tsv,
        output_xlsx=args.output_xlsx,
        glycine_stats=args.glycine_stats,
        skip_glycine=args.skip_glycine,
    )
    print(args.output_xlsx)


if __name__ == "__main__":
    main()
