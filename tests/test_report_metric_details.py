"""Check the final HTML and plotted values, including absent and zero results."""
import html
import json
import os
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
FIXTURES = ROOT / "tests/fixtures/workflows/single/oracles"
GENERATOR = ROOT / "scripts/build_report.py"


class ReportDetails(unittest.TestCase):
    def render(self, mode="skip_glycine", *, custom=None, barcode=False, full_html=False):
        base = FIXTURES / mode / "output"
        qc = base / "qc"
        upstream = base / "upstream"
        inputs = {
            "report-metrics-tsv": qc / "fixture_single.single_cell_report_metrics.tsv",
            "rna-qc-metrics-tsv": qc / "fixture_single.rna_qc_metrics.tsv",
            "saturation-tsv": qc / "fixture_single.saturation.tsv",
            "read-qc-json": qc / "fixture_single.read_qc_summary.json",
            "parameters-tsv": qc / "fixture_single.parameters.tsv",
            "per-cell-qc-tsv": qc / "fixture_single.per_cell_qc.tsv",
            "rna-cluster-tsv": base / "matrix/fixture_single.rna_cluster.tsv",
            "barcode-counts-5p-tsv": upstream / "barcode_counts_5p.tsv",
            "whitelist-5p": upstream / "whitelist_5p.csv",
        }
        if barcode:
            inputs["barcode-validity-tsv"] = upstream / "barcode_validity_summary.tsv"
        with tempfile.TemporaryDirectory() as tmp:
            for key, content in (custom or {}).items():
                if content is None:
                    del inputs[key]
                    continue
                if callable(content):
                    content = content(inputs[key].read_text())
                inputs[key] = Path(tmp) / key
                inputs[key].write_text(content)
            out = Path(tmp) / "sample.html"
            args = [sys.executable, str(GENERATOR), "--sample-id", "test",
                    "--output-html", str(out)]
            if mode == "light":
                args.extend(["--glycine-stats", str(base / "glycine/fixture_single.identifying_statistic.txt")])
            else:
                args.append("--skip-glycine")
            for key, path in inputs.items():
                args.extend(["--" + key, str(path)])
            subprocess.run(args, check=True, capture_output=True, text=True)
            doc = out.read_text()
            if full_html:
                return doc
            doc = doc.split('<div class="content-wrapper">', 1)[1]
            payload, _ = json.JSONDecoder().raw_decode(doc.split("const payload = ", 1)[1])
            return doc.split("const payload = ", 1)[0], payload

    def test_bilingual_report_embeds_only_relevant_translations(self):
        doc = self.render(full_html=True)
        self.assertIn('<html lang="en"', doc[:500])
        self.assertEqual(doc.count('id="report-language"'), 1)
        translations, _ = json.JSONDecoder().raw_decode(doc.split("const reportChinese = ", 1)[1])
        for label, zh in (("Summary", "概览"), ("Cells", "细胞"), ("Library", "文库"),
                          ("Mapping rate", "比对率"), ("Unmapped rate", "未比对率"),
                          ("Mapping & Annotation", "比对与注释")):
            self.assertEqual(translations[label], zh)
        self.assertNotIn("Barnyard QC", translations)
        self.assertNotIn("test", translations)
        self.assertIn("Plotly.react(", doc)
        self.assertNotIn('src="report_language.js"', doc)
        body = doc.split('<div class="tab-content">', 1)[1].split("const payload = ", 1)[0]
        for definition in re.findall(r'<dd>([^<]+)</dd>', body):
            if re.search(r'[a-z]', definition):
                self.assertRegex(translations[html.unescape(definition)], r'[\u4e00-\u9fff]')
        for en, zh in translations.items():
            if "For this sample," in en:
                self.assertIn(en.split("For this sample, ")[1].rstrip("."), zh)
        self.assertEqual(sum("For this sample," in en for en in translations), 2)
        self.assertTrue(any("Glycine was skipped" in en for en in translations))

    def test_chinese_unavailable_metrics_and_optional_panels(self):
        doc = self.render("skip_isoform", full_html=True, custom={
            "saturation-tsv": lambda s: s.splitlines()[0] + "\n",
            "rna-qc-metrics-tsv": "Metric\tValue\nInput reads\t24\nMapped\t0\nUnmapped\t0\n",
        })
        translations, _ = json.JSONDecoder().raw_decode(doc.split("const reportChinese = ", 1)[1])
        for phrase in ("Both rates are NA", "Clustering unavailable.", "Isoform analysis was skipped.",
                       "Saturation curves are unavailable."):
            self.assertTrue(any(phrase in en for en in translations), phrase)
        self.assertFalse(any("For this sample," in en for en in translations))

    def test_missing_metrics_and_individual_definitions(self):
        body, _ = self.render(custom={
            "rna-qc-metrics-tsv": lambda s: s.replace("100.00%", "37.25%", 1),
        })
        for metric in ["Mean read quality", "Median read quality", "Mean read length",
                       "Median read length", "N50", "Mean UMI counts per cell",
                       "Mean genes per cell", "Fraction reads in cells",
                       "Mean cell-associated reads per cell", "Median mitochondrial reads"]:
            with self.subTest(metric=metric):
                self.assertGreaterEqual(body.count(metric), 2)
        for label in ["Barcode-valid", "Cell-assigned", "Gene assigned",
                      "Transcript assigned", "Unique genes", "Unique isoforms"]:
            self.assertIn(f"<dt>{label}</dt>", body)
        self.assertIn(">37.25%<", body)
        self.assertIn("Full-depth sequencing saturation", body)
        self.assertIn("gene–cell–UMI", body)
        self.assertIn("before correction", body)
        self.assertNotIn("ranked corrected", body)
        self.assertNotIn("<dt>Left</dt>", body)
        self.assertIn('id="violin-mito"', body)
        self.assertIn("% of raw", body)
        self.assertNotIn("Barcode validity by end", body)

    def test_cards_preserve_half_counts_for_even_cell_counts(self):
        body, _ = self.render(custom={
            "report-metrics-tsv": lambda s: s.replace("(median)\t1\t1.00", "(median)\t0.5\t0.50"),
        })
        self.assertEqual(body.count('<div class="value">0.50</div>'), 2)
        self.assertNotIn("The unit is reads.", body)

    def test_empty_and_absent_whitelists_never_mark_all_candidates_true(self):
        _, data = self.render(custom={"whitelist-5p": ""})
        self.assertEqual(data["barcodeRank5p"]["is_true"], [False])
        _, data = self.render(custom={"whitelist-5p": None})
        self.assertIsNone(data["barcodeRank5p"]["is_true"])
        self.assertIsNone(data["barcodeRank5p"]["true_points"])
        self.assertIsNone(data["barcodeRank5p"]["noise_points"])

    def test_skip_flag_takes_precedence_over_stale_transcript_counts(self):
        body, data = self.render(custom={"parameters-tsv": "Parameter\tValue\nskip_isoform\t1\n"})
        self.assertNotIn("Transcript assigned", data["readSummary"]["labels"])
        self.assertRegex(body, r"Transcript assigned</td>\s*<td[^>]*>NA</td>")
        self.assertRegex(body, r"Unique isoforms</td>\s*<td[^>]*>NA</td>")

    def test_missing_isoforms_omitted_from_plot_but_zero_retained(self):
        body, data = self.render("skip_isoform")
        self.assertNotIn("Transcript assigned", data["readSummary"]["labels"])
        self.assertIn("Isoform analysis was skipped", body)
        self.assertIn(">NA<", body)
        body, data = self.render(custom={
            "report-metrics-tsv": lambda s: s.replace("Transcript assigned\t11\t", "Transcript assigned\t0\t"),
        })
        self.assertEqual(data["readSummary"]["labels"][-1], "Transcript assigned")
        self.assertEqual(data["readSummary"]["counts"][-1], 0)
        self.assertNotIn("Isoform analysis was skipped", body)

    def test_display_coordinates_only_for_fitted_clusters(self):
        header = "cell\tUMAP_1\tUMAP_2\tleiden\ttotal_counts\tstatus\n"
        for status in ("fallback", "unassigned"):
            body, _ = self.render(custom={
                "rna-cluster-tsv": header + f"A\t0\t0\t0\t0\t{status}\n"
            })
            self.assertIn("Clustering unavailable", body)
            self.assertNotIn('id="rna-cluster-assignment"', body)
            self.assertNotIn('id="rna-umi-counts"', body)
            self.assertNotIn("Leiden communities", body)
        body, _ = self.render(custom={
            "rna-cluster-tsv": header + "A\t1\t-2\t0\t10\tscanpy\nB\t0\t0\tunassigned\t0\tunassigned\n"
        })
        self.assertIn('id="rna-cluster-assignment"', body)
        self.assertIn("Leiden", body)
        self.assertNotIn("Clustering unavailable", body)

    def test_raw_fraction_partial_curve_and_full_cell_median(self):
        body, data = self.render(custom={
            "rna-qc-metrics-tsv": lambda s: s.replace("100.00%", "0.125", 1),
            "per-cell-qc-tsv": "reads\tumis\tgenes\tmito_percent\n" + "4\t3\t2\t0\n" * 10001
                                + "4\t3\t2\t25\n" * 10001,
            "saturation-tsv": "fraction\tgenes_per_cell\tumis_per_cell\tsaturation\n"
                              "0.8\t2\t3\t0.4321\n0.1\t1\t1\t0.2\n",
        })
        self.assertIn(">12.50%<", body)
        self.assertIn(">43.21%<", body)
        self.assertIn("80% depth", body)
        self.assertNotIn("Full-depth sequencing saturation", body)
        self.assertIn("20,000 of 20,002", body)
        self.assertEqual(len(data["perCell"]["mito_percent"]), 20000)
        self.assertGreaterEqual(body.count(">12.50%<"), 2)

    def test_legacy_reversed_yield_is_flagged_while_single_cutoff_is_kept(self):
        for xs, ys in [([3, 2, 1], [6, 3, 1]), ([2, 2], [4, 2])]:
            body, data = self.render(custom={
                "read-qc-json": json.dumps({"yield_above_length": {"x_kb": xs, "y_gb": ys, "n50_bp": 2000}})
            })
            self.assertIn("Regenerate the read QC summary", body)
            self.assertNotIn("yield_above_length", data["readQc"])
            self.assertIn(">2,000<", body)
        body, data = self.render(custom={
            "read-qc-json": json.dumps({"yield_above_length": {"x_kb": [2], "y_gb": [4]}})
        })
        self.assertNotIn("Regenerate the read QC summary", body)
        self.assertEqual(data["readQc"]["yield_above_length"]["x_kb"], [2])

    def test_bad_yield_points_do_not_prevent_the_report(self):
        for curve in (None, {"x_kb": [3, 2], "y_gb": [0.1, None]},
                      {"x_kb": [1], "y_gb": [-1]}, {"x_kb": None, "y_gb": []}):
            with self.subTest(curve=curve):
                body, payload = self.render(custom={
                    "read-qc-json": json.dumps({"yield_above_length": curve, "quality": {"mean": 23}})
                })
                self.assertNotIn("yield_above_length", payload["readQc"])
                self.assertIn("Regenerate the read QC summary", body)
                self.assertIn(">23<", body)

    def test_empty_qc_has_no_fake_zero_values_or_empty_plots(self):
        stats = {"mean": 0, "median": 0, "counts": []}
        qc = {"n_reads": 0, "quality": stats, "length": stats,
              "yield_above_length": {"n50_bp": 0, "x_kb": [], "y_gb": []}}
        doc = self.render(full_html=True, custom={"read-qc-json": json.dumps(qc)})
        strip = doc.split('<dl class="metric-strip">')[1].split("</dl>")[0]
        self.assertEqual(strip.count("<dd>NA</dd>"), 5)
        self.assertIn("No full-length reads were available for read QC.", doc)
        self.assertIn("没有可用于读段质控的全长读段", doc)
        self.assertNotIn('id="read-qc-quality"', doc)

    def test_missing_saturation_is_a_gap_and_measured_zero_is_preserved(self):
        body, payload = self.render(custom={
            "saturation-tsv": "fraction\tgenes_per_cell\tumis_per_cell\tsaturation\n"
                              "0.25\t0\t0\t0\n0.5\t1\t1\t0.4312\n1\t2\t3\tNA\n",
        })
        self.assertEqual(payload["saturation"]["saturation"], [0, 0.4312, None])
        self.assertIn("50% depth", body)
        self.assertIn(">43.12%<", body)
        self.assertNotIn("Full-depth sequencing saturation", body)

    def test_summary_omits_run_settings_and_reference_paths(self):
        body, _ = self.render("light", custom={
            "parameters-tsv": "Parameter\tValue\nref_dir\t/private/root/GRCh38_GRCm39\n"
                              "feature_backend\tont\ngene_assign_mapq\t30\nexp_cells\t2000\n"
                              "singlet_threshold\t0.9\n",
        })
        for text in ["run-context", "Run settings", "Mixed species", "/private/root",
                     "GRCh38_GRCm39", "ONT assignment", "Gene MAPQ", "Expected cells", "Glycine enabled"]:
            self.assertNotIn(text, body)
        self.assertIn("Median genes per cell", body)
        self.assertIn("before Glycine filtering", body)

    def test_per_end_counts_and_example_banner_are_omitted(self):
        body, data = self.render(barcode=True, custom={
            "parameters-tsv": "Parameter\tValue\nexample_data\tsynthetic\nref_dir\t/example/GRCh38\n"
        })
        self.assertNotIn("Reference GRCh38", body)
        self.assertNotIn("Single species", body)
        self.assertNotIn("Supplied full-length reads", body)
        self.assertIn("Barcode-valid", data["readSummary"]["labels"])
        for text in ["Synthetic example", "simulated counts and coordinates", "Barcode validity by end",
                     "3′ only", "5′ only", "Both ends", "Neither end", "exactly one valid end"]:
            self.assertNotIn(text, body)
        for script in ("run_all.sh", "run_all_mixed_species.sh"):
            qc_args, report_args = (ROOT / script).read_text().split("BUILD_REPORT_ARGS=(", 1)
            self.assertIn('--barcode-validity-tsv "${BARCODE_VALIDITY_SUMMARY}"', qc_args)
            self.assertNotIn("--barcode-validity-tsv", report_args)

    def test_mapping_rates_use_only_primary_mapped_and_unmapped_counts(self):
        for mode in ("light", "skip_glycine"):
            with self.subTest(mode=mode):
                body, _ = self.render(mode, custom={
                    "report-metrics-tsv": "Section\tMetric\tValue\nExperiment summary\tInput reads\t2000\n"
                                          "Read assignment summary\tFull length\t1600\n",
                    "rna-qc-metrics-tsv": "Metric\tValue\nInput reads\t2000\nPass reads\t1600\n"
                                          "Mapped\t900\nUnmapped\t300\nSupplementary\t50\n"
                                          "Aligned BAM reads\t910\nAligned BAM records\t1250\n",
                })
                help_text = body.split('id="mapping-detail"', 1)[1].split("</dl>", 1)[0]
                for term in ["primary", "secondary", "supplementary", "Mapped + Unmapped",
                             "900 ÷ 1,200 = 75.00%", "300 ÷ 1,200 = 25.00%"]:
                    self.assertIn(term, help_text)
                self.assertRegex(body, r"Mapping rate</td>\s*<td[^>]*>75.00%</td>")
                self.assertRegex(body, r"Unmapped rate</td>\s*<td[^>]*>25.00%</td>")
                self.assertNotIn("Aligned BAM reads / total reads", body)
                self.assertNotIn("Unmapped / total reads", body)
                self.assertRegex(body, r"Full length</td>\s*<td[^>]*>1,600</td>\s*<td[^>]*>80.00%</td>")

    def test_mapping_rates_distinguish_zero_from_missing_counts(self):
        for mapped, unmapped, rates in [
            (0, 4, ("0.00%", "100.00%")),
            (4, 0, ("100.00%", "0.00%")),
            (0, 0, ("NA", "NA")),
            ("NA", 4, ("NA", "NA")),
            (4, "NA", ("NA", "NA")),
        ]:
            with self.subTest(mapped=mapped, unmapped=unmapped):
                body, _ = self.render(custom={
                    "report-metrics-tsv": "Section\tMetric\tValue\n",
                    "rna-qc-metrics-tsv": "Metric\tValue\nInput reads\t24\nAligned BAM reads\t17\n"
                                          f"Mapped\t{mapped}\nUnmapped\t{unmapped}\n",
                })
                for label, rate in zip(("Mapping rate", "Unmapped rate"), rates):
                    self.assertRegex(body, rf"{label}</td>\s*<td[^>]*>{rate}</td>")
                help_text = body.split('id="mapping-detail"', 1)[1].split("</dl>", 1)[0]
                if rates[0] == "NA":
                    self.assertNotIn(" ÷ ", help_text)
                else:
                    self.assertIn("0 ÷ 4 = 0.00%", help_text)

    def test_mapping_counts_must_come_from_one_table_and_cannot_be_percentages(self):
        for rows in ("Mapped\t900\n", "Unmapped\t10\n", "Mapped\t90%\nUnmapped\t10%\n"):
            with self.subTest(rows=rows):
                body, _ = self.render(custom={"rna-qc-metrics-tsv": "Metric\tValue\n" + rows})
                for metric in ("Mapping rate", "Unmapped rate"):
                    self.assertRegex(body, rf"{metric}</td>\s*<td[^>]*>NA</td>")
                self.assertNotIn("For this sample,", body)
        body, _ = self.render(custom={"rna-qc-metrics-tsv": "Metric\tValue\nInput reads\t24\n"})
        self.assertIn("24 ÷ 24 = 100.00%", body)

    def test_report_finds_sibling_metrics_module_in_safe_path_mode(self):
        with patch.dict(os.environ, PYTHONSAFEPATH="1"):
            body, _ = self.render()
        self.assertIn("24 ÷ 24 = 100.00%", body)


if __name__ == "__main__":
    unittest.main()
