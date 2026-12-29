"""Check the final HTML and plotted values, including absent and zero results."""
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIXTURES = ROOT / "tests/fixtures/workflows/single/oracles"
GENERATOR = ROOT / "scripts/build_report.py"


class ReportDetails(unittest.TestCase):
    def render(self, mode="skip_glycine", *, custom=None, barcode=False):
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
            args = [sys.executable, str(GENERATOR), "--skip-glycine", "--sample-id", "test",
                    "--output-html", str(out)]
            for key, path in inputs.items():
                args.extend(["--" + key, str(path)])
            subprocess.run(args, check=True, capture_output=True, text=True)
            doc = out.read_text().split('<div class="content-wrapper">', 1)[1]
            payload, _ = json.JSONDecoder().raw_decode(doc.split("const payload = ", 1)[1])
            return doc.split("const payload = ", 1)[0], payload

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

    def test_run_parameters_do_not_leak_paths(self):
        body, _ = self.render(custom={"parameters-tsv": "Parameter\tValue\nref_dir\t/private/root/demo<ref>\n"})
        self.assertNotIn("/private/root", body)
        self.assertIn("demo&lt;ref&gt;", body)

    def test_barcode_counts_use_their_own_denominator(self):
        for script in ("run_all.sh", "run_all_mixed_species.sh"):
            source = (ROOT / script).read_text().split("BUILD_REPORT_ARGS=(", 1)[1]
            self.assertIn('--barcode-validity-tsv "${BARCODE_VALIDITY_SUMMARY}"', source)
        body, _ = self.render(barcode=True, custom={
            "barcode-validity-tsv": "total_rows\tvalid_any_n\tonly_3p_n\tonly_5p_n\tboth_n\tneither_n\n"
                                   "20\t15\t3\t4\t8\t5\n"
        })
        for label in ["Barcode validity by end", "3′ only", "5′ only", "Both ends",
                      "Neither end", "40.00%", "25.00%", "15.00%", "20.00%", "35.00%", "75.00%"]:
            self.assertIn(label, body)


if __name__ == "__main__":
    unittest.main()
