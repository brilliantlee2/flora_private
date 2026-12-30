import importlib.util
import io
import tempfile
import unittest
from contextlib import redirect_stderr
from pathlib import Path


SPEC = importlib.util.spec_from_file_location(
    "build_report", Path(__file__).resolve().parents[1] / "scripts" / "build_report.py"
)
report = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(report)


class BarnyardReportDetailsTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.directory = Path(tmp.name)
        self.summary = self.write_table(
            "barnyard_summary.tsv",
            total_cells=2,
            human_singlet_cells=1,
            mouse_singlet_cells=1,
            mixed_cells=0,
            unclassified_cells=0,
            cross_species_doublet_rate_among_classified=0,
        )
        self.cells = self.directory / "barnyard_per_cell.tsv"
        self.cells.write_text(
            "cell_id\tassignment\tumi_human\tumi_mouse\tumi_total\n"
            "a\thuman_singlet\t9800\t100\t10000\n"
            "b\tmouse_singlet\t50\t4900\t5000\n",
            encoding="utf-8",
        )

    def write_table(self, name, **metrics):
        path = self.directory / name
        path.write_text(
            "metric\tvalue\n" + "".join(f"{k}\t{v}\n" for k, v in metrics.items()),
            encoding="utf-8",
        )
        return path

    def render(self, **kwargs):
        payload = report.barnyard_payload(self.summary, self.cells, **kwargs)
        self.assertEqual(len(payload["summaryRows"]), 6)
        return report.barnyard_report_section(payload)

    def test_filter_and_purity_files_augment_the_six_main_metrics(self):
        self.write_table(
            "barnyard_filter_summary.tsv",
            ambient_filter_enabled=True,
            ambient_umi_threshold_each_species=1250,
            cells_before_ambient_filter=1102,
            cells_removed_by_ambient_filter=1100,
            cells_after_ambient_filter=2,
        )
        self.write_table(
            "barnyard_overall_purity.tsv",
            human_mean_purity=0.989,
            mouse_mean_purity=0.975,
            overall_purity=0.9813,
        )
        section = self.render()
        self.assertIn("1,250", section)
        self.assertIn("1,102", section)
        self.assertIn("1,100", section)
        self.assertIn("98.90%", section)
        self.assertIn("97.50%", section)
        self.assertIn("98.13%", section)
        self.assertLess(section.index('id="barnyard-umi"'), section.index("barnyard-details"))

    def test_quantiles_use_the_summary_even_when_plot_data_are_incomplete(self):
        with self.summary.open("a", encoding="utf-8") as handle:
            handle.write(
                "human_singlet_mouse_fraction_median\t0.003\n"
                "human_singlet_mouse_fraction_p95\t0.015\n"
                "mouse_singlet_human_fraction_median\t0.005\n"
                "mouse_singlet_human_fraction_p95\t0.021\n"
            )
        section = self.render()
        for expected in ("0.30%", "1.50%", "0.50%", "2.10%", "95th percentile"):
            self.assertIn(expected, section)

    def test_actual_singlet_threshold_and_disabled_filter(self):
        self.write_table(
            "barnyard_filter_summary.tsv",
            ambient_filter_enabled=False,
            ambient_umi_threshold_each_species=0,
        )
        section = self.render(singlet_threshold="0.935")
        self.assertIn("93.50%", section)
        self.assertIn("Ambient filtering was disabled", section)
        self.assertNotIn("1,000 UMIs", section)

    def test_chinese_barnyard_includes_actual_thresholds_and_sampling_counts(self):
        self.write_table("barnyard_filter_summary.tsv", ambient_umi_threshold_each_species=1250)
        chinese = report.ReportTranslations()
        chinese.feed(self.render(singlet_threshold="0.935"))
        chinese.close()
        self.assertEqual(chinese.translations["Cross-species doublet rate"], "跨物种双细胞率")
        for value in ("93.50%", "1,250", "100,000", "25,000"):
            self.assertTrue(any(value in zh for zh in chinese.translations.values()), value)

    def test_legacy_inputs_keep_help_without_assuming_defaults(self):
        section = self.render()
        self.assertNotIn("barnyard-details", section)
        self.assertNotIn("90.00%", section)
        self.assertIn("other UMIs", section)
        self.assertIn("same-species doublets", section)
        self.assertIn("<dt>Unclassified cells</dt>", section)

    def test_no_classified_cells_yields_an_expected_blank_rate(self):
        self.write_table(
            "barnyard_summary.tsv",
            total_cells=0,
            human_singlet_cells=0,
            mouse_singlet_cells=0,
            mixed_cells=0,
            unclassified_cells=0,
            cross_species_doublet_rate_among_classified="",
        )
        stderr = io.StringIO()
        with redirect_stderr(stderr):
            rows = report.barnyard_summary_rows(self.summary)
        self.assertEqual(rows[-1]["Value"], "NA")
        self.assertEqual(stderr.getvalue(), "")

    def test_invalid_optional_data_do_not_replace_unknowns_with_zero_or_break_plot(self):
        self.write_table("barnyard_filter_summary.tsv", ambient_umi_threshold_each_species=-1)
        self.write_table(
            "barnyard_overall_purity.tsv", human_mean_purity=1.01, mouse_mean_purity="", overall_purity=0
        )
        with redirect_stderr(io.StringIO()):
            section = self.render(singlet_threshold="<bad>")
        self.assertNotIn("101.00%", section)
        self.assertNotIn("<bad>", section)
        self.assertNotIn("-1 UMIs", section)
        self.assertGreaterEqual(section.count(">NA<"), 2)
        self.assertIn(">0.00%<", section)
        self.assertIn('id="barnyard-umi"', section)


if __name__ == "__main__":
    unittest.main()
