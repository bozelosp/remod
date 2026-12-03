import json
import math
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import cohort_reports
from cohort_reports import publish_reports, report_snapshot
from json_stats import summarize_statistics
from plot_statistics import _aggregate_source, _file_source, _output_slug
from remod_engine import analyze_text


class CohortReportTests(unittest.TestCase):
    def test_concurrent_publications_retries_and_pinned_paths(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            def publish(i):
                name = f"cell-{i}.swc"
                return publish_reports(root, {name: {}}, {"files": [name]})
            with ThreadPoolExecutor(max_workers=4) as pool:
                snapshots = list(pool.map(publish, range(8)))
            for i, snapshot in enumerate(snapshots):
                names = list(json.loads((snapshot / "results.json").read_text()))
                self.assertEqual(names, [f"cell-{i}.swc"])
                self.assertEqual(names, json.loads((snapshot / "summary.json").read_text())["files"])
            self.assertIn(report_snapshot(root), snapshots)
            self.assertEqual(publish(0), snapshots[0])
            self.assertEqual((root / "results.json").resolve().parent, snapshots[0].resolve())
            self.assertEqual((root / "summary.json").resolve().parent, snapshots[0].resolve())

    def test_failed_upgrade_keeps_previous_reports_and_retries_safely(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            old = {"results.json": '{"old":{}}', "summary.json": '{"files":["old"]}'}
            for name, text in old.items():
                (root / name).write_text(text)
            point_to = cohort_reports._point_to
            def interrupt(path, target):
                if path.name == "summary.json":
                    raise OSError("interrupted while installing aliases")
                point_to(path, target)
            with patch.object(cohort_reports, "_point_to", interrupt), self.assertRaises(OSError):
                publish_reports(root, {"new": {}}, {"files": ["new"]})
            old_run = report_snapshot(root)
            for name, text in old.items():
                self.assertEqual((root / name).read_text(), text)
            new_run = publish_reports(root, {"new": {}}, {"files": ["new"]})
            self.assertEqual(report_snapshot(root), new_run)
            for name, text in old.items():
                self.assertEqual((old_run / name).read_text(), text)
            with patch.object(cohort_reports, "_point_to", side_effect=OSError("interrupted at publish")), self.assertRaises(OSError):
                publish_reports(root, {"next": {}}, {"files": ["next"]})
            self.assertEqual(report_snapshot(root), new_run)

    def test_interrupted_first_publication_can_be_retried(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            point_to = cohort_reports._point_to
            def interrupt(path, target):
                if path.name == cohort_reports._CURRENT:
                    raise OSError("interrupted before first publication")
                point_to(path, target)
            with patch.object(cohort_reports, "_point_to", interrupt), self.assertRaises(OSError):
                publish_reports(root, {"a": {}}, {"files": ["a"]})
            self.assertTrue((root / "results.json").is_symlink())
            self.assertFalse((root / "results.json").exists())
            saved = publish_reports(root, {"b": {}}, {"files": ["b"]})
            self.assertEqual(report_snapshot(root), saved)
            self.assertEqual(list(json.loads((root / "results.json").read_text())), ["b"])
            self.assertEqual(json.loads((root / "summary.json").read_text())["files"], ["b"])

    def test_large_results_can_be_plotted_without_relaxing_swc_limits(self):
        from remod.cli import _read_text
        from remod.model import MAX_SWC_BYTES
        with TemporaryDirectory() as tmp:
            snapshot = publish_reports(Path(tmp), {"one.swc": {"all_total_length": 12, "padding": "x" * MAX_SWC_BYTES}}, {})
            path = snapshot / "results.json"
            self.assertGreater(path.stat().st_size, MAX_SWC_BYTES)
            self.assertEqual(_file_source(path, "one.swc").scalar("all_total_length").mean, 12)
            with self.assertRaises(ValueError):
                _read_text(path)

    def test_publication_rejects_unmanaged_report_links(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            unrelated = root / "research.json"
            unrelated.write_text('{"keep": true}')
            (root / "results.json").symlink_to(unrelated)
            with self.assertRaisesRegex(ValueError, "unmanaged"):
                publish_reports(root, {"a": {}}, {})
            self.assertEqual(unrelated.read_text(), '{"keep": true}')
            self.assertFalse((root / "summary.json").exists())

    def test_measurement_eligibility_survives_aggregation_and_plotting(self):
        soma = analyze_text("1 1 0 0 0 1 -1")["statistics"]
        basal = analyze_text("1 1 0 0 0 1 -1\n2 3 10 0 0 1 1")["statistics"]
        results = {"soma.swc": soma, "basal.swc": basal}
        summary = summarize_statistics(results)
        for key in ("all_arbor_total_length", "all_arbor_total_area", "all_arbor_total_volume"):
            self.assertEqual(summary["scalar_metrics"][key], {"mean": basal[key], "standard_deviation": 0, "sample_count": 1})
        self.assertEqual(summary["distribution_sample_counts"]["sholl_apical_length"], 1)
        with TemporaryDirectory() as tmp:
            snapshot = publish_reports(Path(tmp), results, summary)
            aggregate = _aggregate_source(snapshot / "summary.json")
            self.assertEqual(aggregate.scalar("all_total_length").sample_count, 1)
            self.assertEqual(aggregate.series("sholl_all_length")[0][1].sample_count, 1)
            self.assertNotIn("mean across 2", aggregate.note)
            single = _file_source(snapshot / "results.json", "soma.swc")
            self.assertTrue(math.isnan(single.scalar("all_total_length").mean))
            self.assertEqual(single.series("sholl_all_length"), [])

    def test_plot_names_distinguish_punctuation_case_and_unicode(self):
        names = ("cell-1.swc", "cell_1.swc", "CELL-1.swc", "细胞.swc", "νευρώνας.swc", "aggregate.swc")
        self.assertEqual(len({_output_slug(name) for name in names}), len(names))
        self.assertNotEqual(_output_slug("aggregate.swc"), "aggregate")
