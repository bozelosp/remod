"""Contracts shared by the historical tables, command line and Studio study runner."""

from contextlib import redirect_stdout
import csv
from io import StringIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from remod_cli import main
from study_runner import digest, load_study, paired_csv, reference, reference_swc, run_study
from swc_parser import parse_swc_text


BLA_CELL = "N-1-1-2-3-R.CNG"
SIMPLE = "1 1 0 0 0 2 -1\n2 3 2 0 0 1 1\n3 3 4 0 0 1 2\n"


class ReferenceStudyTests(unittest.TestCase):
    def test_six_archived_effects_and_rosters(self):
        for name, count in (("ca3", 25), ("bla", 26)):
            study = reference(load_study(name))
            self.assertEqual(len(study["cells"]), count)
            for key, pair in study["reference_table"].items():
                self.assertEqual(pair["n"], count)
                self.assertAlmostEqual(pair["change_pct"], study["endpoints"][key]["printed_change_pct"], delta=.017)
            for cell, entry in study["cells"].items():
                self.assertEqual(digest(reference_swc(study, cell)), entry["control_file"]["sha256"])
                if name == "bla":
                    self.assertEqual(digest(reference_swc(study, cell, "archived")), entry["archived_file"]["sha256"])
        self.assertEqual(study["recipes"]["published"]["steps"][1]["amount"], 70)
        self.assertEqual(study["recipes"]["archived"]["steps"][1]["amount"], 77)
        self.assertEqual(sum(row["source_condition"] == "Knockout" for row in study["cells"].values()), 16)
        ca3 = reference(load_study("ca3"))
        bound = ca3["apical_fork_loss_bound"]
        self.assertEqual((bound["selected_tips"], bound["forks"]), (135, 761))
        with self.assertRaisesRegex(ValueError, "archived measurements only"):
            reference_swc(ca3, "l71.CNG", "archived")

    def test_historical_pruning_bound_is_independent_of_fork_counts(self):
        study = reference(load_study("ca3"))
        self.assertEqual(study["archived_apical_tips"], {
            "before": 797, "after": 548, "single_pass_bound": 135, "two_pass_bound": 261,
            "cells_exceeding_single_pass": 25, "cells_exceeding_two_pass": 0,
        })
        extra = study["recipes"]["batch_2015"]["steps"]
        self.assertEqual(extra[1], {"who": "random_apical", "action": "remove", "random_ratio": 19})
        self.assertEqual(extra[:1] + extra[2:], study["recipes"]["published"]["steps"])

    def test_benchmark_detects_a_changed_target_even_with_identical_morphometrics(self):
        from study_benchmark import cell_differences
        row = {"status": "complete", "input_sha256": "source", "before": {"all_forks": 2},
               "after": {"all_forks": 1}, "steps": [{"seed": 7, "selected_ids": [5]}]}
        source = {"input_sha256": "source", "before": {"all_forks": 2}}
        expected = {"status": "complete", "after": {"all_forks": 1}, "steps": [{"seed": 7, "selected_ids": [8]}]}
        self.assertEqual(cell_differences(row, expected, source, lambda a, b: a == b), ["step 1 selected_ids"])

    def test_reselection_uses_edited_geometry_and_identity_is_stable(self):
        study = load_study("bla")
        full = run_study(study, cells=[BLA_CELL, "N-10-1-3-4-L.CNG"])
        reversed_rows = run_study(study, cells=["N-10-1-3-4-L.CNG", BLA_CELL])
        self.assertEqual(full, reversed_rows)
        row = run_study(study, cells=[BLA_CELL], include_swc=True)["cells"][0]
        self.assertEqual(row["steps"], full["cells"][0]["steps"])
        first, second = row["steps"]
        self.assertEqual((first["eligible"], second["eligible"]), (20, 22))
        for step in (first, second):
            self.assertEqual(len(step["eligible_ids"]), step["eligible"])
            self.assertTrue(set(step["selected_ids"]) <= set(step["eligible_ids"]))
        self.assertEqual((len(first["selected_ids"]), len(second["selected_ids"])), (2, 4))
        self.assertEqual(first["input_sha256"], digest(row["swc"]["before"]))
        self.assertEqual(second["input_sha256"], first["output_sha256"])
        self.assertEqual(second["output_sha256"], digest(row["swc"]["after"]))
        archived = run_study(study, recipe="archived", cells=[BLA_CELL])["cells"][0]
        self.assertEqual(first, archived["steps"][0])
        self.assertEqual(second["selected_ids"], archived["steps"][1]["selected_ids"])
        self.assertGreater(archived["after"]["all_length"], row["after"]["all_length"])

    def test_failed_tip_on_its_exact_input_is_outside_paired_summary(self):
        report = run_study(load_study("bla"), cells=[BLA_CELL], seed=2, include_swc=True)
        row = report["cells"][0]
        self.assertEqual((report["attempted"], report["completed"], report["failed"]), (1, 0, 1))
        self.assertEqual(report["paired"]["all_length"]["n"], 0)
        self.assertIsNone(report["paired"]["all_length"]["change_pct"])
        self.assertNotIn("after", row)
        stage = row["steps"][row["failed_step"] - 1]
        failed = stage["failed_segment_id"]
        self.assertEqual(failed, 290)
        self.assertIn(failed, stage["selected_ids"])
        self.assertIn(failed, parse_swc_text(row["swc"]["failed_step_input"]).all_terminal)
        self.assertEqual(digest(row["swc"]["failed_step_input"]), stage["input_sha256"])
        geometry = stage["failed_growth"]
        self.assertEqual(geometry["inward_attempts"], geometry["attempts"])
        self.assertGreater(geometry["soma_distance"], 0)

    def test_radial_eligibility_and_real_zero_after_removal(self):
        inputs = {"=short": SIMPLE, "long": SIMPLE.replace("3 3 4 ", "3 3 44 "), "invalid": "unreadable"}
        steps = [{"who": "all_terminal", "action": "remove"}]
        report = run_study(load_study("bla"), custom_steps=steps, inputs=inputs, radial=True)
        self.assertEqual((report["completed"], report["failed"], report["radial"]["eligible_pairs"]), (2, 1, 2))
        length = report["paired"]["all_length"]
        self.assertEqual((length["n"], length["before"]["mean"], length["after"]["mean"], length["change_pct"]), (2, 24, 0, -100))
        self.assertIsNone(report["paired"]["all_forks"]["change_pct"])
        outer = report["radial"]["shells"]["all_length"][60]
        self.assertEqual((outer["n"], outer["before"]["mean"], outer["after"]["mean"]), (2, 2, 0))
        rows = list(csv.DictReader(StringIO(paired_csv(report))))
        self.assertEqual((rows[0]["cell"], rows[0]["delta"]), ("'=short", "-4.0"))
        self.assertEqual(next(row for row in rows if row["cell"] == "invalid")["after"], "")

    def test_cli_partial_result_and_custom_directory(self):
        with TemporaryDirectory() as directory:
            folder = Path(directory)
            (folder / "test.swc").write_text(SIMPLE)
            (folder / "empty.swc").write_text("")
            recipe = folder / "recipe.json"
            recipe.write_text(json.dumps([{"who": "all_terminal", "action": "shrink", "amount": 50}]))
            output = folder / "result.json"
            with redirect_stdout(StringIO()):
                code = main(["study", "run", "bla", "--input-dir", directory, "--recipe-file", str(recipe), "--output", str(output)])
            result = json.loads(output.read_text())
            self.assertEqual((code, result["recipe"], result["source"], result["failed"]), (1, "custom", "user", 1))
            self.assertEqual(result["paired"]["all_length"]["change_pct"], -50)
        with self.assertRaisesRegex(ValueError, "step 1"):
            run_study(load_study("bla"), custom_steps=[{"who": "random_all", "action": "extend", "amount": True}])
