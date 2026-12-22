"""Run selection checks for the dashboard and CSV."""
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import postprocess


class RunSelectionTests(unittest.TestCase):
    def test_identical_geometries_are_independent_across_cases(self):
        with tempfile.TemporaryDirectory() as work:
            outputs = Path(work) / "outputs"
            for number, cycles in ((1, 50), (1, 100), (2, 25), (3, 200)):
                directory = outputs / f"payload{number}_Ra47.5_d05.0_Rb47.5_1e5x{cycles}"
                directory.mkdir(parents=True)
                (directory / f"statepoint.{cycles}.h5").touch()
                (directory / f"statepoint.{cycles}.html").touch()

            def read(path, *, include_geometry):
                return dict(batches=int(path.name.split(".")[1]), particles=100000,
                            mean=0.01, se=0.001, runtime=1)

            with patch.object(postprocess, "read_results", side_effect=read) as reader:
                rows, skipped = postprocess.collect_results(outputs)
                self.assertEqual(skipped, [])
                self.assertEqual([(r["case"], r["n_cycles"]) for r in rows], [(1, 100), (2, 25)])
                self.assertEqual(reader.call_count, 3)
                reader.reset_mock()
                filtered, _ = postprocess.collect_results(outputs, [2])
                self.assertEqual(filtered, rows[1:])
                self.assertIn("outputs/payload2_", filtered[0]["report"])
                reader.assert_called_once()

    def test_highest_valid_history_count_per_geometry(self):
        with tempfile.TemporaryDirectory() as work:
            outputs = Path(work)
            # The particle count in the directory label can be rounded.
            def add(geometry, label, cycles):
                directory = outputs / f"payload_{geometry}_{label}x{cycles}"
                directory.mkdir()
                (directory / f"statepoint.{cycles}.h5").touch()
                return directory.name

            add("Ra40_d20_Rb40", "1e4", 10)
            winner = add("Ra40_d20_Rb40", "2e3", 50)
            other = add("Ra30_d20_Rb50", "1e3", 20)
            (outputs / "payload_Ra40_d20_Rb40_1e8x100").mkdir()

            def read(path, *, include_geometry):
                batches = int(path.name.split(".")[1])
                particles = {10: 10000, 50: 2001, 20: 1000}[batches]
                return dict(batches=batches, particles=particles, mean=batches/100,
                            se=0.01, runtime=1)

            with patch.object(postprocess, "read_results", side_effect=read):
                rows, skipped = postprocess.collect_results(outputs)
            self.assertEqual([row["run_name"] for row in rows], [other, winner])
            self.assertEqual([row["case"] for row in rows], [1, 1])
            self.assertEqual(rows[1]["n_histories"], 100050)
            self.assertEqual(rows[1]["current"], 0.5)
            self.assertEqual(len(skipped), 1)
            self.assertIn("missing statepoint", skipped[0])
