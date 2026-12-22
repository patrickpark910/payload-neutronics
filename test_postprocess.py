"""Run selection checks for the dashboard and CSV."""
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import postprocess


class RunSelectionTests(unittest.TestCase):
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
            self.assertEqual(rows[1]["n_histories"], 100050)
            self.assertEqual(rows[1]["current"], 0.5)
            self.assertEqual(len(skipped), 1)
            self.assertIn("missing statepoint", skipped[0])
