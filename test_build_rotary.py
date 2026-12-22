"""Regression checks for the dashboard-to-slide-rule calibration."""
import contextlib
import io
import json
import math
from pathlib import Path
import tempfile
import unittest

import build_rotary as rule


class RotaryTests(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.path = Path(work.name) / "results.csv"

    def cases(self, rows):
        self.path.write_text("Ra,d,Rb,current,n_histories,current_rse_pct\n" + rows)
        return rule.read_cases(self.path)

    def test_dashboard_example(self):
        (case,), _ = self.cases("42.5,15,42.5,0.0000149,10000000,7.95\n")
        self.assertAlmostEqual(case.signal, 1.49)

    def test_one_unweighted_fit_smooths_individual_points(self):
        # Residuals sum to zero and have zero covariance with thickness.
        cases, _ = self.cases("".join(
            f"{50-d/2},{d},{50-d/2},{math.exp(3-0.1*d+residual)/100000},{n},5\n"
            for d, residual, n in [(0, -.25, 100), (25, .5, 20000), (50, -.25, 3000)]
        ))
        fit = rule.ExponentialFit.from_cases(cases)
        self.assertAlmostEqual(fit.intercept, 3)
        self.assertAlmostEqual(fit.slope, -.1)
        self.assertAlmostEqual(fit.r2, 12.5/(12.5+.375))
        self.assertAlmostEqual(fit.seconds(25), 16/math.e)
        self.assertNotAlmostEqual(fit.seconds(25), 16/cases[1].signal**2)

    def test_particle_cycle_product_overrides_stale_total(self):
        self.path.write_text(
            "Ra,d,Rb,current,n_particles,n_cycles,n_histories\n"
            "40,20,40,1e-6,1000,10,99999\n"
            "40,20,40,2e-6,500,30,15000\n"
        )
        (case,), _ = rule.read_cases(self.path)
        self.assertEqual(case.histories, 15000)
        self.assertAlmostEqual(case.signal, 2e-6 * rule.SOURCE)

    def test_case_selection_from_run_name_and_validation(self):
        self.path.write_text(
            "run_name,Ra,d,Rb,current,n_histories\n"
            "payload_Ra40_d20_Rb40_1e3x10,40,20,40,1e-6,10000\n"
            "payload2_Ra90_d20_Rb90_1e3x10,90,20,90,2e-6,10000\n"
        )
        (case,), _ = rule.read_cases(self.path, [2])
        self.assertEqual(case.case_id, 2)
        self.assertAlmostEqual(case.signal, 2e-6 * rule.SOURCE)
        for number in (1, 3):
            self.path.write_text(
                "case,run_name,Ra,d,Rb,current,n_histories\n"
                f"{number},payload2_Ra90_d20_Rb90_1e3x10,90,20,90,2e-6,10000\n"
            )
            with self.assertRaisesRegex(ValueError, "line 2"):
                rule.read_cases(self.path)

    def test_two_rules_keep_separate_calibrations_notes_and_pdf_links(self):
        self.path.write_text(
            "case,Ra,d,Rb,current,n_histories\n"
            "2,90,20,90,2e-6,100\n"
            "1,50,0,50,1e-4,100\n"
            "2,100,0,100,6e-5,100\n"
            "1,40,20,40,1e-6,500\n"
            "2,90,20,90,3e-6,200\n"
        )
        out = self.path.parent / "both"
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            rule.build(self.path, out)
        for number, suffix, current in ((1, "", 1e-6), (2, "-case2", 3e-6)):
            name = "neutron-slide-rule" + suffix
            html = (out / f"{name}.html").read_text()
            data, _ = json.JSONDecoder().raw_decode(html.split("const data=", 1)[1])
            self.assertEqual(data["case"], number)
            fit = data["fit"]
            self.assertEqual(fit["count"], 2)
            self.assertAlmostEqual(math.exp(fit["intercept"]+20*fit["slope"]), current * rule.SOURCE)
            self.assertEqual(data["span"], 100*number)
            self.assertEqual(data["limit"], 50 if number == 1 else 70)
            self.assertTrue(any(f"({data['span']} − d)/2" in row[2] for row in data["plate"]))
            self.assertEqual(len(data["notes"]), 1 if number == 2 else 0)
            self.assertIn(f'href="{name}.pdf"', html)
            self.assertTrue((out / f"{name}.pdf").read_bytes().startswith(b"%PDF"))

    def test_repeats_unlinked_zero_and_flat_fit(self):
        cases, notes = self.cases(
            "35,30,35,1e-7,100,12\n"
            "35,30,35,2e-7,200,11\n"
            "35,30,35,3e-7,200,10\n"
            "32.5,35,32.5,2e-7,100,9\n"
            "29,40,31,1e-7,100,8\n"
            "25,50,25,0,100,\n"
        )
        self.assertEqual([c.d for c in cases], [30, 35])
        self.assertEqual(cases[0].rse, 11)
        self.assertEqual(len(notes), 4)
        with self.assertRaisesRegex(ValueError, "flat fit"):
            rule.ExponentialFit.from_cases(cases)

    def test_case_2_extrapolation_and_input_limits(self):
        self.path.write_text(
            "case,Ra,d,Rb,current,n_histories\n"
            "2,100,0,100,1e-4,100\n"
            "2,40,20,40,1e-4,100\n"    # wrong span
            "2,67.5,65,67.5,1e-9,100\n"
            "2,65,70,65,0,100\n"
            "2,62.5,75,62.5,1e-6,100\n"  # outside scale
        )
        cases, notes = rule.read_cases(self.path, [2])
        self.assertEqual(len(notes), 3)
        fit = rule.ExponentialFit.from_cases(cases)
        self.assertEqual((fit.lo, fit.hi, fit.geometry.limit), (0, 65, 70))
        self.assertAlmostEqual(fit.slope, math.log(1e-5)/65)
        self.assertAlmostEqual(fit.seconds(70)/fit.seconds(65), math.exp(-10*fit.slope))
        self.assertIn("Above 65 cm extrapolated", [row[2] for row in fit.plate()])
        self.check_ticks(fit)

    def test_extended_time_scale(self):
        cases, _ = self.cases("50,0,50,0.001,100,2\n25,50,25,1e-10,1000,40\n")
        fit = rule.ExponentialFit.from_cases(cases)
        scale = rule.Scale.for_fit(fit)
        ticks = list(rule.time_ticks(scale))
        self.assertEqual(sorted(ticks), ticks)
        for d in (0, 12.5, 50):
            for rate in (rule.BG_MIN, 1, 5, rule.BG_MAX):
                t = fit.seconds(d)*rate
                self.assertLessEqual(ticks[0][0], t)
                self.assertGreaterEqual(ticks[-1][0], t)
                self.assertAlmostEqual(scale.angle(t), scale.angle(fit.seconds(d)) + scale.pitch*math.log10(rate))
                self.assertTrue(-128 <= scale.angle(t) <= 202)

    def check_ticks(self, fit):
        scale = rule.Scale.for_fit(fit)
        marks = list(rule.thickness_ticks(fit, scale))
        self.assertEqual([d for d, _ in marks], [i/2 for i in range(fit.geometry.limit*2+1)])
        delta = marks[1][1] - marks[0][1]
        self.assertGreater(delta, 0)
        for i, (d, angle) in enumerate(marks):
            self.assertAlmostEqual(angle, marks[0][1]+delta*i)
            self.assertAlmostEqual(angle, scale.angle(fit.seconds(d)))
            self.assertLessEqual(scale.angle(fit.seconds(d)*rule.BG_MAX), 202)
            self.assertGreaterEqual(scale.angle(fit.seconds(d)*rule.BG_MIN), -128)

    def test_thickness_subdivisions(self):
        cases, _ = self.cases(
            "45,10,45,4e-5,100,5\n"
            "42.5,15,42.5,1e-5,100,8\n"
            "40,20,40,1e-5,100,9\n"
        )
        self.check_ticks(rule.ExponentialFit.from_cases(cases))

    def test_new_run_reaches_viewer_and_pdf(self):
        self.cases("43.75,12.5,43.75,2e-5,500000,3\n25,50,25,1e-7,500000,8\n")
        out = self.path.parent / "new"
        with contextlib.redirect_stdout(io.StringIO()):
            rule.build(self.path, out)
        html = (out / "neutron-slide-rule.html").read_text()
        data, _ = json.JSONDecoder().raw_decode(html.split("const data=", 1)[1])
        self.assertEqual(data["fit"]["lo"], 12.5)
        self.assertEqual(data["fit"]["hi"], 50)
        self.assertEqual(data["source"], 100_000)
        self.assertEqual(data["bgMin"], 0.001)
        self.assertEqual(data["bgMax"], 10)
        self.assertEqual(data["plate"][0], list(rule.FRONT_PLATE[0]))
        self.assertIn("BPOLY THICKNESS [CM]", html)
        for layer in ("fixed", "disc", "arm", "sheet2-disc"):
            self.assertIn(f'id="{layer}"', html)
        self.assertTrue((out / "neutron-slide-rule.pdf").read_bytes().startswith(b"%PDF"))

    def test_no_calibration(self):
        cases, _ = self.cases("25,50,25,1e-7,100,2\n")
        with self.assertRaisesRegex(ValueError, "two distinct thicknesses"):
            rule.ExponentialFit.from_cases(cases)
        with self.assertRaisesRegex(ValueError, "No positive currents"):
            self.cases("25,50,25,0,100,\n")
        with self.assertRaisesRegex(ValueError, "line 2"):
            self.cases("25,50,25,nan,100,\n")


if __name__ == "__main__":
    unittest.main()
