"""Build dashboard.html and figures/results.csv from completed OpenMC cases.

By default include payload1_ and payload2_ runs. Older payload_ runs belong to
case 1. Run with the same Python environment as main.py, plus Plotly.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import re
import sys

from plotly.offline import get_plotlyjs

from python.source import BG_MIN, BG_MAX, SOURCE_RATE
from python.visualize_statepoint import read_results

ROOT = Path(__file__).resolve().parent
# Older names have unpadded dimensions. The particle label can be rounded,
# so read the actual particle count from the statepoint.
NUMBER = r"-?\d+(?:\.\d+)?(?:e[+-]?\d+)?"
RUN = re.compile(
    rf"payload(?P<case>[12]?)_Ra(?P<Ra>{NUMBER})_d(?P<d>{NUMBER})"
    rf"_Rb(?P<Rb>{NUMBER})_{NUMBER}x(?P<cycles>\d+)"
)
COLUMNS = (
    "run_name", "case", "Ra", "d", "Rb", "R_total", "n_particles", "n_cycles",
    "n_histories", "current", "current_std", "current_rse_pct",
    "flux", "flux_std", "flux_rse_pct", "runtime", "report",
)


def relative_error(mean, se):
    return 100 * se / abs(mean) if mean else None


def read_run(directory, match):
    ra, d, rb = (float(match[k]) for k in ("Ra", "d", "Rb"))
    cycles = int(match["cycles"])
    path = directory / f"statepoint.{cycles}.h5"
    if not path.is_file():
        raise FileNotFoundError(f"missing {path.name}")
    data = read_results(path, include_geometry=False)
    if data["batches"] != cycles:
        raise ValueError(f"expected {cycles} cycles, found {data['batches']}")
    report = path.with_suffix(".html")
    row = dict(
        run_name=directory.name, case=int(match["case"] or 1), Ra=ra, d=d, Rb=rb,
        R_total=round(ra + d + rb, 10),
        n_particles=data["particles"], n_cycles=cycles,
        n_histories=data["particles"] * cycles,
        current=data["mean"], current_std=data["se"],
        current_rse_pct=relative_error(data["mean"], data["se"]),
        flux=data.get("flux"), flux_std=data.get("flux_se"),
        flux_rse_pct=relative_error(data.get("flux"), data.get("flux_se")),
        runtime=float(data["runtime"]),
        report=report.relative_to(directory.parent.parent).as_posix() if report.is_file() else None,
    )
    if any(isinstance(v, float) and not math.isfinite(v) for v in row.values()):
        raise ValueError("nonfinite geometry or tally data")
    return row


def collect_results(outputs, case_ids=None):
    """Keep the most histories per case and geometry, breaking ties by run name."""
    selected = {}
    skipped = []
    for directory in sorted(outputs.glob("payload*_Ra*")):
        match = RUN.fullmatch(directory.name)
        if not match or not directory.is_dir():
            continue
        if case_ids is not None and int(match["case"] or 1) not in case_ids:
            continue
        try:
            row = read_run(directory, match)
        except (OSError, ValueError, LookupError, RuntimeError, TypeError) as exc:
            skipped.append(f"{directory.name} — {exc}")
            continue
        key = (row["case"], row["d"], row["Ra"], row["Rb"])
        if key not in selected or row["n_histories"] > selected[key]["n_histories"]:
            selected[key] = row
    return [selected[key] for key in sorted(selected)], skipped


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-c", "--case", type=int, choices=(1, 2), nargs="+", action="extend",
                        help="Cases to include in the dashboard and CSV (default: all available)")
    args = parser.parse_args()
    rows, skipped = collect_results(ROOT / "outputs", args.case)
    for message in skipped:
        print(f"Skipping {message}", file=sys.stderr)
    missing = set(args.case or []) - {row["case"] for row in rows}
    if missing:
        parser.error(f"No completed runs for case {', '.join(map(str, sorted(missing)))}.")

    figures = ROOT / "figures"
    figures.mkdir(exist_ok=True)
    csv_path = figures / "results.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)

    template = (ROOT / "python/dashboard_template.html").read_text(encoding="utf-8")
    payload = json.dumps({
        "runs": rows, "skipped": skipped,
        "sourceRate": SOURCE_RATE,
    }, allow_nan=False).replace("<", r"\u003c")
    template = template.replace("__BG_MIN__", str(BG_MIN)).replace("__BG_MAX__", str(BG_MAX))
    page = template.replace("__RESULTS__", payload).replace("__PLOTLY__", get_plotlyjs())
    dashboard = ROOT / "dashboard.html"
    dashboard.write_text(page, encoding="utf-8")
    print(f"{len(rows)} geometries, {len(skipped)} invalid runs skipped\n{csv_path}\n{dashboard}")


if __name__ == "__main__":
    main()
