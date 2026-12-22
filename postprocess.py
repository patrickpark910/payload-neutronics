"""Build dashboard.html and figures/results.csv from completed OpenMC cases.

Run with the same Python environment as main.py, plus Plotly.
"""
import csv
import json
import math
from pathlib import Path
import re
import sys

from plotly.offline import get_plotlyjs

from python.source import BG_MIN, BG_MAX
from python.visualize_statepoint import DEFAULT_PU240_MASS_G, PU240_N_PER_S_PER_G, read_results

ROOT = Path(__file__).resolve().parent
# Older names have unpadded dimensions. The particle label can be rounded,
# so read the actual particle count from the statepoint.
NUMBER = r"-?\d+(?:\.\d+)?(?:e[+-]?\d+)?"
RUN = re.compile(
    rf"payload_Ra({NUMBER})_d({NUMBER})_Rb({NUMBER})_{NUMBER}x(\d+)"
)
COLUMNS = (
    "run_name", "Ra", "d", "Rb", "R_total", "n_particles", "n_cycles",
    "n_histories", "current", "current_std", "current_rse_pct",
    "flux", "flux_std", "flux_rse_pct", "runtime", "report",
)


def relative_error(mean, se):
    return 100 * se / abs(mean) if mean else None


def read_run(directory, match):
    ra, d, rb = map(float, match.groups()[:3])
    cycles = int(match[4])
    path = directory / f"statepoint.{cycles}.h5"
    if not path.is_file():
        raise FileNotFoundError(f"missing {path.name}")
    data = read_results(path, include_geometry=False)
    if data["batches"] != cycles:
        raise ValueError(f"expected {cycles} cycles, found {data['batches']}")
    report = path.with_suffix(".html")
    row = dict(
        run_name=directory.name, Ra=ra, d=d, Rb=rb,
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


def collect_results(outputs):
    """Keep the most histories per geometry, breaking ties by sorted run name."""
    selected = {}
    skipped = []
    for directory in sorted(outputs.glob("payload_*")):
        match = RUN.fullmatch(directory.name)
        if not match or not directory.is_dir():
            continue
        try:
            row = read_run(directory, match)
        except (OSError, ValueError, LookupError, RuntimeError, TypeError) as exc:
            skipped.append(f"{directory.name} — {exc}")
            continue
        key = (row["d"], row["Ra"], row["Rb"])
        if key not in selected or row["n_histories"] > selected[key]["n_histories"]:
            selected[key] = row
    return [selected[key] for key in sorted(selected)], skipped


def main():
    rows, skipped = collect_results(ROOT / "outputs")
    for message in skipped:
        print(f"Skipping {message}", file=sys.stderr)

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
        "defaultMass": DEFAULT_PU240_MASS_G,
        "yieldPerGram": PU240_N_PER_S_PER_G,
    }, allow_nan=False).replace("<", r"\u003c")
    template = template.replace("__BG_MIN__", str(BG_MIN)).replace("__BG_MAX__", str(BG_MAX))
    page = template.replace("__RESULTS__", payload).replace("__PLOTLY__", get_plotlyjs())
    dashboard = ROOT / "dashboard.html"
    dashboard.write_text(page, encoding="utf-8")
    print(f"{len(rows)} geometries, {len(skipped)} invalid runs skipped\n{csv_path}\n{dashboard}")


if __name__ == "__main__":
    main()
