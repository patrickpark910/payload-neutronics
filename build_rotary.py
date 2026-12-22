"""Build the A4 slide rule and offline interactive viewer from the dashboard CSV.

Run python3 postprocess.py after new OpenMC runs, then python3 build_rotary.py.
Case 1 uses neutron-slide-rule.pdf and .html. Case 2 adds the suffix -case2.
Only Matplotlib and the CSV are needed to regenerate the rule itself.
"""
import argparse
import csv
from dataclasses import asdict, dataclass
from io import StringIO
from itertools import groupby
import json
import math
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory
import warnings

import matplotlib as mpl
from matplotlib import font_manager
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.figure import Figure
from matplotlib.patches import Circle, Polygon, Rectangle

from python.source import BG_MIN, BG_MAX, SOURCE_RATE as SOURCE

ROOT = Path(__file__).resolve().parent
FIGURES = ROOT / "figures"
NAME = "neutron-slide-rule"
PT = 72 / 25.4  # Drawing coordinates and type sizes below are in mm.
INK, BLUE, RED, ORANGE = "#162532", "#005d9c", "#c91829", "#c5430a"
GRAY, LIGHT, WASH = "#536777", "#a4b4bf", "#f2f8fc"

# Front plate (disc B) in both the PDF and HTML. Edit the quoted text or add rows.
# Coordinates are in mm from the pivot. Positive x moves right, positive y moves down.
# Keep the lettering inside the background scale and clear of the centre hole.
FRONT_PLATE = [
    # x, y, text, size (mm), colour, bold
    (0, -39, "BACKGROUND", 4, BLUE, True),
    (0, -33, "n/s", 3.6, BLUE, False),

    (-26, -21, "ASSUMPTIONS", 3.6, INK, True),
    (-26, -15, f"Source {SOURCE:,} n/s", 3.3, INK, False),
    (-26, -10, "r₁ = r₂ = (100 − d)/2", 3.3, INK, False),
    (-26, -5, "All lengths in cm", 3.3, INK, False),
    (-26, 1.5, "Count time assumes a signal", 3, INK, False),
    (-26, 6, "of 4√B above background B.", 3, INK, False),
    (-26, 10.5, "B = bt (b in n/s, t in s).", 3, INK, False),

    (26, -9, "Expected time", 3.8, INK, True),
    (26, -2, "s  ·  m  ·  h  ·  d", 3.5, GRAY, False),

    (0, 19, "INSTRUCTIONS", 3.6, INK, True),
    (3.2, 25, "1. Align the red arrow with the red BPOLY thickness.", 3, INK, False),
    (0, 30, "2. Slide the pointer to the blue background rate.", 3, INK, False),
    (0, 35, "3. Read the count time on the black outer scale.", 3, INK, False),
]
DIVIDER_Y = 14.5


def print_font():
    """WSL's fontconfig may not include the host's Windows font directory."""
    available = font_manager.fontManager.get_font_names()
    if "Arial" not in available:
        for name in ("arial.ttf", "arialbd.ttf", "ariali.ttf", "arialbi.ttf"):
            path = Path("/mnt/c/Windows/Fonts") / name
            if path.is_file():
                font_manager.fontManager.addfont(path)
        available = font_manager.fontManager.get_font_names()
    if "Arial" in available:
        return "Arial"
    fallback = "Liberation Sans" if "Liberation Sans" in available else "DejaVu Sans"
    warnings.warn(f"Arial not found. Using {fallback} for printed scales.", stacklevel=2)
    return fallback


@dataclass(frozen=True)
class Case:
    d: float
    gap: float
    histories: int
    signal: float
    rse: float | None
    case_id: int = 1

    @property
    def seconds(self):
        """Expected threshold time at one background count/s."""
        return (4 / self.signal) ** 2


def case_number(row):
    """Use the CSV case or the payload prefix. Unnumbered legacy runs are case 1."""
    prefix = re.match(r"payload(\d+)_", row.get("run_name") or "")
    number = int(row.get("case") or (prefix[1] if prefix else 1))
    if number not in (1, 2):
        raise ValueError(f"expected case 1 or 2, found {number}")
    if prefix and int(prefix[1]) != number:
        raise ValueError(f"case {number} disagrees with run name {row['run_name']}")
    return number


def read_cases(path, case_ids=None):
    """Keep one run per case and linked geometry. Repeats may share seeds."""
    selected = {}
    notes = []
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        columns = set(reader.fieldnames or [])
        has_counts = {"n_particles", "n_cycles"} <= columns
        missing = {"Ra", "Rb", "d", "current"} - columns
        if not has_counts and "n_histories" not in columns:
            missing.add("n_histories")
        if missing:
            raise ValueError(f"{path} lacks dashboard columns {', '.join(sorted(missing))}")
        for line, row in enumerate(reader, 2):
            try:
                number = case_number(row)
                if case_ids is not None and number not in case_ids:
                    continue
                a, b, d, current = (float(row[k]) for k in ("Ra", "Rb", "d", "current"))
                # Older or custom CSVs may have only the total history count.
                n = int(row["n_particles"]) * int(row["n_cycles"]) if has_counts else int(row["n_histories"])
                rse = float(row["current_rse_pct"]) if row.get("current_rse_pct") else None
                if not all(math.isfinite(x) and x >= 0 for x in (a, b, d, current)) or n <= 0:
                    raise ValueError("invalid geometry, current or history count")
                if rse is not None and not (0 <= rse < math.inf):
                    raise ValueError("invalid relative standard error")
            except (TypeError, ValueError) as exc:
                raise ValueError(f"{path}, line {line}: {exc}") from exc
            if not (math.isclose(a, b, abs_tol=1e-6) and math.isclose(a+b+d, 100, abs_tol=1e-6)):
                notes.append((number, f"Skipped {a:g} / {d:g} / {b:g} cm outside the linked 100 cm geometry."))
                continue
            key = (number, d)
            if key in selected:
                old = selected[key].histories
                notes.append((number, f"d = {d:g} cm repeated. Kept {max(old,n):,} histories "
                              f"and skipped {min(old,n):,} (first row wins ties)."))
                if n <= old:
                    continue
            selected[key] = Case(d, a, n, current * SOURCE, rse, number)
    cases = []
    for (number, d), case in sorted(selected.items()):
        if not case.signal:
            notes.append((number, f"No mark for d = {d:g} cm because the detector current was zero."))
        else:
            cases.append(case)
    missing = set(case_ids or []) - {c.case_id for c in cases}
    if missing:
        raise ValueError(f"No positive currents for case {', '.join(map(str, sorted(missing)))} "
                         "with equal gaps and a 100 cm total distance.")
    if not cases:
        raise ValueError("No positive currents for equal gaps and a 100 cm total distance. "
                         "Check the runs and regenerate figures/results.csv with postprocess.py.")
    return cases, notes


@dataclass(frozen=True)
class Scale:
    first: int
    last: int

    @classmethod
    def for_cases(cls, cases):
        times = [c.seconds for c in cases]
        # Preserve the original scale until new data require a wider range.
        first = min(-2, math.floor(math.log10(min(times) * BG_MIN)))
        last = max(8, math.ceil(math.log10(max(times) * BG_MAX)))
        return cls(first, last)

    @property
    def pitch(self):
        return 330 / (self.last - self.first)

    def angle(self, seconds):
        # Clockwise from 12 o'clock. Adding pitch*log10(background) multiplies time.
        return -128 + self.pitch * (math.log10(seconds) - self.first)


def decimal_ticks(first, last):
    """Value, label and tick length class for successive log decades."""
    for decade in range(first, last):
        for n in range(1, 10):
            steps = 5 if n < 3 else 2
            for i in range(steps):
                v = (n + i / steps) * 10**decade
                label = f"{v:g}" if i == 0 and n in (1, 2, 5) else ""
                yield v, label, i == 0
    yield 10**last, f"{10**last:g}", True


def time_ticks(scale):
    for seconds, label, major in decimal_ticks(scale.first, 2):
        yield seconds, label + "s" if label else "", major
    for minutes in [*range(2, 20), *range(20, 60, 5)]:
        yield 60*minutes, f"{minutes}m" if minutes in (5, 10, 20, 30) else "", minutes % 5 == 0
    for half in [*range(2, 20), *range(20, 48, 2)]:
        yield 1800*half, f"{half//2}h" if half in (2, 4, 10, 20) else "", half % 2 == 0
    for days, label, major in decimal_ticks(0, scale.last - 4):
        if days*86400 >= 10**scale.last:
            break
        yield days*86400, label + "d" if label else "", major
    yield 10**scale.last, f"1e{scale.last}s", True


def axes(fig, x, y, width, height, name=None):
    """A millimetre canvas with its origin at the centre and positive y down."""
    fw, fh = fig.get_size_inches() * 25.4
    ax = fig.add_axes([(x-width/2)/fw, 1-(y+height/2)/fh, width/fw, height/fh])
    ax.set(xlim=(-width/2, width/2), ylim=(height/2, -height/2), gid=name)
    ax.set_axis_off()
    return ax


def text(ax, x, y, s, size=3.5, color=INK, bold=False, angle=0, align="center"):
    # Arial lacks Unicode subscript digits. Typeset them using its regular digits.
    subscripts = "₁" in s or "₂" in s
    if subscripts:
        s = s.replace("₁", "$_1$").replace("₂", "$_2$")
    ax.text(x, y, s, fontsize=size*PT, color=color, ha=align, va="center",
            weight="bold" if bold else "normal", rotation=angle, parse_math=subscripts)


def line(ax, start, end, color=INK, width=.25):
    ax.plot(*zip(start, end), color=color, lw=width*PT, solid_capstyle="butt", clip_on=False)


def circle(ax, radius, fill="none", edge=INK, width=.25):
    ax.add_patch(Circle((0, 0), radius, fc=fill, ec=edge, lw=width*PT))


def bore(ax):
    circle(ax, 1.5, "white")
    line(ax, (-2.4, 0), (2.4, 0), GRAY, .15)
    line(ax, (0, -2.4), (0, 2.4), GRAY, .15)


def polar(a, r):
    return r*math.sin(math.radians(a)), -r*math.cos(math.radians(a))


def radial(ax, a, r, label, size, color=INK, bold=False):
    text(ax, *polar(a, r), label, size, color, bold, (90-a) % 180 - 90)


def geometry_marks(cases, scale):
    """Group identical tallies and fan out close labels without moving the ticks."""
    marks = {}
    for c in cases:
        marks.setdefault(scale.angle(c.seconds), []).append(f"{c.d:g}")
    right = -140
    for a, values in sorted(marks.items()):
        label = "/".join(values)
        half = 1.25 * len(label) + .9
        position = max(a, right + half)
        if position + half > 166:
            raise ValueError("Too many geometry labels for this paper scale. "
                             "Select a smaller set of runs with --csv.")
        yield a, position, label
        right = position + half


def subdivisions(cases, scale):
    """Half-centimetre ticks, linear in angle (log signal) between simulations."""
    for left, right in zip(cases, cases[1:]):
        start, end = scale.angle(left.seconds), scale.angle(right.seconds)
        slope = (end - start) / (right.d - left.d)
        # Equal currents share a mark. Avoid merging ink on compressed intervals.
        if abs(slope) < .45:
            continue
        for i in range(math.floor(2*left.d) + 1, math.ceil(2*right.d)):
            angle = start + (i/2 - left.d) * slope
            if i % 2 and abs(slope) < .9:
                continue
            if min(abs(angle - start), abs(angle - end)) >= .45:
                yield angle, i % 2 == 0


def base(ax, cases, scale):
    circle(ax, 95, "white")
    for radius in (66, 77, 86.3):
        circle(ax, radius, edge=LIGHT, width=.18)
    last_end = -150
    for t, label, major in time_ticks(scale):
        a = scale.angle(t)
        length = 7.5 if label else 4.4 if major else 2
        line(ax, polar(a, 78), polar(a, 78+length), INK if major else GRAY, .32 if label else .2)
        if label:
            half = .75 * len(label) + .65
            if a - half > last_end:
                radial(ax, a, 90.4, label, 3.35)
                last_end = a + half
    for a, whole in subdivisions(cases, scale):
        line(ax, polar(a, 66.2), polar(a, 68.2 if whole else 67.3), RED, .24 if whole else .16)
    for a, position, label in geometry_marks(cases, scale):
        line(ax, polar(a, 66.2), polar(a, 69), RED, .48)
        if a != position:
            line(ax, polar(a, 69), polar(position, 71), RED, .2)
        radial(ax, position, 73, label, 3.85, RED, True)
    radial(ax, 180, 71.5, "BPOLY THICKNESS [CM]", 3.2, RED, True)
    bore(ax)


def rotor(ax, scale):
    circle(ax, 66, WASH)
    circle(ax, 58, edge=LIGHT, width=.18)
    for b, label, major in decimal_ticks(int(math.log10(BG_MIN)), int(math.log10(BG_MAX))):
        a = scale.pitch*math.log10(b)
        r = 58.8 if label else 61.5 if major else 63.4
        line(ax, polar(a, r), polar(a, 65.6), BLUE, .36 if label else .21)
        if label:
            radial(ax, a, 54, label, min(3.5, scale.pitch/8, 14/len(label)), BLUE, b == 1)
    ax.add_patch(Polygon([(0, -65.9), (-1.65, -60.7), (1.65, -60.7)], fc=RED, zorder=3))
    line(ax, (-36, DIVIDER_Y), (36, DIVIDER_Y), LIGHT)
    bore(ax)


def cursor(ax, *, horizontal=False):
    x, y, w, h = (-6, -6, 108, 12) if horizontal else (-6, -102, 12, 108)
    ax.add_patch(Rectangle((x, y), w, h, fc="none", ec=INK if horizontal else LIGHT, lw=.23*PT))
    line(ax, (0, 0), (100, 0) if horizontal else (0, -100), ORANGE, .2 if horizontal else .4)
    bore(ax)


def sheet(number, title, case_id):
    fig = Figure(figsize=(210/25.4, 297/25.4))
    ax = axes(fig, 105, 148.5, 210, 297)
    ax.set(xlim=(0, 210), ylim=(297, 0))
    text(ax, 12, 15, f"NEUTRON COUNT TIME    /    CASE {case_id}    /    PAPER PROTOTYPE",
         3.45, BLUE, True, align="left")
    text(ax, 190, 15, f"{number} / 2", 3.45, BLUE, True)
    line(ax, (12, 20), (198, 20), LIGHT)
    text(ax, 12, 27, title, 5, INK, True, align="left")
    line(ax, (12, 273), (198, 273), LIGHT)
    text(ax, 12, 280, "A4   ·   Print at 100%   ·   Verify the 50 mm line before cutting.", 3.4, align="left")
    line(ax, (147, 280), (197, 280))
    for x in (147, 197):
        line(ax, (x, 278), (x, 282))
    return fig, ax


def figure_svg(fig, prefix=""):
    """Keep Matplotlib's IDs and internal references unique across inline SVGs."""
    output = StringIO()
    fig.savefig(output, format="svg", transparent=True, metadata={"Date": None})
    svg = output.getvalue()
    svg = svg[svg.index("<svg "):]
    for marker in ('id="', 'href="#', 'url(#'):
        svg = svg.replace(marker, marker + prefix)
    return svg


def print_sheets(path, cases, scale, example):
    """Render the PDF and return the same two sheets for printing live HTML edits."""
    title = f"Neutron count time · Case {example.case_id}"
    with PdfPages(path, metadata={"Title": title, "CreationDate": None}) as pdf:
        fig, page = sheet(1, "A    Fixed base    /    Ø190 mm", example.case_id)
        ax = axes(fig, 105, 130, 194, 194)
        base(ax, cases, scale)
        text(ax, 0, -10, "A     FIXED BASE    ·    Ø190 mm", 4, INK, True)
        text(ax, 0, 10, "3 mm pivot hole    /    Printed side up")
        text(page, 12, 234, "Reading the outer scale", 4, INK, True, align="left")
        text(page, 12, 241, "Time increases clockwise in seconds (s), minutes (m), hours (h) and days (d).",
             align="left")
        text(page, 12, 247, "Red numbers mark simulations. Smaller ticks interpolate in 1 cm and 0.5 cm steps where space permits.",
             align="left")
        text(page, 12, 255, "Simulation limits", 4, INK, True, align="left")
        errors = [c.rse for c in cases if c.rse is not None]
        summary = (f"Relative standard error of simulated current spans {min(errors):.2g}–{max(errors):.3g}%."
                   if errors else "No current uncertainties supplied.")
        text(page, 12, 261, summary + " Check individual runs in the viewer.", 3.25, align="left")
        text(page, 12, 267, "Interpolation is linear in log current. Shared marks indicate equal times. Stay within the marked range.",
             3.35, align="left")
        first = figure_svg(fig, "sheet1-")
        pdf.savefig(fig)

        fig, page = sheet(2, "B    Rotating disc    /    Ø132 mm", example.case_id)
        disc = axes(fig, 105, 102, 135, 135, "disc")
        rotor(disc, scale)
        text(page, 12, 177, "C    Clear cursor    /    12 × 108 mm", 4.4, INK, True, align="left")
        arm = axes(fig, 67, 190, 112, 16)
        arm.set_xlim(-8, 104)
        cursor(arm, horizontal=True)
        text(page, 132, 187, "Trace onto clear film.", 3.4, align="left")
        text(page, 132, 193, "Use a fine permanent pen.", 3.4, align="left")
        line(page, (12, 202), (198, 202), LIGHT)
        text(page, 12, 209, "Assembly and use", 4.2, INK, True, align="left")
        instructions = [
            "Cut A and B from cardstock. Punch a 3 mm hole at each cross, including the one on the film.",
            "Stack A, B, then C face up. Fit a 3 mm split pin loosely so B and C rotate independently.",
            "Hold A still. Turn B until the red arrow at 1 n/s points to the chosen thickness on A.",
            f"Hold B still. Align C with the background on B ({BG_MIN}–{BG_MAX} n/s). Read the time on A along the line.",
        ]
        for i, instruction in enumerate(instructions, 1):
            text(page, 12, 210+6*i, f"{i}    {instruction}", 3.4, align="left")
        check = (f"Check    {example.gap:g} / {example.d:g} / {example.gap:g} cm at 5 n/s "
                 f"gives about {example.seconds*5:.3g} s.")
        text(page, 12, 242, check, 3.6, BLUE, True, align="left")
        line(page, (12, 247), (198, 247), LIGHT)
        text(page, 12, 253, "Model assumptions", 3.8, INK, True, align="left")
        text(page, 12, 260, f"Source rate {SOURCE:,} n/s. Effective area includes "
             "efficiency. Two equal gaps over a 100 cm span.", 3.25, align="left")
        text(page, 12, 266, "The expected total reaches B + 4√B for background B over the same interval. "
             "Detection is not guaranteed.", 3.25, align="left")
        # Browser lettering is live SVG text, printed separately from the scale paths.
        second = figure_svg(fig, "sheet2-")
        for row in FRONT_PLATE:
            text(disc, *row)
        pdf.savefig(fig)
    return first + second


def wheel_svg(cases, scale):
    # One SVG group per physical layer, all pivoting around the same viewBox centre.
    fig = Figure(figsize=(208/25.4, 208/25.4))
    base(axes(fig, 104, 104, 208, 208, "fixed"), cases, scale)
    rotor(axes(fig, 104, 104, 208, 208, "disc"), scale)
    cursor(axes(fig, 104, 104, 208, 208, "arm"))
    return figure_svg(fig)


def build(csv_path, out_dir, case_ids=None):
    cases, notes = read_cases(csv_path, case_ids)
    for number, note in notes:
        print(f"Case {number} — {note}", file=sys.stderr)
    for number, group in groupby(cases, key=lambda c: c.case_id):
        build_rule(csv_path, out_dir, number, list(group), [note for n, note in notes if n == number])


def build_rule(csv_path, out_dir, number, cases, notes):
    name = NAME if number == 1 else f"{NAME}-case{number}"
    scale = Scale.for_cases(cases)
    example = min(cases, key=lambda c: abs(c.d - 15))
    data = dict(case=number, cases=[dict(asdict(c), seconds=c.seconds, angle=scale.angle(c.seconds)) for c in cases],
                notes=notes, pitch=scale.pitch, initial=cases.index(example),
                source=SOURCE, bgMin=BG_MIN, bgMax=BG_MAX, plate=FRONT_PLATE,
                dividerY=DIVIDER_Y)
    template = (ROOT / "python/rotary_template.html").read_text(encoding="utf-8")
    template = template.replace("__CASE__", str(number)).replace("__PDF__", f"{name}.pdf")
    page = template.replace("__RED__", RED).replace("__DATA__", json.dumps(data, allow_nan=False).replace("<", r"\u003c"))
    out_dir.mkdir(parents=True, exist_ok=True)
    font = print_font()
    # Stage both outputs so a drawing error doesn't overwrite the previous calibration.
    with TemporaryDirectory(dir=out_dir) as work, mpl.rc_context({
        "font.family": font, "pdf.fonttype": 42, "savefig.bbox": None,
        "mathtext.fontset": "custom", "mathtext.rm": font, "mathtext.cal": font,
        "mathtext.it": font + ":italic", "mathtext.bf": font + ":bold",
        "svg.hashsalt": NAME, "svg.fonttype": "path",
    }):
        pdf = Path(work) / f"{name}.pdf"
        html = Path(work) / f"{name}.html"
        sheets = print_sheets(pdf, cases, scale, example)
        page = page.replace("__SHEETS__", sheets).replace("__WHEEL__", wheel_svg(cases, scale))
        html.write_text(page, encoding="utf-8")
        for path in (pdf, html):
            path.replace(out_dir / path.name)
    print(f"Case {number} — {len(cases)} calibrated geometries from {csv_path}")
    print(out_dir / pdf.name)
    print(out_dir / html.name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-c", "--case", type=int, choices=(1, 2), nargs="+", action="extend",
                        help="Cases to build (default: all available in the CSV)")
    parser.add_argument("--csv", type=Path, default=FIGURES / "results.csv", help="Dashboard results CSV")
    parser.add_argument("--out-dir", type=Path, default=FIGURES, help="Destination for the PDF and HTML")
    args = parser.parse_args()
    if not args.csv.is_file():
        parser.error(f"Missing {args.csv}. Run python3 postprocess.py first.")
    try:
        build(args.csv, args.out_dir, args.case)
    except (OSError, ValueError, OverflowError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
