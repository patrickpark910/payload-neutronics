"""Build the A4 slide rule and offline interactive viewer from the dashboard CSV.

Run python3 ppx_csv.py after new OpenMC runs, then python3 ppx_rotary.py.
PDF and HTML filenames end in -case1 or -case2 before the extension.
Each rule fits ln(current) against thickness for its own positive tallies.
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
from statistics import correlation, linear_regression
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


@dataclass(frozen=True)
class Geometry:
    span: int       # source to detector, cm
    limit: int      # upper end of the thickness scale, cm


GEOMETRIES = {1: Geometry(100, 50), 2: Geometry(200, 70)}

# Front plate (disc B) in both the PDF and HTML. Edit the quoted text or add rows.
# Coordinates are in mm from the pivot. Positive x moves right, positive y moves down.
# Keep the lettering inside the background scale and clear of the centre hole.
FRONT_PLATE = [
    # x, y, text, size (mm), colour, bold
    (0, -39, "BACKGROUND", 4, BLUE, True),
    (0, -33, "n/s", 3.6, BLUE, False),

    (-26, -21, "CASE {case}  ·  {span} cm", 3.6, INK, True),
    (-26, -15, f"Source {SOURCE:,} n/s", 3.3, INK, False),
    (-26, -10, "r₁ = r₂ = ({span} − d)/2", 3.3, INK, False),
    (-26, -5, "All lengths in cm", 3.3, INK, False),
    (-26, 1.5, "Count time assumes a signal", 3, INK, False),
    (-26, 6, "of 4√B above background B.", 3, INK, False),
    (-26, 10.5, "B = bt (b in n/s, t in s).", 3, INK, False),

    (26, -14, "Expected time", 3.8, INK, True),
    (26, -8, "Exponential fit", 3.3, GRAY, False),
    (26, -2, "{range}", 3.2, INK, True),

    (0, 19, "INSTRUCTIONS", 3.6, INK, True),
    (0, 25, "1. Align the red arrow with the BPOLY thickness.", 3, INK, False),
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


def case_number(row):
    """Use the CSV case or the payload prefix. Unnumbered legacy runs are case 1."""
    prefix = re.match(r"payload(\d+)_", row.get("run_name") or "")
    number = int(row.get("case") or (prefix[1] if prefix else 1))
    if number not in GEOMETRIES:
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
            geometry = GEOMETRIES[number]
            if not (math.isclose(a, b, abs_tol=1e-6) and math.isclose(a+b+d, geometry.span, abs_tol=1e-6)):
                notes.append((number, f"Skipped {a:g} / {d:g} / {b:g} cm outside the linked {geometry.span} cm geometry."))
                continue
            if d > geometry.limit:
                notes.append((number, f"Excluded {d:g} cm beyond the {geometry.limit} cm scale."))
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
            notes.append((number, f"Excluded {d:g} cm from the fit because the simulated current was zero."))
        else:
            cases.append(case)
    missing = set(case_ids or []) - {c.case_id for c in cases}
    if missing:
        raise ValueError(f"No positive currents for case {', '.join(map(str, sorted(missing)))} "
                         "in the requested geometry.")
    if not cases:
        raise ValueError("No positive currents for the supported geometries. "
                         "Check the runs and regenerate figures/results.csv with ppx_csv.py.")
    return cases, notes


@dataclass(frozen=True)
class ExponentialFit:
    case_id: int
    slope: float
    intercept: float
    r2: float
    count: int
    lo: float
    hi: float
    max_rse: float | None

    @classmethod
    def from_cases(cls, cases):
        """Match the dashboard's unweighted regression on positive, scaled currents."""
        number = cases[0].case_id
        xs = [c.d for c in cases]
        if len(set(xs)) < 2:
            raise ValueError(f"Case {number} needs positive currents at two distinct thicknesses.")
        ys = [math.log(c.signal) for c in cases]
        slope, intercept = linear_regression(xs, ys)
        if slope == 0:
            raise ValueError(f"Case {number} has a flat fit. All thicknesses would share one mark.")
        return cls(number, slope, intercept, correlation(xs, ys)**2, len(xs), min(xs), max(xs),
                   max((c.rse for c in cases if c.rse is not None), default=None))

    @property
    def geometry(self):
        return GEOMETRIES[self.case_id]

    def seconds(self, d):
        """Fitted threshold time at one background count/s."""
        signal = math.exp(self.intercept + self.slope*d)
        if not signal or not math.isfinite(signal):
            raise ValueError(f"Case {self.case_id} has an out-of-range fit at {d:g} cm.")
        return (4 / signal)**2

    def plate(self):
        fields = dict(case=self.case_id, span=self.geometry.span, range=f"Data {self.lo:g}–{self.hi:g} cm")
        rows = [(x, y, label.format(**fields), size, color, bold)
                for x, y, label, size, color, bold in FRONT_PLATE]
        if self.hi < self.geometry.limit:
            rows.append((26, 5, f"Above {self.hi:g} cm extrapolated", 2.85, ORANGE, True))
        if self.lo > 0:
            rows.append((26, 10, f"Below {self.lo:g} cm extrapolated", 2.85, ORANGE, True))
        return rows


@dataclass(frozen=True)
class Scale:
    first: int
    last: int

    @classmethod
    def for_fit(cls, fit):
        # Include both ends of the printed range, even beyond the last positive tally.
        times = [fit.seconds(0), fit.seconds(fit.geometry.limit)]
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

    def thickness_angles(self, fit):
        """The log-time angle of an exponential fit is linear in thickness."""
        start = self.angle(fit.seconds(0))
        step = (self.angle(fit.seconds(fit.geometry.limit)) - start) / fit.geometry.limit
        return start, step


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
        if seconds >= 60:
            break
        if label:
            label = (f"{seconds*1e6:g}µs" if seconds < .001 else
                     f"{seconds*1e3:g}ms" if seconds < 1 else f"{seconds:g}s")
        yield seconds, "" if seconds == 50 else label, major
    for minutes in [*range(1, 20), *range(20, 60, 5)]:
        label = f"{minutes}m" if minutes in (1, 2, 5, 10, 20, 30) else ""
        yield 60*minutes, label, minutes % 5 == 0 or bool(label)
    for half in [*range(2, 20), *range(20, 48, 2)]:
        yield 1800*half, f"{half//2}h" if half in (2, 4, 10, 20) else "", half % 2 == 0
    for unit, duration, limit in (("d", 86400, 365.25), ("y", 365.25*86400, math.inf)):
        for value, label, major in decimal_ticks(0, scale.last - 4):
            if value >= limit or value*duration >= 10**scale.last:
                break
            yield value*duration, label + unit if label else "", major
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


def thickness_ticks(fit, scale):
    """One half-centimetre grid for both the PDF and the browser."""
    start, step = scale.thickness_angles(fit)
    for i in range(2*fit.geometry.limit + 1):
        yield i/2, start + (i/2)*step


def base(ax, fit, scale):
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
    for d, a in thickness_ticks(fit, scale):
        color = RED if fit.lo <= d <= fit.hi else ORANGE
        if d % 5 == 0:
            line(ax, polar(a, 66.2), polar(a, 69.4), color, .48)
            radial(ax, a, 73, f"{d:g}", 3.85, color, True)
        else:
            whole = d.is_integer()
            line(ax, polar(a, 66.2), polar(a, 68.4 if whole else 67.4), color, .24 if whole else .16)
    radial(ax, 210, 71.5, f"CASE {fit.case_id}  ·  BPOLY [CM]", 3.3, RED, True)
    bore(ax)


def background_ticks():
    return decimal_ticks(int(math.log10(BG_MIN)), int(math.log10(BG_MAX)))


def rotor(ax, scale):
    circle(ax, 66, WASH)
    circle(ax, 58, edge=LIGHT, width=.18)
    for b, label, major in background_ticks():
        a = scale.pitch*math.log10(b)
        r = 58.8 if label else 61.5 if major else 63.4
        line(ax, polar(a, r), polar(a, 65.6), BLUE, .36 if label else .21)
        if label:
            # Put decade labels and the 2/5 subdivisions on separate radii.
            decade = math.log10(b).is_integer()
            if not decade:
                line(ax, polar(a, 53.3), polar(a, r), LIGHT, .16)
            radial(ax, a, 55.5 if decade else 51.2, label,
                   min(3.4, (15 if decade else 12.7)/len(label)), BLUE, decade)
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


def print_sheets(path, fit, scale, plate, example):
    """Render the PDF and return the same two sheets for printing live HTML edits."""
    title = f"Neutron count time · Case {fit.case_id}"
    with PdfPages(path, metadata={"Title": title, "CreationDate": None}) as pdf:
        fig, page = sheet(1, "A    Fixed base    /    Ø190 mm", fit.case_id)
        ax = axes(fig, 105, 130, 194, 194)
        base(ax, fit, scale)
        text(ax, 0, -10, "A     FIXED BASE    ·    Ø190 mm", 4, INK, True)
        text(ax, 0, 10, "3 mm pivot hole    /    Printed side up")
        text(page, 12, 234, "Reading the outer scale", 4, INK, True, align="left")
        text(page, 12, 241, "Time increases clockwise. Units are µs, ms, s, minutes (m), hours (h), days (d) and years (y).",
             3.35, align="left")
        text(page, 12, 247, f"Thickness runs from 0 to {fit.geometry.limit} cm. Numbers mark 5 cm, long ticks 1 cm and short ticks 0.5 cm.",
             3.35, align="left")
        text(page, 12, 255, "Exponential fit to simulated current", 4, INK, True, align="left")
        summary = (f"{fit.count} positive results from {fit.lo:g} to {fit.hi:g} cm. "
                   f"R² for log current = {fit.r2:.4f}.")
        if fit.max_rse is not None:
            summary += f" Largest input relative standard error = {fit.max_rse:.3g}%."
        text(page, 12, 261, summary, 3.25, align="left")
        extrapolating = fit.lo > 0 or fit.hi < fit.geometry.limit
        note = ("Orange thickness marks extend the fit beyond positive results. Treat them as extrapolations."
                if extrapolating else "All marks use the same fitted curve. The fitted values can differ from individual simulations.")
        text(page, 12, 267, note, 3.35, ORANGE if extrapolating else INK, align="left")
        first = figure_svg(fig, "sheet1-")
        pdf.savefig(fig)

        fig, page = sheet(2, "B    Rotating disc    /    Ø132 mm", fit.case_id)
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
        gap = (fit.geometry.span - example)/2
        check = (f"Check    {gap:g} / {example:g} / {gap:g} cm at 5 n/s "
                 f"gives about {fit.seconds(example)*5:.3g} s.")
        text(page, 12, 242, check, 3.6, BLUE, True, align="left")
        line(page, (12, 247), (198, 247), LIGHT)
        text(page, 12, 253, "Model assumptions", 3.8, INK, True, align="left")
        text(page, 12, 260, f"Source rate {SOURCE:,} n/s. Effective area includes "
             f"efficiency. Two equal gaps over a {fit.geometry.span} cm span.", 3.25, align="left")
        text(page, 12, 266, "The expected total reaches B + 4√B for background B over the same interval. "
             "Detection is not guaranteed.", 3.25, align="left")
        # Browser lettering is live SVG text, printed separately from the scale paths.
        second = figure_svg(fig, "sheet2-")
        for row in plate:
            text(disc, *row)
        pdf.savefig(fig)
    return first + second


def wheel_svg(fit, scale):
    # One SVG group per physical layer, all pivoting around the same viewBox centre.
    fig = Figure(figsize=(208/25.4, 208/25.4))
    base(axes(fig, 104, 104, 208, 208, "fixed"), fit, scale)
    rotor(axes(fig, 104, 104, 208, 208, "disc"), scale)
    cursor(axes(fig, 104, 104, 208, 208, "arm"))
    return figure_svg(fig)


def build(csv_path, out_dir, case_ids=None):
    cases, notes = read_cases(csv_path, case_ids)
    for number, note in notes:
        print(f"Case {number} — {note}", file=sys.stderr)
    fits = [ExponentialFit.from_cases(list(group)) for _, group in groupby(cases, key=lambda c: c.case_id)]
    for fit in fits:
        build_rule(csv_path, out_dir, fit, [note for n, note in notes if n == fit.case_id])


def build_rule(csv_path, out_dir, fit, notes):
    number = fit.case_id
    name = f"{NAME}-case{number}"
    scale = Scale.for_fit(fit)
    start, step = scale.thickness_angles(fit)
    example = 15
    plate = fit.plate()
    data = dict(case=number, fit=asdict(fit), span=fit.geometry.span, limit=fit.geometry.limit,
                angle0=start, degreesPerCm=step, notes=notes, pitch=scale.pitch, initial=example,
                source=SOURCE, bgMin=BG_MIN, bgMax=BG_MAX, plate=plate,
                bgTicks=[float(f"{b:g}") for b, _, major in background_ticks() if major],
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
        sheets = print_sheets(pdf, fit, scale, plate, example)
        page = page.replace("__SHEETS__", sheets).replace("__WHEEL__", wheel_svg(fit, scale))
        html.write_text(page, encoding="utf-8")
        for path in (pdf, html):
            path.replace(out_dir / path.name)
    print(f"Case {number} — {fit.count} positive results over {fit.lo:g}–{fit.hi:g} cm from {csv_path}")
    print(out_dir / pdf.name)
    print(out_dir / html.name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-c", "--case", type=int, choices=(1, 2), nargs="+", action="extend",
                        help="Cases to build (default: all available in the CSV)")
    parser.add_argument("--csv", type=Path, default=FIGURES / "results.csv", help="Results CSV")
    parser.add_argument("--out-dir", type=Path, default=FIGURES, help="Destination for the PDF and HTML")
    args = parser.parse_args()
    if not args.csv.is_file():
        parser.error(f"Missing {args.csv}. Run python3 ppx_csv.py first.")
    try:
        build(args.csv, args.out_dir, args.case)
    except (OSError, ValueError, OverflowError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
