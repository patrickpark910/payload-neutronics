"""Run python plot_detection_time.py after postprocess.py to plot both cases."""
import numpy as np
from matplotlib.figure import Figure
from matplotlib.ticker import LogLocator, NullLocator

from build_rotary import FIGURES, GEOMETRIES, read_cases
from python.source import SOURCE_RATE


BACKGROUND = np.geomspace(0.01, 1, 201)
STYLES = {
    0: ("#2863ad", "o"),
    10: ("#007c69", "s"),
    20: ("#7947a5", "D"),
    30: ("#c0490b", "^"),
}
INK, MUTED = "#14363f", "#465f69"


def detection_minutes(background, signal):
    """Dashboard threshold s*t = 4*sqrt(b*t), with both rates in n/s."""
    return 16 * background / signal**2 / 60


def load_curves(path):
    # Use the simulated signal at each thickness, without fitting or pooling runs.
    runs, _ = read_cases(path, case_ids=GEOMETRIES)
    curves = {(r.case_id, r.d): detection_minutes(BACKGROUND, r.signal)
              for r in runs if r.d in STYLES}
    for number in GEOMETRIES:
        for d in STYLES:
            if (number, d) not in curves:
                raise ValueError(f"Missing positive current for case {number} at {d} cm BPOLY")
    return curves


def plot_case(number, curves):
    fig = Figure(figsize=(9.6, 6.4), facecolor="white")
    ax = fig.add_axes([0.135, 0.14, 0.695, 0.69])
    fig.text(0.055, 0.922, f"Case {number}   ·   Time to detection by BPOLY thickness",
             fontsize=18, weight="bold", color=INK)
    fig.text(0.055, 0.87, f"{GEOMETRIES[number].span} cm from source to detector"
             f"    ·    Source {SOURCE_RATE:,} n/s    ·    Threshold B + 4√B (B = background counts)",
             fontsize=10.5, color=MUTED)

    # Use the same time range for both cases so distances can be compared directly.
    low = min(y[0] for y in curves.values()) / 2
    high = max(y[-1] for y in curves.values()) * 2
    ax.set(xscale="log", yscale="log", xlim=(BACKGROUND[0], BACKGROUND[-1]), ylim=(low, high))
    xticks = [0.01, 0.02, 0.03, 0.05, 0.1, 0.2, 0.3, 0.5, 1]
    ax.set_xticks(xticks, [f"{x:g}" for x in xticks])
    ax.yaxis.set_major_locator(LogLocator(numticks=15))
    ax.yaxis.set_major_formatter(
        lambda y, _: f"{y:,.0f}" if y >= 1 else np.format_float_positional(y, precision=1, fractional=False, trim="-")
    )
    ax.yaxis.set_minor_locator(NullLocator())
    ax.set_xlabel("Background rate (n/s)", fontsize=12, color=INK, labelpad=10)
    ax.set_ylabel("Time to detection (min)", fontsize=12, color=INK, labelpad=10)
    ax.tick_params(which="both", colors=MUTED, labelsize=10, pad=5, length=3)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["bottom", "left"]].set_color("#9bafb5")
    ax.grid(color="#dce5e8", linewidth=0.8)
    ax.set_axisbelow(True)

    for d, (color, marker) in STYLES.items():
        minutes = curves[number, d]
        ax.plot(BACKGROUND, minutes, color=color, linewidth=2.3, marker=marker,
                markevery=100, markersize=6, markeredgecolor="white", clip_on=False, zorder=3)
        ax.annotate(f"{d} cm", (BACKGROUND[-1], minutes[-1]), xytext=(10, 0),
                    textcoords="offset points", va="center", weight="bold", color=color,
                    fontsize=12, annotation_clip=False)
    return fig


if __name__ == "__main__":
    curves = load_curves(FIGURES / "results.csv")
    for number in GEOMETRIES:
        path = FIGURES / f"detection-time-case{number}.png"
        plot_case(number, curves).savefig(path, dpi=200)
        print(path)
