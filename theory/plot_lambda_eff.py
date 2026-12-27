"""Plot the effective attenuation length from adjacent OpenMC current tallies."""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


HERE = Path(__file__).resolve().parent
LAMBDA_TR = 4.749056  # cm, spectrum-averaged transport MFP from bpoly_xs.py


def attenuation_lengths(rows):
    rows = np.sort(rows, order="d")
    d, current = rows["d"], rows["current"]
    midpoint = (d[:-1] + d[1:]) / 2
    log_drop = np.log(current[:-1] / current[1:])
    length = np.diff(d) / log_drop

    # Upper estimate of the linearized standard error with unknown run correlations.
    rse = rows["current_std"] / current
    error = length * (rse[:-1] + rse[1:]) / log_drop
    return midpoint, length, error


def main():
    data = np.genfromtxt(
        HERE.parent / "figures" / "results.csv", delimiter=",", names=True,
        usecols=("case", "d", "current", "current_std"),
    )
    fig, ax = plt.subplots(figsize=(8.6, 5.2))
    fig.subplots_adjust(left=0.09, right=0.975, top=0.87, bottom=0.18)
    zoom = ax.inset_axes([0.31, 0.51, 0.38, 0.39])

    for panel in (ax, zoom):
        panel.grid(axis="y", color="#e2e7ea", lw=0.6)
        panel.axhline(LAMBDA_TR, ls="--", color="#007860", lw=1.2,
                      label=r"Transport mean free path $\lambda_{tr}$ = 4.75 cm")
    ax.axvspan(8, 15, color="#e4f3ef", zorder=-1)
    ax.axvspan(50, 70, color="#f4f5f7", zorder=-1)
    ax.text(60, 23, "Case 2 only", color="#596575", ha="center")
    for case, label, color, marker, size in (
        (1, "Case 1 (100 cm)", "#145b9e", "o", 3.6),
        (2, "Case 2 (200 cm)", "#bd501c", "^", 4.8),
    ):
        x, length, error = attenuation_lengths(data[data["case"] == case])
        for panel in (ax, zoom):
            panel.errorbar(x, length, yerr=error, fmt=marker, color=color,
                           ms=size, capsize=2, elinewidth=0.9, label=label,
                           zorder=5 - case)

    ax.set(xlim=(0, 70), ylim=(0, 26), xticks=np.arange(0, 71, 5),
           xlabel="Borated polyethylene thickness (cm)",
           ylabel=r"Effective attenuation length $\lambda_{\mathrm{eff}}$ (cm)")
    zoom.set(xlim=(8, 15), ylim=(3.75, 6), xticks=range(8, 16))
    zoom.set_title("8–15 cm detail", fontsize=10)
    zoom.tick_params(labelsize=8, top=False, right=False)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.02), ncol=3,
              frameon=False, fontsize=10)
    fig.text(0.5, 0.037, "Points mark interval midpoints. Bars show conservative "
             "first-order estimates of one standard error.", ha="center", fontsize=9)
    for extension in ("png", "pdf"):
        fig.savefig(HERE / f"lambda-eff-vs-bpe.{extension}", dpi=300)
    plt.show()


if __name__ == "__main__":
    main()
