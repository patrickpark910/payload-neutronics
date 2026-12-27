"""Run this script from the payload-neutronics project root."""
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter
import numpy as np
from scipy.interpolate import PchipInterpolator

if __package__:
    from .theory import theory_exponential
else:
    from theory import theory_exponential


# Case 1 constants from theory.py
TOTAL_DISTANCE = 100.0     # cm
SOURCE_RATE    = 100_000   # n/s
DETECTOR_AREA  = 26.4      # cm^2
X_MIN = 0.1  # cm
X_MAX = 25   # cm
X_MARGIN = 0.03
# Spectrum averages from bpoly_xs.py [cm]
LAMBDA_EL = 2.229665
LAMBDA_TR = 4.749056
LAMBDA_ABS = 3092.386
HERE = Path(__file__).resolve().parent

# (D, L) in cm from bpoly_xs.py
MODELS = {
    # "Spectrum average": (1.583019, 69.96645),
    # "Mean energy (1.9332 MeV)": (2.124232, 77.71918),
    "1-group diffusion, E = 0.8 MeV": (1.334032, 83.49026),
}


def theory_diffusion(d, D, L, S=SOURCE_RATE):
    j_unshielded = S / (4 * np.pi * TOTAL_DISTANCE**2)
    T = 1 / (np.cosh(d / L) + (L / (4 * D) + D / L) * np.sinh(d / L))
    return j_unshielded * T * DETECTOR_AREA


def read_cases():
    data = np.genfromtxt(
        HERE.parent / "figures" / "results.csv", delimiter=",", names=True,
        usecols=("case", "d", "R_total", "current", "current_std"),
    )
    data = np.sort(data[data["d"] <= X_MAX], order="d")
    return data[data["case"] == 1], data[data["case"] == 2]


def write_uncollided_csv(path):
    """Case 1 uncollided current per source neutron."""
    import openmc
    from openmc.plotter import calculate_cexs

    # Any shielded Case 1 run contains both materials.
    runs = (HERE.parent / "outputs").glob("payload1_*/summary.h5")
    summary = openmc.Summary(next(p for p in runs if "_d00.0_" not in p.parent.name))
    materials = {m.name: m for m in summary.materials}
    Ea, (air,) = calculate_cexs(materials["Air"], ["total"], temperature=294.)
    Eb, (bpe,) = calculate_cexs(materials["Borated polyethylene"], ["total"], temperature=294.)

    # Pu-240 Watt spectrum on the combined cross-section grid.
    E = np.union1d(Ea, Eb)
    E = np.union1d(E[(E >= 1e-5) & (E <= 20e6)], np.geomspace(1e-5, 20e6, 200_000))
    air = np.interp(E, Ea, air)
    bpe = np.interp(E, Eb, bpe)
    spectrum = np.exp(-E / 794930.) * np.sinh(np.sqrt(4.68927e-6 * E))
    spectrum /= np.trapezoid(spectrum, E)

    # Integrate over the square detector face using 6-point Gauss quadrature.
    R = TOTAL_DISTANCE
    x, w = np.polynomial.legendre.leggauss(6)
    half = np.sqrt(DETECTOR_AREA) / 2
    sec = np.sqrt(1 + (half / R)**2 * (x[:, None]**2 + x[None, :]**2))
    solid_angle = half**2 * np.outer(w, w) / (4 * np.pi * R**2 * sec**3)

    rows = []
    for d in range(51):  # Keep the full 0–50 cm table regardless of plot limits.
        tau = air * (R - d) + bpe * d
        direct = 0.
        for s in np.unique(sec):
            transmission = np.trapezoid(spectrum * np.exp(-tau * s), E)
            direct += solid_angle[sec == s].sum() * transmission
        rows.append((d, direct))
    np.savetxt(path, rows, fmt="%d,%.10e", header="d_cm,uncollided_per_source", comments="")


def plot_shielding_v_current():
    case1, _ = read_cases()
    if not np.allclose(case1["R_total"], TOTAL_DISTANCE):
        raise ValueError("Case 1 distance differs from the diffusion model.")
    x = case1["d"]
    current = SOURCE_RATE * case1["current"]
    # Interpolate once in physical thickness. Only the display scale changes.
    openmc_curve = PchipInterpolator(x, current, extrapolate=False)

    for scale, suffix in (("linear", "linear"), ("log", "logx")):
        xmin = X_MIN if scale == "log" else 0
        measured = x[x >= xmin]
        sample = np.geomspace if scale == "log" else np.linspace
        d = np.union1d(measured, sample(xmin, X_MAX, 1001))

        fig, ax = plt.subplots()
        ax.set_xscale(scale)
        ax.plot(d, openmc_curve(d), "-o", lw=1, ms=4, zorder=3,
                markevery=np.searchsorted(d, measured).tolist(), label="OpenMC transport")
        for label, (D, L) in MODELS.items():
            ax.plot(d, theory_diffusion(d, D, L), lw=1, label=label)
        ax.plot(d, theory_exponential(d, S=SOURCE_RATE), "--", lw=1,
                label="1-group exponential, E = 0.8 MeV")

        if scale == "log":
            ax.set_xticks([0.1, 0.2, 0.5, 1, 2, 5, 10, 20, X_MAX])
            ax.xaxis.set_major_formatter("{x:g}")
            ax.xaxis.set_minor_formatter(NullFormatter())
        ax.margins(x=X_MARGIN)
        ax.set_xlabel("BPE thickness [cm]")
        ax.set_ylabel("Detector current [n/s]")
        ax.legend()
        fig.tight_layout()

        fig.savefig(HERE / f"diffusion-vs-openmc-{suffix}.png")

    plt.show()


def save(ax, ylabel, name, legend_title=None):
    pad = X_MARGIN * X_MAX
    ax.set(xlim=(-pad, X_MAX + pad), xlabel="BPE thickness [cm]", ylabel=ylabel)
    ax.legend(title=legend_title)
    ax.figure.tight_layout()
    ax.figure.savefig(HERE / f"{name}.png")
    ax.figure.savefig(HERE / f"{name}.pdf")


def transport_line(ax, value, label):
    ax.axhline(value, ls="--", color="C2", label=label)
    ax.annotate(f"{label} = {value:.3g}", (1, value), xycoords=("axes fraction", "data"),
                xytext=(-3, 8), textcoords="offset points", ha="right", color="C2", fontsize=8)


def main():
    case1, case2 = read_cases()
    _, length = plt.subplots()
    _, current = plt.subplots()
    _, slope = plt.subplots()

    for rows, label, marker in [(case1, "Case 1", "."), (case2, "Case 2", "x")]:
        d, I = rows["d"], rows["current"]
        mid = (d[:-1] + d[1:]) / 2
        sigma = np.log(I[:-1] / I[1:]) / np.diff(d)

        # Conservative first-order errors for potentially correlated runs.
        rse = rows["current_std"] / I
        error = (rse[:-1] + rse[1:]) / np.diff(d)
        length.errorbar(mid, 1 / sigma, yerr=error / sigma**2, fmt=marker, label=label)
        slope.errorbar(mid, sigma, yerr=error, fmt=marker, label=label)

    transport_line(length, LAMBDA_TR, r"$\lambda_{tr}$")
    save(length, r"$\lambda_{\mathrm{eff}}$ [cm]", "lambda-eff-vs-bpe")

    path = HERE / "uncollided-case1.csv"
    if not path.exists():
        write_uncollided_csv(path)
    x, direct = np.loadtxt(path, delimiter=",", skiprows=1, unpack=True)
    d = case1["d"]
    total = SOURCE_RATE * case1["current"]
    uncollided = SOURCE_RATE * np.interp(d, x, direct)
    current.plot(d, total, ".-", label="OpenMC total")
    current.plot(d, uncollided, ".-", label="Uncollided")
    current.plot(d, total - uncollided, ".-", label="Scattered")
    current.set_ylim(top=25)
    for x, label in [(LAMBDA_EL, r"$\lambda_{el}$"), (LAMBDA_TR, r"$\lambda_{tr}$")]:
        current.axvline(x, ymax=0.90, color="lightgray", zorder=0)
        current.text(x, 0.92, label, transform=current.get_xaxis_transform(), ha="center")
    current.annotate(rf"$\lambda_{{abs}}$ = {LAMBDA_ABS:.0f} cm", (1, 0.40), (0.52, 0.40),
                     xycoords="axes fraction", va="center", fontsize=8,
                     arrowprops=dict(arrowstyle="->", color="lightgray"))
    save(current, "Detector current [n/s]", "current-vs-bpe", legend_title="Case 1")

    transport_line(slope, 1 / LAMBDA_TR, r"$\Sigma_{tr}$")
    save(slope, r"$\Sigma_{\mathrm{eff}}$ [1/cm]", "sigma-eff-vs-bpe")
    plt.show()


if __name__ == "__main__":
    main()
