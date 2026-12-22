"""Run with python pu240_detector.py in openmc-env with OPENMC_CROSS_SECTIONS set.

Each transport run writes an interactive HTML report beside its statepoint.
Use --plot to print the setup and save both central slices without transport.
All lengths are in cm. The source, shield center and detector center lie on +x
starting at the origin. Dimensions and material properties are example inputs.
"""
import argparse
import math
from pathlib import Path

import openmc

from visualize_statepoint import TALLY as TALLY_NAME, write_report

SOURCE_RATE_N_PER_S = 1.0  # Total neutrons/s over 4 pi, not fissions/s or Bq
R_1 = 20.0                 # Origin to shield front
D = 5.0                    # Shield thickness
R_2 = 10.0                 # Shield back to detector front
SHIELD_SIDE = 100.0
DETECTOR_SIDE = 23.6
DETECTOR_THICKNESS = 0.1
AIR_MARGIN = 1.0           # Minimum clearance to the vacuum boundary
BORON_WEIGHT_FRACTION = 0.05  # Natural elemental boron in polyethylene
SHIELD_DENSITY = 1.0          # g/cm^3

BATCHES = 50
PARTICLES_PER_BATCH = 100_000
OUTPUT = Path(__file__).resolve().parent / "pu240_run"


def square_region(side):
    """Square cross section centered on the x-axis."""
    h = side / 2
    return (+openmc.YPlane(y0=-h) & -openmc.YPlane(y0=h)
            & +openmc.ZPlane(z0=-h) & -openmc.ZPlane(z0=h))


def build_geometry(r_1=R_1, d=D, r_2=R_2):
    if min(r_1, d, SHIELD_SIDE, DETECTOR_SIDE, DETECTOR_THICKNESS, AIR_MARGIN) <= 0 or r_2 < 0:
        raise ValueError("Lengths must be positive, except r_2 may also be zero.")
    if not 0 < BORON_WEIGHT_FRACTION < 1 or SOURCE_RATE_N_PER_S <= 0:
        raise ValueError("Use a boron fraction in (0, 1) and a positive source rate.")

    shield_back = openmc.XPlane(x0=r_1 + d)
    shield_region = +openmc.XPlane(x0=r_1) & -shield_back & square_region(SHIELD_SIDE)
    shield = openmc.Cell(name="Shield", region=shield_region)

    x_front = r_1 + d + r_2
    front = shield_back if r_2 == 0 else openmc.XPlane(x0=x_front)
    x_back = x_front + DETECTOR_THICKNESS
    detector_region = +front & -openmc.XPlane(x0=x_back) & square_region(DETECTOR_SIDE)
    # An air-filled scoring slab measures incidence without perturbing transport.
    detector = openmc.Cell(name="Detector", region=detector_region)

    # Center the cube halfway between the source and the detector back.
    center_x = x_back / 2
    half = max(x_back, SHIELD_SIDE, DETECTOR_SIDE) / 2 + AIR_MARGIN
    outer = openmc.model.RectangularParallelepiped(
        center_x - half, center_x + half, -half, half, -half, half,
        boundary_type="vacuum",
    )
    surroundings = openmc.Cell(name="Surrounding air", region=-outer & ~shield_region & ~detector_region)

    return openmc.Geometry([surroundings, shield, detector]), front, detector


def build_model(r_1=R_1, d=D, r_2=R_2):
    geometry, front, detector = build_geometry(r_1, d, r_2)
    air = openmc.Material(name="Dry air")
    air.set_density("g/cm3", 0.001205)
    for symbol, fraction in (("N", 0.7553), ("O", 0.2318), ("Ar", 0.0129)):
        air.add_element(symbol, fraction, "wo")

    poly = openmc.Material(name="Borated polyethylene")
    poly.set_density("g/cm3", SHIELD_DENSITY)
    # Split the remaining mass according to the CH2 repeat unit.
    h_mass = 2 * openmc.data.atomic_weight("H")
    h_fraction = h_mass / (h_mass + openmc.data.atomic_weight("C"))
    poly.add_element("B", BORON_WEIGHT_FRACTION, "wo")
    poly.add_element("H", (1 - BORON_WEIGHT_FRACTION) * h_fraction, "wo")
    poly.add_element("C", (1 - BORON_WEIGHT_FRACTION) * (1 - h_fraction), "wo")
    poly.add_s_alpha_beta("c_H_in_CH2")

    for cell in geometry.get_all_cells().values():
        cell.fill = poly if cell.name == "Shield" else air

    settings = openmc.Settings()
    settings.run_mode = "fixed source"
    settings.batches = BATCHES
    settings.particles = PARTICLES_PER_BATCH
    # Pu-240 spontaneous fission, JAERI-1347 Table 3.6, converted to eV and 1/eV.
    # https://jopss.jaea.go.jp/pdfdata/JAERI-1347.pdf#page=38
    settings.source = openmc.IndependentSource(
        particle="neutron", space=openmc.stats.Point((0, 0, 0)),
        angle=openmc.stats.Isotropic(),
        energy=openmc.stats.Watt(a=0.794930e6, b=4.68927e-6),
    )

    # CellFilter selects the destination cell. Only +x crossings into the
    # square through its front plane contribute, including scattered neutrons.
    tally = openmc.Tally(name=TALLY_NAME)
    tally.filters = [openmc.SurfaceFilter(front), openmc.CellFilter(detector)]
    tally.scores = ["current"]
    return openmc.Model(geometry=geometry,
                        settings=settings, tallies=[tally])


def preview(geometry, r_1=R_1, d=D, r_2=R_2, output=OUTPUT):
    """Draw the cube and axis-aligned slabs from their OpenMC bounds."""
    from matplotlib.figure import Figure
    from matplotlib.patches import Rectangle

    cells = {cell.name: cell for cell in geometry.get_all_cells().values()}
    lower, upper = geometry.bounding_box
    side = upper[0] - lower[0]
    print(f"Pu-240 isotropic point source at (0, 0, 0), {SOURCE_RATE_N_PER_S:g} n/s")
    print(f"Air inside a {side:g} cm cube with six vacuum faces")
    print(f"Borated polyethylene: {BORON_WEIGHT_FRACTION:.2%} B by mass, "
          f"{SHIELD_DENSITY:g} g/cm³")
    print(f"r_1 = {r_1:g} cm, d = {d:g} cm, r_2 = {r_2:g} cm")
    slabs = {"Shield": "#187c78", "Detector": "#ca401c"}
    for name in slabs:
        low, high = cells[name].bounding_box
        print(f"{name} (cm): " + ", ".join(
            f"{axis} = [{a:g}, {b:g}]" for axis, a, b in zip("xyz", low, high)))
    print(f"Tally: {TALLY_NAME}, area = {DETECTOR_SIDE**2:g} cm²")
    print(f"Transport settings: {BATCHES} batches × {PARTICLES_PER_BATCH} neutrons")

    for view, vertical, cut in [("plan", 1, "z"), ("elevation", 2, "y")]:
        axis = "xyz"[vertical]
        fig = Figure(figsize=(8, 8), layout="constrained")
        ax = fig.subplots()
        ax.add_patch(Rectangle((lower[0], lower[vertical]), side, side,
                            facecolor="#eaf3fa",
                            edgecolor="#506779", label="Air · vacuum boundary"))
        for name, color in slabs.items():
            low, high = cells[name].bounding_box
            size = high - low
            ax.add_patch(Rectangle((low[0], low[vertical]), size[0], size[vertical],
                                   color=color, linewidth=1, label=name))
        ax.plot(0, 0, "*", color="#572583", markersize=12, label="Pu-240")
        pad = 0.02 * side
        ax.set(aspect="equal", xlim=(lower[0] - pad, upper[0] + pad),
               ylim=(lower[vertical] - pad, upper[vertical] + pad),
               xlabel="x (cm)", ylabel=f"{axis} (cm)",
               title=f"{view.title()} · x{axis} slice at {cut} = 0 cm")
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.09), ncol=4,
                  frameon=False)
        path = output / f"{view}.png"
        fig.savefig(path, dpi=220)
        print(f"Saved {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plot", action="store_true",
                        help="Print the model and save plan and elevation PNGs without transport.")
    parser.add_argument("--r_1", "--r1", type=float, default=R_1, help="Source to shield (cm)")
    parser.add_argument("--d", type=float, default=D, help="Shield thickness (cm)")
    parser.add_argument("--r_2", "--r2", type=float, default=R_2, help="Shield to detector (cm)")
    parser.add_argument("--output", type=Path, default=OUTPUT, help="Run directory")
    args = parser.parse_args()
    lengths = (args.r_1, args.d, args.r_2)
    if not all(map(math.isfinite, lengths)) or args.r_1 <= 0 or args.d <= 0 or args.r_2 < 0:
        parser.error("Use finite lengths with r_1 > 0, d > 0 and r_2 >= 0.")
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    if args.plot:
        geometry, _, _ = build_geometry(*lengths)
        preview(geometry, *lengths, output=output)
        return
    model = build_model(*lengths)
    model.export_to_xml(directory=output)
    openmc.run(cwd=output)
    results = write_report(output / f"statepoint.{BATCHES}.h5", SOURCE_RATE_N_PER_S)
    mean, sigma = results["mean"], results["se"]

    rate = mean * SOURCE_RATE_N_PER_S
    error = sigma * SOURCE_RATE_N_PER_S
    area = DETECTOR_SIDE**2
    print("\nDetector front face (± one Monte Carlo standard error)")
    print(f"Entries per source neutron: {mean:.6g} ± {sigma:.3g}")
    print(f"Incoming current: {rate:.6g} ± {error:.3g} n/s")
    print(f"Average current density: {rate/area:.6g} ± {error/area:.3g} n/(cm² s)")
    if mean == 0:
        print("No entries scored. Increase particle histories before interpreting this result.")


if __name__ == "__main__":
    main()
