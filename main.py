import argparse
import numpy as np
from decimal import Decimal, InvalidOperation
from itertools import product
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import openmc

from python.helpers import *
from python.visualize_statepoint import DETECTOR_TALLY, write_report


# Defaults for user arguments
R1 =  75
D  =  50
R2 =  75
N_PARTICLES = int(1e5)
N_CYCLES    = 100

""" Other constants """

# Dummy dimensions for the shield and detector
FACE_LENGTH_SHIELD   = 100  # [cm] bpoly shield face length 
FACE_LENGTH_DETECTOR = np.sqrt(26.4)  # [cm] detector face area for fission neutrons is 26.4 cm^2 per OEM-spec (original manufacturer equipment specification)
THICK_DETECTOR       =   1  # [cm] detector thickness

# Densities
DENSITY_AIR     = 0.001205  # [g/cm^3]
DENSITY_BPOLY   = 1.05      # [g/cm^3]

# Weight fraction of boron in borated polyethylene (bpoly, CH2)
B_IN_BPOLY_WTFRAC = 0.05  

# Coefficients for the Pu-240 Watt spectrum, from JAERI-1347 Table 3.6
# https://jopss.jaea.go.jp/pdfdata/JAERI-1347.pdf#page=38
PU240_WATT_A = 0.794930e6  # [eV]
PU240_WATT_B = 4.68927e-6  # [1/eV]


def create_model(r1=R1, d=D, r2=R2, air_gap=1, n_particles=N_PARTICLES, n_cycles=N_CYCLES):
    """
    Create an OpenMC model for the neutron transport simulation.

    Args:
        r1 (float): Point source to shield distance [cm]
        d (float): Shield thickness [cm]
        r2 (float): Shield to detector distance [cm]
        air_gap (float): Air gap around the geometry [cm]
        n_particles (int): Number of particles per cycle
        n_cycles (int): Number of cycles
    
    Returns:
        openmc.Model: The created OpenMC model
    """

    # --------------------
    # MATERIALS
    # --------------------

    materials = openmc.Materials()

    """ Air """
    m_air = openmc.Material(name="Air")
    m_air.add_element('N', 0.78)
    m_air.add_element('O', 0.21)
    m_air.set_density('g/cm3', DENSITY_AIR)

    """ Borated polyethylene (boly) """
    h_in_ch2_wtfrac = 2 * openmc.data.atomic_weight("H") / (2 * openmc.data.atomic_weight("H") + openmc.data.atomic_weight("C"))  # (2*1) / (2*1 + 12)  
    m_bpoly = openmc.Material(name="Borated polyethylene")
    m_bpoly.add_element("B", B_IN_BPOLY_WTFRAC, "wo")
    m_bpoly.add_element("H", (1 - B_IN_BPOLY_WTFRAC) * h_in_ch2_wtfrac, "wo")
    m_bpoly.add_element("C", (1 - B_IN_BPOLY_WTFRAC) * (1 - h_in_ch2_wtfrac), "wo")
    m_bpoly.add_s_alpha_beta("c_H_in_CH2")
    m_bpoly.set_density('g/cm3', DENSITY_BPOLY)


    # --------------------
    # GEOMETRY
    # --------------------
    
    geometry = openmc.Geometry()

    """ Surfaces """
    #            openmc.model.RectangularParallelepiped(xmin, xmax, ymin, ymax, zmin, zmax)
    # s_shield = written below
    s_detector = openmc.model.RectangularParallelepiped(r1 + d + r2, r1 + d + r2 + THICK_DETECTOR, -FACE_LENGTH_DETECTOR / 2, FACE_LENGTH_DETECTOR / 2, -FACE_LENGTH_DETECTOR / 2, FACE_LENGTH_DETECTOR / 2)
    s_air      = openmc.model.RectangularParallelepiped(-air_gap, r1 + d + r2 + THICK_DETECTOR + air_gap, 
                                                        -max(FACE_LENGTH_SHIELD, FACE_LENGTH_DETECTOR) / 2 - air_gap, max(FACE_LENGTH_SHIELD, FACE_LENGTH_DETECTOR) / 2 + air_gap, 
                                                        -max(FACE_LENGTH_SHIELD, FACE_LENGTH_DETECTOR) / 2 - air_gap, max(FACE_LENGTH_SHIELD, FACE_LENGTH_DETECTOR) / 2 + air_gap,
                                                        boundary_type="vacuum")
    
    """ Cells """
    c_detector = openmc.Cell(name="Detector", fill=m_air,    region=-s_detector, )  
    
    # Shield is bpoly unless d <= 0 in which case it is omitted from the model
    if d > 0:
        s_shield   = openmc.model.RectangularParallelepiped(r1, r1 + d, -FACE_LENGTH_SHIELD / 2, FACE_LENGTH_SHIELD / 2, -FACE_LENGTH_SHIELD / 2, FACE_LENGTH_SHIELD / 2)
        c_shield = openmc.Cell(name="Shield", fill=m_bpoly, region=-s_shield)
        c_air    = openmc.Cell(name="Air",      fill=m_air,    region=-s_air & +s_shield & +s_detector)
        geometry.root_universe = openmc.Universe(cells=[c_air, c_shield, c_detector])
    else:
        c_air    = openmc.Cell(name="Air",      fill=m_air,    region=-s_air & +s_detector)
        geometry.root_universe = openmc.Universe(cells=[c_air, c_detector])


    # --------------------
    # SETTINGS
    # --------------------

    settings = openmc.Settings()
    settings.run_mode = "fixed source"
    settings.particles = n_particles
    settings.batches = n_cycles

    # Pu-240 spontaneous fission Watt spectrum
    # JAERI-1347 Table 3.6: https://jopss.jaea.go.jp/pdfdata/JAERI-1347.pdf#page=38
    settings.source = openmc.IndependentSource(particle="neutron", space=openmc.stats.Point((0, 0, 0)),
                                               angle=openmc.stats.Isotropic(),
                                               energy=openmc.stats.Watt(a=PU240_WATT_A, b=PU240_WATT_B),)  


    # --------------------
    # TALLIES
    # --------------------

    tally = openmc.Tally(name=DETECTOR_TALLY)
    tally.filters = [openmc.SurfaceFilter(s_detector.xmin), openmc.CellFilter(c_detector)]  # SurfaceFilter selects only front plane (-x face) crossings 
    tally.scores = ["current", "flux"]
    tallies = openmc.Tallies([tally])

    return openmc.Model(geometry=geometry, materials=materials, settings=settings, tallies=tallies)


def preview(geometry, output_filepath):
    """ Save plan and elevation views of the geometry. """

    """
    Save plan and elevation views of the geometry.

    Args:
        r1 (float): Point source to shield distance [cm]
        d (float): Shield thickness [cm]
        r2 (float): Shield to detector distance [cm]
        air_gap (float): Air gap around the geometry [cm]
        n_particles (int): Number of particles per cycle
        n_cycles (int): Number of cycles
    
    Returns:
        openmc.Model: The created OpenMC model
    """

    colors = {"Air": "#eaf3fa", "Shield": "#c963ff", "Detector": "#ff2d2d"}

    # for view, i in [("plan", 1), ("elevation", 2)]:
    fig, ax = plt.subplots(figsize=(10, 6))

    """ Draw cells """
    for cell in geometry.get_all_cells().values():
        lower, upper = cell.bounding_box
        size = upper - lower

        ax.add_patch(Rectangle((lower[0], lower[1]), size[0], size[1],
                                color=colors[cell.name], label=cell.name,
                                zorder=0 if cell.name == "Air" else 1))

    """ Draw point source """
    ax.plot(0, 0, '*', color='purple', markersize=12, label="Pu-240")
    ax.set_aspect('equal')
    ax.set_xlabel("x [cm]")
    ax.set_ylabel("y [cm]")
    ax.set_title("plan".capitalize())
    ax.legend()

    fig.savefig(output_filepath / f"plan.png", dpi=300, bbox_inches='tight')
    plt.close(fig)


def particle_count(value):
    try:
        count = Decimal(value)
    except InvalidOperation:
        raise argparse.ArgumentTypeError("Expected a particle count such as 1000000 or 1e6") from None
    if not count.is_finite() or count <= 0 or count != count.to_integral_value():
        raise argparse.ArgumentTypeError("Particle count must be a positive integer")
    return int(count)


def main():

    """ User arguments in command line interface (CLI) """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-c", "--case", type=int, help="Case number: 1-2")
    parser.add_argument("-po", "--plot-only", action="store_true",
                        help="Print the model and save plan and elevation PNGs without transport.")
    parser.add_argument("-r1", type=float, nargs='+', default=[R1], help="Source to shield (cm)")
    parser.add_argument("-d",  type=float, nargs='+', default=[D],  help="Shield thickness (cm)")
    parser.add_argument("-r2", type=float, nargs='+', default=[R2], help="Shield to detector (cm)")
    parser.add_argument("-np", "--n_particles", type=particle_count, default=N_PARTICLES,
                        help="Number of particles per cycle (e.g. 1000000 or 1e6)")
    parser.add_argument("-nc", "--n_cycles",    type=int, default=N_CYCLES,    help="Number of cycles")
    args = parser.parse_args()

    for case, r1, d, r2 in product([args.case], args.r1, args.d, args.r2):
        
        """ Set model name and output directory """
        m, e = f"{args.n_particles:e}".split("e")
        particles = f"{float(m):g}e{int(e)}"

        current_run = f"payload{case}_Ra{r1:04.1f}_d{d:04.1f}_Rb{r2:04.1f}_{particles}x{args.n_cycles:g}"
        output_filepath = Path("outputs") / current_run
        output_filepath.mkdir(parents=True, exist_ok=True)

        """ Create OpenMC model and export to XML"""
        openmc.reset_auto_ids()
        model = create_model(r1=r1, d=d, r2=r2, n_particles=args.n_particles, n_cycles=args.n_cycles)
        model.export_to_xml(directory=output_filepath)
        
        """ Preview geometry and run simulation """ 
        if args.plot_only:
            preview(model.geometry, output_filepath)
            # continue

        """ Run the simulation """
        print(f"\n{C.CYAN}========== {current_run} =========={C.END}\n")
        if not has_statepoint(output_filepath, cycle=args.n_cycles):
            openmc.run(cwd=output_filepath)
        else:
            print(f"{C.YELLOW}Comment.{C.END} Statepoint file for {current_run} already exists. Skipping simulation.")

        """ Generate interactive HTML report """
        print(f"{C.YELLOW}Comment.{C.END} Creating HTML report for {current_run}...")
        write_report(output_filepath / f"statepoint.{args.n_cycles}.h5")
        
        


if __name__ == "__main__":
    main()