import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter
import numpy as np
import openmc
from openmc.plotter import calculate_cexs

if not __package__:
    # Direct execution puts theory/ on the import path. Add the project root.
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from python.helpers import log_buffer


DENSITY_BPOLY     = 1.05        # [g/cm^3]
B_IN_BPOLY_WTFRAC = 0.05        # [-]
PU240_WATT_A      = 0.794930e6  # [eV]
PU240_WATT_B      = 4.68927e-6  # [1/eV]
TEMPERATURE       = 294.0       # [K]
E_MIN, E_MAX      = 1e-2, 20e6  # plotted energy range [eV]


def scientific_tick(value, _position):
    label = np.format_float_scientific(value, precision=5, trim="-", exp_digits=1)
    return label.replace("e+", "e")


def save_energy_plot(ax, filename):
    ax.set_xlim(*log_buffer(E_MIN, E_MAX))
    ax.xaxis.set_major_formatter(scientific_tick)
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("Neutron energy [eV]")
    ax.grid(which="major", alpha=0.2)

    output = Path(__file__).resolve().parents[1] / "figures" / filename
    output.parent.mkdir(exist_ok=True)
    ax.figure.savefig(output)


@plt.rc_context({"text.parse_math": False})
def plot_microscopic_xs(material, energy, capture, elastic, absorption):
    """Plot atom-averaged microscopic cross sections in barns."""
    densities = material.get_nuclide_atom_densities()  # atoms/(barn cm)
    atom_density = sum(densities.values())
    span = (energy >= E_MIN) & (energy <= E_MAX)
    energy = energy[span]

    _, ax = plt.subplots(layout="constrained")
    ax.loglog(energy, elastic[span] / atom_density, label="Elastic (2)")
    ax.loglog(energy, capture[span] / atom_density, label="Capture (102)")
    ax.loglog(energy, absorption[span] / atom_density, label="Absorption (27)")

    ax.set_ylim(*log_buffer(1e-5, 1e2))
    ax.yaxis.set_major_formatter(scientific_tick)
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_ylabel("Microscopic cross section [barns]")
    # ax.set_title(f"Borated polyethylene\n{B_IN_BPOLY_WTFRAC:.0%} B by mass {TEMPERATURE:g} K")
    ax.legend(loc="lower left", handlelength=1, handletextpad=0.4,
              labelspacing=0.15, borderpad=0.2, borderaxespad=0.35)
    save_energy_plot(ax, "bpoly-xs.png")


def mean_scattering_cosine(material, energies):
    """Estimate the lab-frame mean cosine at each incident energy in one OpenMC run."""
    # One discrete source energy per bin, separated by geometric midpoints.
    edges = np.r_[0., np.sqrt(energies[:-1] * energies[1:]), E_MAX]
    probabilities = np.full(len(energies), 1 / len(energies))
    source_energy = openmc.stats.Discrete(energies, probabilities)
    sphere = openmc.Sphere(r=100., boundary_type="vacuum")
    cell = openmc.Cell(fill=material, region=-sphere)
    cell.temperature = TEMPERATURE
    model = openmc.Model(geometry=openmc.Geometry([cell]))
    model.settings.run_mode = "fixed source"
    model.settings.source = openmc.IndependentSource(energy=source_energy)
    model.settings.batches = 20
    model.settings.particles = 4_000 * len(energies)
    # OpenMC applies the energy cutoff after sampling the collision.
    model.settings.cutoff = {"energy_neutron": E_MAX}

    tally = openmc.Tally(name="First scatter")
    tally.filters = [
        openmc.CollisionFilter([1]), openmc.EnergyFilter(edges), openmc.LegendreFilter(1)
    ]
    tally.scores = ["scatter"]
    tally.estimator = "analog"
    model.tallies = [tally]

    with TemporaryDirectory() as workdir:
        path = model.run(cwd=workdir, output=False)
        with openmc.StatePoint(path, autolink=False) as sp:
            # P0 counts scattering events and P1 sums their direction cosines.
            p0, p1 = sp.get_tally(id=tally.id).mean.reshape(-1, 2).T
    if np.any(p0 == 0):
        raise RuntimeError(f"No scattering events at {energies[p0 == 0]} eV")
    return p1 / p0


def cosine_energy_grid(energy, elastic, mean_energy, modal_energy):
    """Include the two reported energies and narrow elastic resonances."""
    # OpenMC requires source energies strictly below the library's upper limit.
    span = (energy >= E_MIN) & (energy < E_MAX)
    energy, elastic = energy[span], elastic[span]
    peaks = (elastic[1:-1] > elastic[:-2]) & (elastic[1:-1] >= elastic[2:])
    return np.unique(np.r_[
        np.geomspace(E_MIN, 1e6, 241), np.geomspace(1e6, energy[-1], 241),
        energy[1:-1][peaks], mean_energy, modal_energy,
    ])


def plot_mean_cosine(energies, mu):
    _, ax = plt.subplots(layout="constrained")
    ax.semilogx(energies, mu)
    ax.set_ylabel(r"Mean scattering cosine $\bar{\mu}$")
    save_energy_plot(ax, "bpoly-mu.png")


def main():

    # Define borated polyethylene
    H = openmc.data.atomic_weight("H")
    C = openmc.data.atomic_weight("C")

    h_in_ch2_wtfrac = 2*H / (2*H + C)

    m_bpoly = openmc.Material(name="Borated polyethylene")
    m_bpoly.add_element("B", B_IN_BPOLY_WTFRAC, "wo")
    m_bpoly.add_element("H", (1 - B_IN_BPOLY_WTFRAC) * h_in_ch2_wtfrac, "wo")
    m_bpoly.add_element("C", (1 - B_IN_BPOLY_WTFRAC) * (1 - h_in_ch2_wtfrac), "wo")
    m_bpoly.set_density("g/cm3", DENSITY_BPOLY)

    # Omit S(a,b) here so OpenMC returns MT 2 directly across the full grid.
    # Material cross sections are macroscopic [1/cm].
    E, (capture, elastic, absorption) = calculate_cexs(
        m_bpoly, [102, 2, 27], temperature=TEMPERATURE
    )

    # Interpolate onto a finer energy grid [eV]
    energy = np.union1d(E[E <= E_MAX], np.geomspace(1e-5, E_MAX, 100_000))

    # Pu-240 Watt spectrum
    a = PU240_WATT_A
    b = PU240_WATT_B

    spectrum = np.exp(-energy/a) * np.sinh(np.sqrt(b*energy))

    normalization = np.trapezoid(spectrum, energy)
    mean_energy = np.trapezoid(energy * spectrum, energy) / normalization
    modal_energy = energy[np.argmax(spectrum)]
    atom_density = sum(m_bpoly.get_nuclide_atom_densities().values())  # atoms/(barn cm)

    def evaluations(grid, values):
        average = np.trapezoid(np.interp(energy, grid, values) * spectrum, energy) / normalization
        return (
            ("Spectrum average", average),
            ("At mean energy", np.interp(mean_energy, grid, values)),
            ("At modal energy", np.interp(modal_energy, grid, values)),
        )

    print(f"Pu-240 Watt spectrum at {TEMPERATURE:g} K")
    print(f"Average energy: {mean_energy / 1e6:.4f} MeV")
    print(f"Modal energy:   {modal_energy / 1e6:.4f} MeV")
    print(f"{'Reaction':<28} {'Evaluation':<18} {'Macro [1/cm]':>14} "
          f"{'Micro [barns/atom]':>20} {'Mean free path [cm]':>20}")
    absorption_by_eval = dict(evaluations(E, absorption))
    for reaction, rows in (
        ("Elastic scattering (MT 2)", evaluations(E, elastic)),
        ("Radiative capture (MT 102)", evaluations(E, capture)),
        ("Absorption (MT 27)", absorption_by_eval.items()),
    ):
        for evaluation, macro_xs in rows:
            micro_xs = macro_xs / atom_density
            mean_free_path = 1 / macro_xs if macro_xs != 0 else np.inf
            print(f"{reaction:<28} {evaluation:<18} {macro_xs:14.6e} "
                  f"{micro_xs:20.6e} {mean_free_path:20.6e}")

    plot_microscopic_xs(m_bpoly, E, capture, elastic, absorption)

    # Use the same bound-hydrogen scattering law as main.py for angular sampling.
    m_bpoly.add_s_alpha_beta("c_H_in_CH2")
    mu_energy = cosine_energy_grid(E, elastic, mean_energy, modal_energy)
    mu = mean_scattering_cosine(m_bpoly, mu_energy)
    print(f"\n{'Evaluation':<18} {'Mean scattering cosine (mu)':>28}")
    for evaluation, value in evaluations(mu_energy, mu):
        print(f"{evaluation:<18} {value:28.6e}")

    # Apply theory.py's elastic transport correction before averaging over the spectrum.
    grid = np.union1d(energy, mu_energy)
    transport = np.interp(grid, E, absorption) + np.interp(grid, E, elastic) * (
        1 - np.interp(grid, mu_energy, mu)
    )
    print(f"\n{'Evaluation':<18} {'Transport XS [1/cm]':>20} {'Transport MFP [cm]':>20} "
          f"{'Diffusion coeff. [cm]':>22} {'Diffusion length [cm]':>22}")
    for evaluation, sigma_tr in evaluations(grid, transport):
        sigma_a = absorption_by_eval[evaluation]
        lambda_tr = 1 / sigma_tr if sigma_tr != 0 else np.inf
        D = lambda_tr / 3
        L = np.sqrt(D / sigma_a) if sigma_a != 0 else np.inf
        print(f"{evaluation:<18} {sigma_tr:20.6e} {lambda_tr:20.6e} {D:22.6e} {L:22.6e}")

    plot_mean_cosine(mu_energy, mu)
    plt.show()


if __name__ == "__main__":
    main()
