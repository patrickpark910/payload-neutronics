import numpy as np
import openmc
from openmc.plotter import calculate_cexs


DENSITY_BPOLY     = 1.05        # [g/cm^3]
B_IN_BPOLY_WTFRAC = 0.05        # [-]
PU240_WATT_A      = 0.794930e6  # [eV]
PU240_WATT_B      = 4.68927e-6  # [1/eV]


def main():

    # Define borated polyethylene
    H = openmc.data.atomic_weight("H")
    C = openmc.data.atomic_weight("C")

    h_in_ch2_wtfrac = 2*H / (2*H + C)

    m_bpoly = openmc.Material(name="Borated polyethylene")
    m_bpoly.add_element("B", B_IN_BPOLY_WTFRAC, "wo")
    m_bpoly.add_element("H", (1 - B_IN_BPOLY_WTFRAC) * h_in_ch2_wtfrac, "wo")
    m_bpoly.add_element("C", (1 - B_IN_BPOLY_WTFRAC) * (1 - h_in_ch2_wtfrac), "wo")
    m_bpoly.add_s_alpha_beta("c_H_in_CH2")
    m_bpoly.set_density("g/cm3", DENSITY_BPOLY)

    # Look up macroscopic absorption cross section [1/cm]
    E, xs = calculate_cexs(m_bpoly, ["absorption"], temperature=294.)

    # Interpolate onto a finer energy grid [eV]
    energy = np.union1d(E[E <= 20e6], np.geomspace(1e-5, 20e6, 100000))
    sigma_a = np.interp(energy, E, xs[0])

    # Pu-240 Watt spectrum
    a = PU240_WATT_A
    b = PU240_WATT_B

    spectrum = np.exp(-energy/a) * np.sinh(np.sqrt(b*energy))

    # Spectrum-weighted macroscopic absorption cross section
    macro_xs = (
        np.trapezoid(sigma_a * spectrum, energy)
        / np.trapezoid(spectrum, energy)
    )

    print(f"MACRO_XS_BPOLY = {macro_xs:.6e}  # [1/cm]")


if __name__ == "__main__":
    main()