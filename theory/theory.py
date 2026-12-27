import numpy as np
import matplotlib.pyplot as plt

TOTAL_DISTANCE = 100      # [cm]
SOURCE_RATE    = 100_000  # [n/s]
DETECTOR_AREA  = 26.4     # [cm^2]

# At 0.80 MeV
MU           = 0.536119      # [-]
MACRO_XS_EL  = 5.382363e-01  # [1/cm] 
MACRO_XS_ABS = 1.913791e-04  # [1/cm]
MACRO_XS_TR  = MACRO_XS_ABS + MACRO_XS_EL * (1 - MU)
D            = 1 / 3 / MACRO_XS_TR
L            = np.sqrt(D / MACRO_XS_ABS)


def theory_exponential(d, S=SOURCE_RATE):
    """
    A placeholder function for theoretical computations.
    """

    # d = np.linspace(0, 50, num=200)
    r1 = (TOTAL_DISTANCE - d) / 2
    r2 = r1
    flux    = S / (4*np.pi * (r1 + d + r2)**2) * np.exp(-MACRO_XS_EL*d)
    current = flux * DETECTOR_AREA

    return current


def theory_diffusion(d, S=SOURCE_RATE):

    # d = np.linspace(0, 50, num=200)
    r1 = (TOTAL_DISTANCE - d) / 2
    r2 = r1
    R = d + r1 + r2

    # Unshielded current density [n/cm²/s]
    j_unshielded = S / (4 * np.pi * (r1 + d + r2)**2) #   

    # Diffusion transmission coefficient
    T = 1 / (np.cosh(d/L) + (L/(4*D) + D/L) * np.sinh(d/L))

    # Spreading
    G = 1 # (r1 + d)**2 / (r1 + d + r2)**2

    current = j_unshielded * T * G * DETECTOR_AREA

    return current


def calc_detect_time(b, current):
    detection_times  = 16 * b / current**2 / 60  # [min]
    return b, detection_times


def plot_shielding_v_current(list):
    """_summary_

    Args:
        x (_type_): _description_
        y (_type_): _description_
    """
    fig, ax = plt.subplots()

    for x, y, l in list:
        ax.plot(x, y, label=l)

    ax.set_xlabel("Bpoly thickness [cm]")
    ax.set_ylabel("Detector current [n/s]")

    ax.set_xscale("linear")
    ax.set_yscale("linear")
    ax.legend()

    fig.tight_layout()
    plt.show()


def plot_background_v_detect_time(list):
    """_summary_

    Args:
        x (_type_): _description_
        y (_type_): _description_
    """
    fig, ax = plt.subplots()

    for d, (x, y) in list:
        ax.plot(x, y, label=f"{d} cm")

    ax.set_xlabel("Background rate [n/s]")
    ax.set_ylabel("Time to detection [min]")

    ax.set_xscale("log")
    ax.set_yscale("log")

    def format_tick(value, _):
        return f"{value:g}".replace("e-0", "e-").replace("e+0", "e+")

    ax.xaxis.set_major_formatter(format_tick)
    ax.yaxis.set_major_formatter(lambda value, _: f"1e{round(np.log10(value))}")
    ax.legend()

    fig.tight_layout()
    plt.show()


def main():

    d = np.geomspace(0.01, 50, num=200)

    """ Exponential solution """
    current_exp = theory_exponential(d)  # using simple exponential removal
    current_dif = theory_diffusion(d)    # using diffusion equation with buondary conditions

    # Case 1 from figures/results.csv
    d_openmc = [0.01, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 20, 25, 30, 35, 40, 45, 50]
    current_openmc = SOURCE_RATE * np.array([
        2.091524e-4, 2.003375e-4, 1.915616e-4, 1.746387e-4, 1.523182e-4,
        1.289219e-4, 1.070544e-4, 8.78224e-5, 7.16628e-5, 5.80885e-5,
        4.70273e-5, 3.81071e-5, 3.08621e-5, 2.50035e-5, 2.03014e-5,
        1.64789e-5, 6.092e-6, 2.3384e-6, 9.398e-7, 3.966e-7,
        1.775e-7, 8.44e-8, 4.03e-8,
    ])
    plot_shielding_v_current([
        (d, current_exp, "exp"),
        (d, current_dif, "diff"),
        (d_openmc, current_openmc, "OpenMC"),
    ])


    """ ddd """
    bkgd_rates = np.geomspace(0.001, 10, num=200)
    bkgd_v_detect_times_exp = []
    bkgd_v_detect_times_dif = []
    
    for d in [0, 10, 20, 30, 40, 50]:

        bkgd_v_detect_times_exp.append((d, calc_detect_time(bkgd_rates, theory_exponential(d))))
        bkgd_v_detect_times_dif.append((d, calc_detect_time(bkgd_rates, theory_diffusion(d))))

    # plot_background_v_detect_time(bkgd_v_detect_times_exp)
    plot_background_v_detect_time(bkgd_v_detect_times_dif)

    

if __name__ == "__main__":
    main()
