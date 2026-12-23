import numpy as np
import matplotlib.pyplot as plt

TOTAL_DISTANCE = 100      # [cm]
SOURCE_RATE    = 100_000  # [n/s]
MACRO_XS_BPOLY = 3.23e-4  # [1/cm] attenuation coefficient 
DETECTOR_AREA  = 26.4     # [cm^2]


def theory(r1, d, r2, S=SOURCE_RATE):
    """
    A placeholder function for theoretical computations.
    """

    flux = S / (4*np.pi * (r1 + d + r2)**2) * np.exp(-MACRO_XS_BPOLY*d)

    return flux


def main():

    d = np.linspace(0, 50, num=200)

    r1 = (TOTAL_DISTANCE - d) / 2
    r2 = r1
    flux    = theory(r1, d, r2)
    current = flux * DETECTOR_AREA

    fig, ax = plt.subplots()
    ax.plot(d, current)

    ax.set_xlabel("Bpoly thickness [cm]")
    ax.set_ylabel("Detector current [n/s]")

    ax.set_yscale("log")

    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
