"""Source scaling shared by the dashboard, statepoint reports and slide rule."""

PU240_N_PER_S_PER_G = 1020  # Spontaneous fission, LANL LA-13422-M, Table 5.1
DEFAULT_PU240_MASS_G = 60
DEFAULT_SOURCE_RATE = DEFAULT_PU240_MASS_G * PU240_N_PER_S_PER_G

# Background count rate limits shared by the dashboard and both slide rules.
BG_MIN, BG_MAX = 0.1, 10
