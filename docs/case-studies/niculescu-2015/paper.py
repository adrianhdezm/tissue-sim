"""Values read off the figures of Niculescu, Textor & de Boer (2015) (by eye from the
published figures at 220 dpi; about ±2% of each axis range) and quoted from its text."""

MAX_ACT = [20, 40, 60, 80]

# Fig. 4A: mean orientation-direction angle (degrees), 10 runs of 30 000 MCS, Δt = 20.
ORIENTATION = {
    0: {20: 41.8, 40: 41.9, 60: 41.7, 80: 41.8},
    50: {20: 40.4, 40: 36.4, 60: 35.4, 80: 40.0},
    100: {20: 31.6, 40: 39.0, 60: 57.2, 80: 66.6},
    150: {20: 25.8, 40: 44.6, 60: 59.1, 80: 66.7},
    200: {20: 24.6, 40: 48.1, 60: 63.3, 80: 68.3},
}

# Fig. 5, by λ_Act and Max_Act; the plain CPM ("no Act") separately.
# A: log10(persistence time + 1) (MCS).
LOG_PERSISTENCE = {
    50: {20: 1.06, 40: 1.71, 60: 2.08, 80: 2.60},
    100: {20: 1.65, 40: 2.42, 60: 3.17, 80: 3.94},
    150: {20: 1.84, 40: 2.58, 60: 3.24, 80: 4.04},
    200: {20: 1.84, 40: 2.70, 60: 3.58, 80: 4.29},
}
LOG_PERSISTENCE_NO_ACT = 0.0
# B: log10(motility coefficient + 1) (µm²/MCS, i.e. sites²/MCS).
LOG_MOTILITY = {
    50: {20: 0.00, 40: 0.02, 60: 0.07, 80: 0.23},
    100: {20: 0.04, 40: 0.45, 60: 0.95, 80: 1.57},
    150: {20: 0.16, 40: 0.67, 60: 1.10, 80: 1.58},
    200: {20: 0.26, 40: 0.80, 60: 1.35, 80: 2.06},
}
LOG_MOTILITY_NO_ACT = 0.0
# C: mean cell length (sites).
LENGTH = {
    50: {20: 30.2, 40: 33.8, 60: 35.3, 80: 36.3},
    100: {20: 36.3, 40: 37.6, 60: 42.0, 80: 46.5},
    150: {20: 39.0, 40: 39.8, 60: 44.4, 80: 47.9},
    200: {20: 39.7, 40: 41.6, 60: 46.7, 80: 50.9},
}
LENGTH_NO_ACT = 28.9
# D: mean turning angle (degrees).
TURNING = {
    50: {20: 80.8, 40: 51.1, 60: 35.1, 80: 27.0},
    100: {20: 46.7, 40: 20.8, 60: 18.3, 80: 17.8},
    150: {20: 31.2, 40: 19.8, 60: 17.8, 80: 18.3},
    200: {20: 28.7, 40: 20.8, 60: 17.3, 80: 17.1},
}
TURNING_NO_ACT = 90.0
# E: mean instantaneous speed (sites/MCS).
SPEED = {
    50: {20: 0.0208, 40: 0.0330, 60: 0.0472, 80: 0.0590},
    100: {20: 0.0554, 40: 0.1132, 60: 0.1108, 80: 0.1014},
    150: {20: 0.1042, 40: 0.1376, 60: 0.1238, 80: 0.1097},
    200: {20: 0.1325, 40: 0.1545, 60: 0.1391, 80: 0.1215},
}
SPEED_NO_ACT = 0.0157

# Fig. 3 (one amoeboid and one keratocyte-like cell): the averages over the track (red
# dashed lines) and the text: length, speed, orientation-direction angle, turning angle.
FIG3 = {
    "amoeboid": {"length": 40.0, "speed": 0.13, "orientation": 35.0, "turning": 30.0},
    "keratocyte": {"length": 50.0, "speed": 0.12, "orientation": 55.0, "turning": 20.0},
}

# Fig. 8, by λ_Chemotaxis: basic CPM cell (λ_Act = 0), amoeboid (λ_Act = 200,
# Max_Act = 20) and keratocyte-like (λ_Act = 200, Max_Act = 80); 300 runs of 5000 MCS.
# A: instantaneous speed (sites/MCS).
CHEMO_SPEED = {
    "cpm": {0: 0.016, 25: 0.017, 50: 0.0215, 75: 0.030, 100: 0.040, 150: 0.065},
    "amoeboid": {0: 0.134, 25: 0.144, 50: 0.156, 75: 0.171, 100: 0.192, 150: 0.224},
    "keratocyte": {0: 0.122, 25: 0.125, 50: 0.130, 75: 0.134, 100: 0.138, 150: 0.147},
}
# B: directed speed (sites/MCS).
CHEMO_DIRECTED = {
    "cpm": {0: 0.0, 25: 0.008, 50: 0.015, 75: 0.025, 100: 0.037, 150: 0.063},
    "amoeboid": {0: 0.0, 5: 0.013, 10: 0.0375, 15: 0.051, 20: 0.065, 25: 0.085,
                 50: 0.119, 75: 0.146, 100: 0.174, 150: 0.210},
    "keratocyte": {0: 0.0, 5: 0.020, 10: 0.047, 15: 0.062, 20: 0.078, 25: 0.092,
                   50: 0.113, 75: 0.124, 100: 0.130, 150: 0.140},
}
# C: chemotactic index.
CHEMO_INDEX = {
    "cpm": {0: 0.0, 10: 0.13, 15: 0.21, 20: 0.26, 25: 0.35, 50: 0.62, 75: 0.81,
            100: 0.91, 150: 0.95},
    "amoeboid": {0: 0.0, 5: 0.08, 10: 0.23, 15: 0.33, 20: 0.41, 25: 0.51, 50: 0.69,
                 75: 0.79, 100: 0.87, 150: 0.93},
    "keratocyte": {0: 0.0, 5: 0.15, 10: 0.37, 15: 0.49, 20: 0.62, 25: 0.73, 50: 0.86,
                   75: 0.91, 100: 0.94, 150: 0.96},
}

# Fig. 7: protrusion-gradient angle (degrees) of amoeboid cells, 25 images per
# λ_Chemotaxis: median and quartiles of the boxplot; 1.6 protrusions per cell (text).
PROTRUSION_ANGLE = {0: (56, 90, 115), 75: (31, 46, 63), 150: (10, 35, 52)}
PROTRUSIONS_PER_CELL = 1.6

# Fig. 9: order index by fraction of lattice coverage (Max_Act = 80) and adhesion;
# Max_Act = 20 stays at or below about 0.1 everywhere.
COVERAGE = [0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
ORDER_80 = {
    "neutral": [0.14, 0.41, 0.61, 0.64, 0.67, 0.68, 0.68, 0.68, 0.68, 0.69, 0.71],
    "medium": [0.54, 0.49, 0.43, 0.54, 0.60, 0.61, 0.63, 0.64, 0.68, 0.69, 0.70],
    "high": [0.10, 0.14, 0.26, 0.38, 0.48, 0.55, 0.47, 0.56, 0.60, 0.61, 0.68],
}
ORDER_20_MAX = 0.12

# Fig. 11, by tissue density (% of the lattice covered) and by the tissue's λ_Perimeter
# (at 100%): Max_Act = 20 and 80, λ_Act = 2000; 20 runs of 20 000 MCS.
DENSITY = [25, 50, 75, 100]
RIGIDITY = [0, 2, 5, 10]
TISSUE_LOG_PERSISTENCE = {  # log10(persistence time) (MCS)
    20: {"density": [1.67, 1.58, 1.49, 1.47], "rigidity": [1.45, 1.45, 1.49, 1.46]},
    80: {"density": [2.29, 1.93, 1.77, 1.65], "rigidity": [1.61, 1.66, 1.68, 1.70]},
}
TISSUE_SPEED = {  # sites/MCS
    20: {"density": [0.314, 0.314, 0.293, 0.206], "rigidity": [0.230, 0.197, 0.179, 0.153]},
    80: {"density": [0.204, 0.201, 0.193, 0.141], "rigidity": [0.149, 0.141, 0.139, 0.134]},
}
TISSUE_SCANNED = {  # fraction of tissue cells touched in 20 000 MCS
    20: {"density": [0.663, 0.628, 0.543, 0.488], "rigidity": [0.501, 0.475, 0.455, 0.410]},
    80: {"density": [0.634, 0.491, 0.254, 0.332], "rigidity": [0.332, 0.374, 0.374, 0.374]},
}

# Fig. 12: the Act model adds about 10% to the CPU time per MCS, independently of the
# number of cells (1 to 100 keratocyte-like cells).
CPU_RATIO = 1.1
