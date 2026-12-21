"""Values read off the figures of Vroomans et al. (2012) (by eye from the published
figures at 200 dpi; ±2% of the axis range) and quoted from its text."""

MU = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5]

# Fig. 3A/B, no desensitization (μc up to 2.0): unique contacts per DC per hour, mean
# contact duration (s).
NO_DESENS_UNIQUE = {0.0: 318, 0.5: 422, 1.0: 435, 1.5: 426, 2.0: 412}
NO_DESENS_DURATION = {0.0: 44, 0.5: 30, 1.0: 23, 1.5: 19.5, 2.0: 17.5}

# Fig. 3A/B, DC-contact mechanism, by recovery time (min).
DC_UNIQUE = {
    5: {0.0: 320, 0.5: 500, 1.0: 595, 1.5: 660, 2.0: 715, 2.5: 760},
    15: {0.0: 320, 0.5: 505, 1.0: 620, 1.5: 705, 2.0: 770, 2.5: 810},
    30: {0.0: 320, 0.5: 560, 1.0: 675, 1.5: 750, 2.0: 810, 2.5: 860},
}
DC_DURATION = {
    5: {0.0: 44, 0.5: 35.5, 1.0: 31, 1.5: 28, 2.0: 26.5, 2.5: 25},
    15: {0.0: 44, 0.5: 35.5, 1.0: 31, 1.5: 29, 2.0: 27, 2.5: 26},
    30: {0.0: 44, 0.5: 37, 1.0: 33, 1.5: 30.5, 2.0: 29, 2.5: 28},
}

# Fig. 4A: T cells entering in one hour.
ENTERED_NO_DESENS = {0.0: 3450, 0.5: 3420, 1.0: 3380, 1.5: 3300, 2.0: 3150}
ENTERED_DC_15 = {0.0: 3450, 0.5: 3250, 1.0: 3300, 1.5: 3300, 2.0: 3250, 2.5: 3250}

# Fig. 4B (DC-contact, 15 min): cumulative unique contacts per DC after 24 h; the
# curves are straight lines from the origin, so the rate per hour is the value / 24.
UNIQUE_24H = {0.0: 6100, 0.5: 11100, 1.5: 14800}

# Fig. 1 and text: mean speed (µm/min), motility coefficient M (µm²/min) and
# persistence time P (min) from Fürth fits to 30-min MSD plots.
MOTILITY = {
    "random": {"speed": 11.0, "M": 92.2, "P": 2.9},
    "no desensitization": {"speed": 12.9, "M": 88.2, "P": 1.4},
    "DC contact": {"speed": 12.8, "M": 105.8, "P": 1.8},
}
# Fig. 1C: MSD at 30 min (µm²).
MSD_30 = {"random": 9700, "no desensitization": 9800, "DC contact": 11400}

# Text: residence time ≈ 1.5 h; about half the T cells leave in an hour.
RESIDENCE_H = 1.5

# Fig. 5C (3D, one producing DC, DC-contact with 15 min): % of 100 tracked T cells that
# find the producing DC, mean over 10 runs, by μc (3D values of μc), and the range of
# the 10 runs.
FOUND_3D = {0: 16, 10: 41.5, 20: 45.5, 30: 50, 40: 51.5, 50: 52}
FOUND_3D_RANGE = {0: (11, 23), 10: (31, 48), 20: (40, 54), 30: (45, 58), 40: (44, 59), 50: (46, 64)}
# Fig. 5D (3D, one producing DC): mean search time by starting distance (µm), on an axis
# labelled in hours (0–60); single observations reach 54.
SEARCH_3D_DISTANCE = [15, 25, 35, 45, 55, 65]
SEARCH_3D_RANDOM = [0.5, 5, 12.5, 17.5, 15.5, 15.5]
SEARCH_3D_STRONG = [0.5, 3, 8, 11.5, 12.5, 14]
