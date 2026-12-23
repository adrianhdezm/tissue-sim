"""What Kleinstreuer et al. (2013) report, to compare a run against.

Two sources, both from the article's own supplement:

* `ANGIOTOOL`, the AngioTool v0.5a table of 30 runs per exposure (Supplement S1–S4, the
  "AngioTool Comparison" sheet), which is what Fig. 8B plots;
* `FIELD_RANGE`, the colour-bar ends of the seven concentration fields in Fig. 2, at
  about 5000 MCS, read off the figure.

AngioTool's areas and lengths are in the units of the images the authors fed it, whose
pixel size they do not state; from their own skeleton length (12.77 mm over a network
that is about 2700 sites long) it works out at about 4.7 µm, not the model's 3 µm site.
`SCALE_UM` holds that, so a length here can be put in sites. The percentages, the counts
and the lacunarity do not depend on it.
"""

#: Pixel size AngioTool was calibrated with in the paper, in micrometres (inferred).
SCALE_UM = 4.7

#: The paper's three exposures, in the order Fig. 8 shows them.
CONDITIONS = ("control", "5hpp33-low", "5hpp33-high")

#: Mean and standard deviation over 30 runs per exposure (Supplement S1–S4). Areas in
#: mm², lengths in mm, junction density per mm², lacunarity as ⟨S²⟩/⟨S⟩² − 1.
ANGIOTOOL = {
    "Explant area": {
        "control": (1.38939555, 0.05073184),
        "5hpp33-low": (1.28359611, 0.05922626),
        "5hpp33-high": (1.60647988, 0.10983914),
    },
    "Vessels area": {
        "control": (0.79915898, 0.03170901),
        "5hpp33-low": (0.79972281, 0.03502719),
        "5hpp33-high": (0.45980447, 0.02702719),
    },
    "Vessels percentage area": {
        "control": (57.5355, 1.8163),
        "5hpp33-low": (62.3192, 1.3552),
        "5hpp33-high": (28.7175, 2.1452),
    },
    "Total number of junctions": {
        "control": (51.3667, 8.2056),
        "5hpp33-low": (64.3871, 6.4638),
        "5hpp33-high": (65.7941, 11.0719),
    },
    "Junctions density": {
        "control": (36.9909, 5.8292),
        "5hpp33-low": (50.2095, 4.9589),
        "5hpp33-high": (41.1372, 7.5816),
    },
    "Total vessels length": {
        "control": (12.7701, 0.7934),
        "5hpp33-low": (13.3791, 0.6714),
        "5hpp33-high": (14.3085, 0.8504),
    },
    "Average vessels length": {
        "control": (6.1962, 3.6613),
        "5hpp33-low": (8.3700, 4.0028),
        "5hpp33-high": (0.2526, 0.0524),
    },
    "Total number of end points": {
        "control": (21.6667, 5.2609),
        "5hpp33-low": (13.9677, 2.8580),
        "5hpp33-high": (160.0000, 16.6268),
    },
    "Average lacunarity": {
        "control": (0.087826, 0.009476),
        "5hpp33-low": (0.065752, 0.007378),
        "5hpp33-high": (0.250600, 0.040460),
    },
}

#: Student's t-test p-values the paper reports between the exposures (same sheet).
P_VALUES = {
    "Explant area": {
        ("control", "5hpp33-low"): 7.889e-06,
        ("5hpp33-low", "5hpp33-high"): 6.007e-08,
        ("control", "5hpp33-high"): 1.456e-05,
    },
    "Vessels area": {
        ("control", "5hpp33-low"): 0.1116,
        ("5hpp33-low", "5hpp33-high"): 3.561e-09,
        ("control", "5hpp33-high"): 4.637e-09,
    },
    "Vessels percentage area": {
        ("control", "5hpp33-low"): 4.101e-06,
        ("5hpp33-low", "5hpp33-high"): 2.285e-09,
        ("control", "5hpp33-high"): 2.985e-09,
    },
}

#: Colour-bar ends of Fig. 2, at about 5000 MCS: (lowest, highest) concentration shown.
#: The project's field names, not the article's.
FIELD_RANGE = {
    "vegf_ext": (1.48e-06, 0.371),
    "vegf_sol": (0.00544, 0.563),
    "ccl2": (6.21e-06, 0.350),
    "cxcl10": (None, 0.225),
    "sol_flt1": (None, 0.113),
    "protease": (None, 0.496),
    "tie2": (None, 0.210),
}

#: What the Results say in words, for the case study to check against.
CLAIMS = (
    "a rudimentary capillary plexus co-opting all ECs into the network by about "
    "3000 MCS, after which the topology does not change significantly",
    "uniform vessel thickness of 2-3 cells",
    "vessel density falls from about 58 % (control) to about 29 % (5HPP-33 high)",
    "the control and the low concentration give one interconnected plexus (one vessel "
    "segment); the high concentration gives more than 50",
    "lacunarity increases significantly at the high concentration",
    "explant area falls at the low concentration and rises at the high one",
)
