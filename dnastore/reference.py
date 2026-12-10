"""Values reported in the IEEE report ("Assessing Digital Data Storage in
Microbial Genomes Through Statistical Simulation"), used to check the
reproduction. Every entry names the configuration it belongs to.

Unless stated otherwise: P = 1000, L = 100, 200 fragments, e = 0.005,
C = 30 reads per copy, decoder = the report's majority rule.
"""

# Table III and Fig. 1 - neutral, R = 1: (u, generation, reported, exp(-qg))
TABLE_III = [
    (1e-6, 1500, 0.895, 0.861),
    (1e-6, 3000, 0.767, 0.741),
    (1e-5, 1500, 0.176, 0.223),
    (1e-5, 3000, 0.038, 0.050),
]

# Section VI-B and VII-A - mean accuracy: (u, s, R, generation, reported)
ACCURACY_POINTS = [
    (1e-6, 0.0, 1, 900, 0.950),
    (1e-6, 0.0, 1, 3000, 0.767),
    (1e-6, 0.0, 3, 3000, 0.988),
    (1e-6, 0.0, 4, 3000, 0.997),
    (1e-6, 0.01, 1, 300, 0.926),
    (1e-6, 0.01, 1, 900, 0.328),
    (1e-6, 0.01, 1, 3000, 0.006),
    (1e-6, 0.01, 4, 3000, 0.022),
]

# Section VI-B - full-file recovery probability at u = 1e-7, s = 0:
# (R, generation, reported)
FULL_FILE_POINTS = [
    (1, 900, 0.46),
    (2, 900, 1.00),
    (1, 3000, 0.01),
    (2, 3000, 0.90),
    (3, 3000, 0.99),
    (4, 3000, 1.00),
]

# Table IV - generation 300, u = 1e-6, s = 0.01: coverage -> (R=1, R=2)
TABLE_IV = {
    5: (0.833, 0.973),
    10: (0.899, 0.990),
    30: (0.926, 0.994),
    100: (0.933, 0.996),
}

# Table V - first checkpoint below 99% mean accuracy, C = 30.
# (u, s) -> [R=1, R=2, R=3, R=4]; None means "> 3000" (never crossed).
TABLE_V = {
    (1e-7, 0.0): [1650, None, None, None],
    (1e-7, 0.01): [450, 900, 1650, 2250],
    (1e-6, 0.0): [450, 1500, 2850, None],
    (1e-6, 0.01): [300, 450, 450, 600],
    (1e-5, 0.0): [150, 300, 450, 600],
    (1e-5, 0.01): [150, 150, 300, 300],
}

# Table VI - nominal payload density (bits per inserted base)
TABLE_VI = {1: 1.60, 2: 0.80, 3: 0.53, 4: 0.40}


def as_json() -> dict:
    return {
        "table_iii": [
            {"u": u, "generation": g, "reported": r, "analytic": a} for u, g, r, a in TABLE_III
        ],
        "accuracy_points": [
            {"u": u, "s": s, "R": R, "generation": g, "reported": r}
            for u, s, R, g, r in ACCURACY_POINTS
        ],
        "full_file_points": [
            {"u": 1e-7, "s": 0.0, "R": R, "generation": g, "reported": r}
            for R, g, r in FULL_FILE_POINTS
        ],
        "table_iv": [
            {"coverage": c, "R1": a, "R2": b} for c, (a, b) in TABLE_IV.items()
        ],
        "table_v": [
            {"u": u, "s": s, "thresholds": t} for (u, s), t in TABLE_V.items()
        ],
        "table_vi": [{"R": R, "density": d} for R, d in TABLE_VI.items()],
    }
