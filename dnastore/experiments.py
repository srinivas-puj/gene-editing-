"""Reproduce every table and figure of the report, plus extensions.

    python -m dnastore reproduce            # 200 runs per configuration
    python -m dnastore reproduce --runs 50  # quicker, noisier

Writes ``results/reproduction.json``, which the web dashboard reads, and
prints a reported-vs-reproduced comparison.
"""

from __future__ import annotations

import json
import os
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from . import reference
from .codec import nominal_density
from .population import Config, simulate, summarise

RESULTS_DIR = Path(__file__).resolve().parent.parent / "results"
RESULTS_FILE = RESULTS_DIR / "reproduction.json"

RATES = (1e-7, 1e-6, 1e-5)
SELECTION = (0.0, 0.01)
COVERAGES = (30.0, 5.0, 10.0, 100.0)  # first entry is the default C


def experiment_configs(runs: int = 200, seed: int = 2026) -> dict[str, Config]:
    configs: dict[str, Config] = {}
    for i, u in enumerate(RATES):
        for j, s in enumerate(SELECTION):
            configs[f"u={u:g},s={s:g}"] = Config(
                u=u, s=s, runs=runs, coverages=COVERAGES, seed=seed + 10 * i + j
            )
    # Extension 1: outer Reed-Solomon code, 200 data + 55 parity fragments.
    configs["outer_rs"] = Config(
        u=1e-6, s=0.0, runs=runs, fragments=255, outer_k=200, max_copies=2, seed=seed + 101
    )
    # Extension 2: damage shared by all copies of a fragment (20% of the
    # per-copy rate), which independent-copy models leave out.
    configs["linked"] = Config(u=1e-6, s=0.0, runs=runs, linked_rate=2e-7, seed=seed + 102)
    return configs


def _run(item):
    name, cfg = item
    t = time.time()
    summary = summarise(simulate(cfg))
    summary["seconds"] = round(time.time() - t, 1)
    return name, summary


def _series(summary: dict, decoder="paper", coverage=30.0, R=1) -> dict:
    for s in summary["series"]:
        if s["decoder"] == decoder and s["coverage"] == coverage and s["R"] == R:
            return s
    raise KeyError((decoder, coverage, R))


def compare(results: dict) -> list[dict]:
    """Reported value next to the reproduced one, with a 95% interval."""
    rows = []
    gens = None

    def add(label, cfg_key, R, generation, reported, kind="accuracy", coverage=30.0):
        nonlocal gens
        summ = results[cfg_key]
        gens = summ["generations"]
        i = gens.index(generation)
        s = _series(summ, coverage=coverage, R=R)
        value = s[kind][i]
        lo, hi = s[f"{kind}_lo"][i], s[f"{kind}_hi"][i]
        rows.append(
            {
                "label": label,
                "kind": kind,
                "reported": reported,
                "reproduced": value,
                "lo": lo,
                "hi": hi,
                "difference": round(value - reported, 4),
                "within_interval": lo - 1e-9 <= reported <= hi + 1e-9,
            }
        )

    for u, g, rep, _ in reference.TABLE_III:
        add(f"Table III: u={u:g}, R=1, gen {g}", f"u={u:g},s=0", 1, g, rep)
    for u, s, R, g, rep in reference.ACCURACY_POINTS:
        add(f"Accuracy: u={u:g}, s={s:g}, R={R}, gen {g}", f"u={u:g},s={s:g}", R, g, rep)
    for R, g, rep in reference.FULL_FILE_POINTS:
        add(f"Full file: u=1e-07, R={R}, gen {g}", "u=1e-07,s=0", R, g, rep, kind="full_file")
    for c, (r1, r2) in reference.TABLE_IV.items():
        add(f"Table IV: C={c}, R=1, gen 300", "u=1e-06,s=0.01", 1, 300, r1, coverage=float(c))
        add(f"Table IV: C={c}, R=2, gen 300", "u=1e-06,s=0.01", 2, 300, r2, coverage=float(c))
    return rows


def compare_thresholds(results: dict) -> list[dict]:
    rows = []
    for (u, s), reported in reference.TABLE_V.items():
        summ = results[f"u={u:g},s={s:g}"]
        got = [_series(summ, R=R)["threshold_generation"] for R in range(1, 5)]
        rows.append({"u": u, "s": s, "reported": reported, "reproduced": got})
    return rows


def density_table() -> list[dict]:
    rows = [
        {"scheme": f"R={R} repetition", "density": round(nominal_density(R), 3)}
        for R in range(1, 5)
    ]
    rows.append(
        {"scheme": "R=1 + RS(255,200)", "density": round(nominal_density(1, 200, 255), 3)}
    )
    rows.append(
        {"scheme": "R=2 + RS(255,200)", "density": round(nominal_density(2, 200, 255), 3)}
    )
    return rows


def run_all(runs: int = 200, jobs: int | None = None, out: Path = RESULTS_FILE) -> dict:
    configs = experiment_configs(runs)
    jobs = jobs or min(len(configs), os.cpu_count() or 1)
    t = time.time()
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        results = dict(pool.map(_run, configs.items()))
    payload = {
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "runtime_seconds": round(time.time() - t, 1),
        "runs": runs,
        "numpy": np.__version__,
        "reference": reference.as_json(),
        "experiments": results,
        "comparison": compare(results),
        "thresholds": compare_thresholds(results),
        "density": density_table(),
    }
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(payload, separators=(",", ":")))
    return payload


def print_report(payload: dict) -> None:
    print(f"\nReported vs reproduced ({payload['runs']} runs per configuration)\n")
    print(f"{'quantity':44s} {'report':>7s} {'ours':>7s}  95% interval     ok")
    for r in payload["comparison"]:
        mark = "yes" if r["within_interval"] else "NO"
        print(
            f"{r['label']:44s} {r['reported']:7.3f} {r['reproduced']:7.3f}"
            f"  [{r['lo']:.3f}, {r['hi']:.3f}]  {mark}"
        )
    inside = sum(r["within_interval"] for r in payload["comparison"])
    print(f"\n{inside}/{len(payload['comparison'])} reported values fall inside the 95% interval.")
    print("\nTable V: first checkpoint below 99% (None = not crossed by 3000)")
    for r in payload["thresholds"]:
        print(f"  u={r['u']:g} s={r['s']:g}  report {r['reported']}  ours {r['reproduced']}")
