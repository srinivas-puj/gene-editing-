"""Population model: mutation, selection and drift of stored fragment copies.

This implements Sections III-IV of the report, vectorised over runs,
fragments and copies:

* Each fragment copy has ``x`` of ``P`` cells carrying a damaged version;
  ``p = x / P``.
* Damage probability per fragment per generation (Eq. 1):
  ``q = 1 - (1 - u) ** L``.
* Selection, then mutation (Eqs. 2-3):
  ``p_sel  = p (1 + s) / (1 + s p)``
  ``p_next = p_sel + (1 - p_sel) q``
* Drift: ``x' ~ Binomial(P, p_next)``.

Reading (Section V-A): each copy gets ``Poisson(C)`` reads, each from the
damaged part of the population with probability ``p`` and free of sequencing
errors with probability ``w = (1 - e) ** L``. By Poisson thinning the numbers
of error-free intact and damaged reads are independent Poisson draws with
means ``C (1 - p) w`` and ``C p w``.

Two decoders are evaluated on the same reads:

``paper``  the report's rule: a copy is recovered when error-free intact reads
           outnumber error-free damaged reads (damaged reads are assumed to
           agree with each other; a tie is an erasure).
``crc``    an extension: reads that fail the CRC are discarded first, so a
           copy is recovered when at least one error-free intact read exists.
           This is what a decoder that actually uses its CRC can do.

A fragment is recovered when at least one of its ``R`` copies is. Copies of a
fragment are simulated independently (the report's assumption) unless
``linked_rate`` is set, which adds a shared damage lineage per fragment that
hits every copy at once (a large deletion, recombination between repeats).

Copies are simulated once for the largest ``R``; the result for ``R = r``
uses the first ``r`` copies. Different ``R`` values therefore share random
numbers, which makes comparisons between them less noisy without biasing any
single one.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field

import numpy as np

from .codec import FRAGMENT_NT


@dataclass
class Config:
    u: float = 1e-6  # damage probability per base per generation
    s: float = 0.0  # fitness advantage of a damaged state
    P: int = 1000  # cells
    L: int = FRAGMENT_NT  # bases per fragment
    fragments: int = 200
    max_copies: int = 4  # results reported for R = 1..max_copies
    generations: int = 3000
    checkpoint_every: int = 150
    coverages: tuple[float, ...] = (30.0,)  # mean reads per fragment copy
    seq_error: float = 0.005  # per-base sequencing error probability
    runs: int = 200
    seed: int = 2026
    linked_rate: float = 0.0  # per-base rate of damage shared by all copies
    outer_k: int = 0  # >0: file needs any outer_k of the fragments (RS code)

    @property
    def q(self) -> float:
        return 1.0 - (1.0 - self.u) ** self.L

    @property
    def q_linked(self) -> float:
        return 1.0 - (1.0 - self.linked_rate) ** self.L

    def to_dict(self) -> dict:
        d = asdict(self)
        d["coverages"] = list(self.coverages)
        return d


@dataclass
class Result:
    """Metrics per decoder, coverage and copy number at every checkpoint.

    Arrays have shape ``(checkpoints, runs)``; keys are
    ``(decoder, coverage, R)``.
    """

    config: Config
    generations: list[int]
    accuracy: dict[tuple[str, float, int], np.ndarray] = field(default_factory=dict)
    full_file: dict[tuple[str, float, int], np.ndarray] = field(default_factory=dict)
    mutant_frequency: list[float] = field(default_factory=list)

    def mean_accuracy(self, decoder: str = "paper", coverage: float | None = None, R: int = 1):
        cov = self.config.coverages[0] if coverage is None else coverage
        return self.accuracy[(decoder, float(cov), R)].mean(axis=1)

    def full_file_probability(self, decoder: str = "paper", coverage: float | None = None, R: int = 1):
        cov = self.config.coverages[0] if coverage is None else coverage
        return self.full_file[(decoder, float(cov), R)].mean(axis=1)


def _step(x: np.ndarray, P: int, s: float, q: float, rng: np.random.Generator) -> np.ndarray:
    p = x / P
    if s:
        p = p * (1.0 + s) / (1.0 + s * p)
    p = np.minimum(p + (1.0 - p) * q, 1.0)
    return rng.binomial(P, p)


def simulate(cfg: Config, progress=None) -> Result:
    """Run ``cfg.runs`` independent populations and evaluate recovery."""
    rng = np.random.default_rng(cfg.seed)
    shape = (cfg.runs, cfg.fragments, cfg.max_copies)
    x = np.zeros(shape, dtype=np.int64)
    linked = cfg.linked_rate > 0
    y = np.zeros((cfg.runs, cfg.fragments, 1), dtype=np.int64) if linked else None
    q, ql = cfg.q, cfg.q_linked
    w = (1.0 - cfg.seq_error) ** cfg.L
    checkpoints = list(range(0, cfg.generations + 1, cfg.checkpoint_every))
    res = Result(cfg, checkpoints)
    acc: dict = {}
    full: dict = {}
    need = cfg.outer_k or cfg.fragments

    def measure():
        p = x / cfg.P
        if linked:
            # Independent lineages: a copy is intact only if neither hit it.
            p = 1.0 - (1.0 - p) * (1.0 - y / cfg.P)
        res.mutant_frequency.append(float(p.mean()))
        for cov in cfg.coverages:
            intact = rng.poisson(cov * w * (1.0 - p))
            damaged = rng.poisson(cov * w * p)
            per_copy = {"paper": intact > damaged, "crc": intact > 0}
            for dec, ok in per_copy.items():
                any_ok = np.logical_or.accumulate(ok, axis=2)  # first r copies
                for r in range(1, cfg.max_copies + 1):
                    frag_ok = any_ok[:, :, r - 1]
                    n_ok = frag_ok.sum(axis=1)
                    key = (dec, float(cov), r)
                    acc.setdefault(key, []).append(n_ok / cfg.fragments)
                    full.setdefault(key, []).append(n_ok >= need)

    measure()
    for g in range(1, cfg.generations + 1):
        x = _step(x, cfg.P, cfg.s, q, rng)
        if linked:
            y = _step(y, cfg.P, cfg.s, ql, rng)
        if g % cfg.checkpoint_every == 0:
            measure()
            if progress:
                progress(g / cfg.generations)
    res.accuracy = {k: np.array(v) for k, v in acc.items()}
    res.full_file = {k: np.array(v) for k, v in full.items()}
    return res


# ----------------------------------------------------------- summary helpers


def wilson_interval(successes: float, n: int, z: float = 1.96) -> tuple[float, float]:
    """95% Wilson score interval for a binomial proportion."""
    if n == 0:
        return (0.0, 1.0)
    phat = successes / n
    denom = 1 + z * z / n
    centre = (phat + z * z / (2 * n)) / denom
    half = z * np.sqrt(phat * (1 - phat) / n + z * z / (4 * n * n)) / denom
    return (float(max(0.0, centre - half)), float(min(1.0, centre + half)))


def summarise(res: Result) -> dict:
    """JSON-ready curves with 95% intervals for every decoder/coverage/R."""
    series = []
    n = res.config.runs
    for (dec, cov, r), a in res.accuracy.items():
        f = res.full_file[(dec, cov, r)]
        mean = a.mean(axis=1)
        sem = a.std(axis=1, ddof=1) / np.sqrt(n) if n > 1 else np.zeros_like(mean)
        succ = f.sum(axis=1)
        ci = [wilson_interval(int(k), n) for k in succ]
        series.append(
            {
                "decoder": dec,
                "coverage": cov,
                "R": r,
                "accuracy": [round(float(v), 5) for v in mean],
                "accuracy_lo": [round(float(max(0.0, m - 1.96 * e)), 5) for m, e in zip(mean, sem)],
                "accuracy_hi": [round(float(min(1.0, m + 1.96 * e)), 5) for m, e in zip(mean, sem)],
                "full_file": [round(float(v) / n, 5) for v in succ],
                "full_file_lo": [round(c[0], 5) for c in ci],
                "full_file_hi": [round(c[1], 5) for c in ci],
                "threshold_generation": threshold_generation(res.generations, mean),
            }
        )
    return {
        "config": res.config.to_dict(),
        "q": res.config.q,
        "generations": res.generations,
        "analytic": [round(float(np.exp(-res.config.q * g)), 5) for g in res.generations],
        "mutant_frequency": [round(v, 5) for v in res.mutant_frequency],
        "series": series,
    }


def threshold_generation(generations, mean_accuracy, level: float = 0.99):
    """First checkpoint with mean accuracy below *level*; None if never."""
    for g, a in zip(generations, mean_accuracy):
        if a < level:
            return int(g)
    return None
