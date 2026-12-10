"""Sequence-level "living archive": store real bytes, evolve, sequence, decode.

The population model in :mod:`dnastore.population` tracks only whether a copy
is damaged. This module follows actual sequences so you can watch a message
degrade:

1. The input bytes are encoded into 100-nt fragments (optionally whitened and
   protected by an outer Reed-Solomon code), each stored ``R`` times.
2. Every fragment copy evolves under the same Wright-Fisher dynamics. As in
   the report, a copy has one damaged state; here it is a concrete sequence
   (a substitution, a one-base deletion or a one-base insertion at a random
   position), drawn once per copy.
3. At each readout generation, reads are sampled (``Poisson(C)`` per copy,
   drawn from the damaged state with probability ``p``) and given per-base
   substitution errors with probability ``e``.
4. The decoder pools reads by the index they carry - it cannot tell which
   copy a read came from - and picks a payload per index:

   ``paper`` plurality vote over whole reads, then the winner must pass its
             CRC (ties and CRC failures are erasures).
   ``crc``   reads failing the CRC are discarded first, then plurality vote.

   Each recovered block is checked against the original, so silent
   corruption (a wrong block that passed the CRC) is counted separately.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass

import numpy as np

from . import codec

MAX_INPUT_BYTES = 4000  # one report-sized file (200 fragments)

_CODE = np.frombuffer(b"ACGT", dtype=np.uint8)


@dataclass
class ArchiveConfig:
    u: float = 1e-6
    s: float = 0.0
    P: int = 1000
    copies: int = 2
    coverage: float = 30.0
    seq_error: float = 0.005
    readouts: tuple[int, ...] = (0, 600, 1500, 3000)
    whitening: bool = True
    parity: int = 0
    decoder: str = "crc"
    seed: int = 7


def _damage(seq: str, rng: np.random.Generator) -> str:
    pos = int(rng.integers(len(seq)))
    kind = rng.random()
    if kind < 0.7:  # substitution
        alt = rng.choice([b for b in "ACGT" if b != seq[pos]])
        return seq[:pos] + str(alt) + seq[pos + 1 :]
    if kind < 0.85:  # deletion
        return seq[:pos] + seq[pos + 1 :]
    return seq[:pos] + str(rng.choice(list("ACGT"))) + seq[pos:]  # insertion


def _reads(seq: str, n: int, e: float, rng: np.random.Generator) -> list[str]:
    if n == 0:
        return []
    arr = np.tile(np.frombuffer(seq.encode(), dtype=np.uint8), (n, 1))
    hit = rng.random(arr.shape) < e
    if hit.any():
        # A wrong base: shift by 1-3 places in ACGT order.
        idx = np.searchsorted(_CODE, arr[hit])
        arr[hit] = _CODE[(idx + rng.integers(1, 4, size=idx.size)) % 4]
    return [row.tobytes().decode() for row in arr]


def decode_reads(reads: list[str], decoder: str = "crc") -> dict[int, bytes]:
    """Pick one stored-form payload per index from a pool of reads."""
    counts = Counter(reads)
    by_index: dict[int, Counter] = defaultdict(Counter)
    parsed = {}
    for seq, n in counts.items():
        frag = codec.parse_fragment(seq)
        if frag is None:
            continue
        parsed[seq] = frag
        if decoder == "crc" and not frag.crc_ok:
            continue
        by_index[frag.index][seq] += n
    out = {}
    for index, votes in by_index.items():
        top = votes.most_common(2)
        if len(top) == 2 and top[0][1] == top[1][1]:
            continue  # tie -> erasure
        frag = parsed[top[0][0]]
        if frag.crc_ok:
            out[index] = frag.payload
    return out


def run(data: bytes, cfg: ArchiveConfig) -> dict:
    if len(data) > MAX_INPUT_BYTES:
        raise ValueError(f"input is limited to {MAX_INPUT_BYTES} bytes")
    if cfg.decoder not in ("paper", "crc"):
        raise ValueError("decoder must be 'paper' or 'crc'")
    rng = np.random.default_rng(cfg.seed)
    enc = codec.encode_bytes(data, whitening=cfg.whitening, parity=cfg.parity)
    n = len(enc.fragments)
    R = cfg.copies
    damaged = [[_damage(f, rng) for _ in range(R)] for f in enc.fragments]
    q = 1.0 - (1.0 - cfg.u) ** codec.FRAGMENT_NT
    x = np.zeros((n, R), dtype=np.int64)
    readouts = sorted(set(int(g) for g in cfg.readouts))
    snapshots = []
    g = 0
    for target in readouts:
        while g < target:
            p = x / cfg.P
            if cfg.s:
                p = p * (1 + cfg.s) / (1 + cfg.s * p)
            x = rng.binomial(cfg.P, np.minimum(p + (1 - p) * q, 1.0))
            g += 1
        p = x / cfg.P
        reads: list[str] = []
        for i in range(n):
            for c in range(R):
                k_int = int(rng.poisson(cfg.coverage * (1 - p[i, c])))
                k_dmg = int(rng.poisson(cfg.coverage * p[i, c]))
                reads += _reads(enc.fragments[i], k_int, cfg.seq_error, rng)
                reads += _reads(damaged[i][c], k_dmg, cfg.seq_error, rng)
        blocks = decode_reads(reads, cfg.decoder)
        recovered, ok = codec.decode_blocks(blocks, enc)
        status = []
        for i in range(enc.data_fragments):
            if not ok[i]:
                status.append("lost")
            else:
                start = i * codec.PAYLOAD_BYTES
                want = data[start : start + codec.PAYLOAD_BYTES]
                got = recovered[start : start + codec.PAYLOAD_BYTES]
                status.append("ok" if got == want else "corrupt")
        direct = sum(1 for i in range(enc.data_fragments) if i in blocks)
        snapshots.append(
            {
                "generation": g,
                "mean_damaged_fraction": round(float(p.mean()), 4),
                "reads": len(reads),
                "blocks": status,
                "recovered_fraction": round(status.count("ok") / len(status), 4),
                "corrupt_blocks": status.count("corrupt"),
                "rebuilt_by_outer_code": sum(
                    1 for i, st in enumerate(status) if st == "ok" and i not in blocks
                ),
                "direct_blocks": direct,
                "exact": recovered == data,
                "text": recovered.decode("utf-8", errors="replace"),
                "segments": [
                    recovered[i * codec.PAYLOAD_BYTES : (i + 1) * codec.PAYLOAD_BYTES].decode(
                        "utf-8", errors="replace"
                    )
                    for i in range(enc.data_fragments)
                ],
            }
        )
    return {
        "config": {**cfg.__dict__, "readouts": readouts},
        "bytes": len(data),
        "fragments": n,
        "data_fragments": enc.data_fragments,
        "parity_fragments": enc.parity_fragments,
        "inserted_bases": n * R * codec.FRAGMENT_NT,
        "density": round(codec.nominal_density(R, enc.data_fragments, n), 4),
        "snapshots": snapshots,
    }
