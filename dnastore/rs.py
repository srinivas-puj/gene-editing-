"""Systematic Reed-Solomon erasure code over GF(256) (Cauchy construction).

``k`` data blocks plus ``m`` parity blocks; any ``k`` of the ``n = k + m``
blocks rebuild the data. ``n`` may be at most 256. This is the "outer
error-correcting code" the report lists as future work: it trades a little
density for protection against whole fragments being lost.
"""

from __future__ import annotations

import numpy as np

# GF(256) with the AES polynomial x^8 + x^4 + x^3 + x + 1 and generator 3.
_EXP = np.zeros(512, dtype=np.int32)
_LOG = np.zeros(256, dtype=np.int32)
_v = 1
for _i in range(255):
    _EXP[_i] = _v
    _LOG[_v] = _i
    _v ^= (_v << 1) ^ (0x11B if _v & 0x80 else 0)  # multiply by 3
    _v &= 0xFF
_EXP[255:510] = _EXP[:255]


def gf_mul(a, b):
    a = np.asarray(a, dtype=np.int32)
    b = np.asarray(b, dtype=np.int32)
    r = _EXP[(_LOG[a] + _LOG[b]) % 255]
    return np.where((a == 0) | (b == 0), 0, r)


def gf_inv(a: int) -> int:
    if a == 0:
        raise ZeroDivisionError("0 has no inverse in GF(256)")
    return int(_EXP[(255 - _LOG[a]) % 255])


def generator(k: int, m: int) -> np.ndarray:
    """n x k generator matrix: identity on top, Cauchy rows below."""
    if k < 1 or m < 0 or k + m > 256:
        raise ValueError("need 1 <= k and k + m <= 256")
    g = np.zeros((k + m, k), dtype=np.int32)
    g[:k] = np.eye(k, dtype=np.int32)
    for j in range(m):
        x = k + j
        for i in range(k):
            g[k + j, i] = gf_inv(x ^ i)  # 1 / (x_j + y_i); x_j != y_i always
    return g


def _matmul(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """GF(256) product of (r x k) and (k x c)."""
    out = np.zeros((a.shape[0], b.shape[1]), dtype=np.int32)
    for t in range(a.shape[1]):
        out ^= gf_mul(a[:, t : t + 1], b[t : t + 1, :])
    return out


def _solve(a: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Solve a x = y over GF(256) by Gauss-Jordan elimination."""
    a = a.copy()
    y = y.copy()
    n = a.shape[0]
    for col in range(n):
        pivot = next(r for r in range(col, n) if a[r, col])
        if pivot != col:
            a[[col, pivot]] = a[[pivot, col]]
            y[[col, pivot]] = y[[pivot, col]]
        inv = gf_inv(int(a[col, col]))
        a[col] = gf_mul(a[col], inv)
        y[col] = gf_mul(y[col], inv)
        factors = a[:, col].copy()
        factors[col] = 0
        rows = np.nonzero(factors)[0]
        if rows.size:
            a[rows] ^= gf_mul(factors[rows, None], a[col][None, :])
            y[rows] ^= gf_mul(factors[rows, None], y[col][None, :])
    return y


def encode_parity(blocks: list[bytes], m: int) -> list[bytes]:
    """Parity blocks for equal-length data blocks."""
    k = len(blocks)
    data = np.array([list(b) for b in blocks], dtype=np.int32)
    parity = _matmul(generator(k, m)[k:], data)
    return [bytes(row.astype(np.uint8)) for row in parity]


def recover(available: dict[int, bytes], k: int, m: int) -> dict[int, bytes]:
    """Rebuild every data block from any ``k`` of the ``k + m`` blocks.

    Returns ``available`` unchanged if fewer than ``k`` blocks are present.
    """
    present = sorted(i for i in available if 0 <= i < k + m)
    if len(present) < k:
        return dict(available)
    # Prefer data rows: they make the system mostly identity and cheap to solve.
    chosen = sorted(present, key=lambda i: (i >= k, i))[:k]
    g = generator(k, m)[chosen]
    y = np.array([list(available[i]) for i in chosen], dtype=np.int32)
    data = _solve(g, y)
    out = dict(available)
    for i in range(k):
        out[i] = bytes(data[i].astype(np.uint8))
    return out
