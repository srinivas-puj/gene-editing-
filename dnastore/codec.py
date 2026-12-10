"""Fragment codec: bytes <-> 100-nt DNA fragments.

Layout of every fragment (Table I of the report):

    | index (12 nt) | payload (80 nt = 160 bits) | CRC (8 nt) |

* Two bits per base: 00=A, 01=C, 10=G, 11=T.
* The index is a 24-bit big-endian block number, XORed with a fixed
  ``ACGTACGTACGT`` mask so that low block numbers do not become runs of A.
* The CRC is CRC-16/CCITT-FALSE over the index and payload bytes. It detects
  errors; it does not correct them.
* Optional whitening XORs each payload with a keystream derived from the
  fragment index. It does not change the density, but it breaks up long runs
  of one base that structured data (zeros, repeated text) would otherwise
  produce. The report notes the plain encoding "does not avoid long runs of
  the same base"; whitening is one cheap mitigation.
"""

from __future__ import annotations

from dataclasses import dataclass, field

INDEX_NT = 12
PAYLOAD_NT = 80
CRC_NT = 8
FRAGMENT_NT = INDEX_NT + PAYLOAD_NT + CRC_NT  # 100
PAYLOAD_BYTES = PAYLOAD_NT // 4  # 20 bytes = 160 bits
INDEX_BYTES = INDEX_NT // 4  # 3 bytes
CRC_BYTES = CRC_NT // 4  # 2 bytes

BASES = "ACGT"
# The index is XORed with a fixed mask ("ACGTACGTACGT") so small block
# numbers do not encode as long runs of A.
INDEX_MASK = 0x1B1B1B
_BASE_VALUE = {b: i for i, b in enumerate(BASES)}


# ---------------------------------------------------------------- base packing


def bytes_to_dna(data: bytes) -> str:
    """Pack bytes into bases, most significant bit pair first."""
    out = []
    for byte in data:
        out.append(BASES[(byte >> 6) & 3])
        out.append(BASES[(byte >> 4) & 3])
        out.append(BASES[(byte >> 2) & 3])
        out.append(BASES[byte & 3])
    return "".join(out)


_TO_DIGIT = str.maketrans("ACGT", "0123")


def dna_to_bytes(dna: str) -> bytes:
    """Inverse of :func:`bytes_to_dna`. Raises ValueError on a non-ACGT base
    or a length that is not a multiple of four."""
    if len(dna) % 4:
        raise ValueError("DNA length must be a multiple of 4")
    if not dna:
        return b""
    if dna.strip("ACGT"):
        bad = next(b for b in dna if b not in "ACGT")
        raise ValueError(f"invalid base {bad!r}")
    return int(dna.translate(_TO_DIGIT), 4).to_bytes(len(dna) // 4, "big")


# ------------------------------------------------------------------------ CRC


def _crc_table() -> list[int]:
    table = []
    for byte in range(256):
        crc = byte << 8
        for _ in range(8):
            crc = ((crc << 1) ^ 0x1021) if crc & 0x8000 else (crc << 1)
        table.append(crc & 0xFFFF)
    return table


_CRC_TABLE = _crc_table()


def crc16(data: bytes) -> int:
    """CRC-16/CCITT-FALSE (poly 0x1021, init 0xFFFF)."""
    crc = 0xFFFF
    for byte in data:
        crc = ((crc << 8) & 0xFFFF) ^ _CRC_TABLE[(crc >> 8) ^ byte]
    return crc


# ------------------------------------------------------------------ whitening


def _keystream(index: int, n: int) -> bytes:
    """Deterministic xorshift32 keystream seeded by the fragment index."""
    state = (index * 0x9E3779B1 + 0x6A09E667) & 0xFFFFFFFF or 1
    out = bytearray()
    for _ in range(n):
        state ^= (state << 13) & 0xFFFFFFFF
        state ^= state >> 17
        state ^= (state << 5) & 0xFFFFFFFF
        out.append(state & 0xFF)
    return bytes(out)


def whiten(payload: bytes, index: int) -> bytes:
    """XOR with the index keystream. Applying it twice restores the input."""
    return bytes(a ^ b for a, b in zip(payload, _keystream(index, len(payload))))


# ------------------------------------------------------------------ fragments


def build_fragment(index: int, payload: bytes) -> str:
    """One 100-nt fragment from a block number and a 20-byte (stored) payload."""
    if len(payload) != PAYLOAD_BYTES:
        raise ValueError(f"payload must be {PAYLOAD_BYTES} bytes")
    if not 0 <= index < 1 << (8 * INDEX_BYTES):
        raise ValueError("index out of range")
    head = (index ^ INDEX_MASK).to_bytes(INDEX_BYTES, "big") + payload
    return bytes_to_dna(head + crc16(head).to_bytes(CRC_BYTES, "big"))


@dataclass
class ParsedFragment:
    index: int
    payload: bytes  # as stored (still whitened if whitening was used)
    crc_ok: bool


def parse_fragment(seq: str) -> ParsedFragment | None:
    """Split a read into its fields. Returns None when the read cannot be a
    fragment at all (wrong length or a non-ACGT base)."""
    if len(seq) != FRAGMENT_NT:
        return None
    try:
        raw = dna_to_bytes(seq)
    except ValueError:
        return None
    head, tail = raw[: INDEX_BYTES + PAYLOAD_BYTES], raw[INDEX_BYTES + PAYLOAD_BYTES :]
    return ParsedFragment(
        index=int.from_bytes(raw[:INDEX_BYTES], "big") ^ INDEX_MASK,
        payload=raw[INDEX_BYTES : INDEX_BYTES + PAYLOAD_BYTES],
        crc_ok=crc16(head) == int.from_bytes(tail, "big"),
    )


@dataclass
class EncodedFile:
    fragments: list[str]  # one sequence per block (copies are not repeated here)
    length: int  # original byte length, kept in the manifest
    whitened: bool
    data_fragments: int  # k: blocks that carry the file
    parity_fragments: int = 0  # m: outer-code parity blocks (see dnastore.rs)
    meta: dict = field(default_factory=dict)


def encode_bytes(data: bytes, whitening: bool = True, parity: int = 0) -> EncodedFile:
    """Split *data* into 20-byte blocks and encode each as a fragment.

    With ``parity > 0`` an outer Reed-Solomon erasure code adds that many parity
    blocks, so any ``k`` of the ``k + parity`` fragments rebuild the file.
    """
    from . import rs  # local import keeps codec usable on its own

    padded = data + b"\0" * (-len(data) % PAYLOAD_BYTES)
    blocks = [padded[i : i + PAYLOAD_BYTES] for i in range(0, len(padded), PAYLOAD_BYTES)]
    if not blocks:
        blocks = [b"\0" * PAYLOAD_BYTES]
    k = len(blocks)
    if parity:
        blocks = blocks + rs.encode_parity(blocks, parity)
    fragments = [
        build_fragment(i, whiten(b, i) if whitening else b) for i, b in enumerate(blocks)
    ]
    return EncodedFile(fragments, len(data), whitening, k, parity)


def decode_blocks(
    blocks: dict[int, bytes], manifest: EncodedFile
) -> tuple[bytes, list[bool]]:
    """Rebuild the file from recovered (stored-form) payloads keyed by index.

    Returns the bytes, with ``?`` filling any block that could not be recovered,
    and a per-data-block recovered flag.
    """
    from . import rs

    k, m = manifest.data_fragments, manifest.parity_fragments
    plain = {
        i: (whiten(p, i) if manifest.whitened else p)
        for i, p in blocks.items()
        if 0 <= i < k + m
    }
    if m and sum(1 for i in plain if i < k) < k and len(plain) >= k:
        plain = rs.recover(plain, k, m)
    out = bytearray()
    ok = []
    for i in range(k):
        if i in plain:
            out += plain[i]
            ok.append(True)
        else:
            out += b"?" * PAYLOAD_BYTES
            ok.append(False)
    return bytes(out[: manifest.length]), ok


# -------------------------------------------------------------- diagnostics


def max_homopolymer(seq: str) -> int:
    best = run = 0
    prev = ""
    for base in seq:
        run = run + 1 if base == prev else 1
        prev = base
        best = max(best, run)
    return best


def gc_fraction(seq: str) -> float:
    return (seq.count("G") + seq.count("C")) / len(seq) if seq else 0.0


def nominal_density(copies: int, k: int = 1, n: int = 1) -> float:
    """Payload bits per inserted base: 160 / (100 * R), scaled by k/n for an
    outer code."""
    return (8 * PAYLOAD_BYTES) / (FRAGMENT_NT * copies) * (k / n)
