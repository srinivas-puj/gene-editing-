import math
import os
import random

import numpy as np
import pytest

from dnastore import archive, codec, rs
from dnastore.population import Config, simulate, threshold_generation, wilson_interval


# ------------------------------------------------------------------- codec


def test_fragment_layout_matches_table_i():
    frag = codec.build_fragment(5, bytes(range(20)))
    assert len(frag) == 100
    assert codec.INDEX_NT == 12 and codec.PAYLOAD_NT == 80 and codec.CRC_NT == 8


def test_bytes_dna_round_trip():
    data = os.urandom(257)
    assert codec.dna_to_bytes(codec.bytes_to_dna(data)) == data
    with pytest.raises(ValueError):
        codec.dna_to_bytes("ACGN")


def test_crc_known_value():
    assert codec.crc16(b"123456789") == 0x29B1  # CRC-16/CCITT-FALSE check value


def test_crc_detects_any_single_substitution():
    frag = codec.build_fragment(42, os.urandom(20))
    for pos in range(len(frag)):
        for base in "ACGT":
            if base != frag[pos]:
                mutated = frag[:pos] + base + frag[pos + 1 :]
                assert not codec.parse_fragment(mutated).crc_ok


def test_report_file_is_200_fragments():
    enc = codec.encode_bytes(os.urandom(4000))
    assert len(enc.fragments) == 200
    assert codec.nominal_density(1) == pytest.approx(1.6)
    assert codec.nominal_density(4) == pytest.approx(0.4)


@pytest.mark.parametrize("whitening", [True, False])
def test_encode_decode_round_trip(whitening):
    data = b"living archive " * 30
    enc = codec.encode_bytes(data, whitening=whitening)
    blocks = {p.index: p.payload for p in map(codec.parse_fragment, enc.fragments)}
    out, ok = codec.decode_blocks(blocks, enc)
    assert out == data and all(ok)


def test_whitening_breaks_homopolymers():
    zeros = bytes(400)
    plain = codec.encode_bytes(zeros, whitening=False)
    white = codec.encode_bytes(zeros, whitening=True)
    assert max(map(codec.max_homopolymer, plain.fragments)) >= 80
    assert max(map(codec.max_homopolymer, white.fragments)) < 15


# ---------------------------------------------------------------------- RS


def test_rs_recovers_from_any_k_blocks():
    rng = random.Random(1)
    k, m = 20, 6
    blocks = [os.urandom(20) for _ in range(k)]
    parity = rs.encode_parity(blocks, m)
    allb = dict(enumerate(blocks + parity))
    for _ in range(10):
        keep = rng.sample(range(k + m), k)
        out = rs.recover({i: allb[i] for i in keep}, k, m)
        assert [out[i] for i in range(k)] == blocks


def test_outer_code_rebuilds_lost_fragments_end_to_end():
    data = os.urandom(1000)  # 50 data fragments
    enc = codec.encode_bytes(data, parity=10)
    blocks = {p.index: p.payload for p in map(codec.parse_fragment, enc.fragments)}
    for lost in (0, 7, 13, 21, 30, 44, 49, 52, 55, 59):
        del blocks[lost]
    out, ok = codec.decode_blocks(blocks, enc)
    assert out == data and all(ok)


# -------------------------------------------------------------- population


def test_analytic_q():
    cfg = Config(u=1e-6)
    assert cfg.q == pytest.approx(1 - (1 - 1e-6) ** 100)
    assert math.exp(-cfg.q * 3000) == pytest.approx(0.741, abs=1e-3)  # Table III


def test_neutral_single_copy_tracks_report():
    res = simulate(Config(u=1e-5, runs=40, generations=1500, seed=3))
    acc = res.mean_accuracy(R=1)
    assert acc[0] > 0.999
    assert acc[-1] == pytest.approx(0.176, abs=0.04)  # Table III, gen 1500


def test_more_copies_never_hurt():
    res = simulate(Config(u=1e-5, runs=20, generations=900, seed=4))
    curves = [res.mean_accuracy(R=r) for r in (1, 2, 3, 4)]
    for lo, hi in zip(curves, curves[1:]):
        assert np.all(hi >= lo)


def test_crc_decoder_is_at_least_as_good_as_majority():
    res = simulate(Config(u=1e-5, runs=20, generations=900, seed=5))
    assert np.all(res.mean_accuracy("crc") >= res.mean_accuracy("paper"))


def test_seeded_runs_are_reproducible():
    a = simulate(Config(u=1e-5, runs=5, generations=300, seed=9)).mean_accuracy()
    b = simulate(Config(u=1e-5, runs=5, generations=300, seed=9)).mean_accuracy()
    assert np.array_equal(a, b)


def test_threshold_and_wilson():
    assert threshold_generation([0, 150, 300], [1.0, 0.995, 0.98]) == 300
    assert threshold_generation([0, 150], [1.0, 0.999]) is None
    lo, hi = wilson_interval(200, 200)
    assert hi == 1.0 and 0.98 < lo < 1.0


# ----------------------------------------------------------------- archive


def test_archive_is_exact_at_generation_zero():
    text = b"Microbial genomes as a living archive."
    res = archive.run(text, archive.ArchiveConfig(readouts=(0,), copies=1))
    assert res["snapshots"][0]["exact"]


def test_archive_degrades_under_selection():
    text = os.urandom(400)
    res = archive.run(
        text, archive.ArchiveConfig(u=1e-5, s=0.01, copies=1, readouts=(0, 3000), seed=1)
    )
    first, last = res["snapshots"]
    assert first["recovered_fraction"] == 1.0
    assert last["recovered_fraction"] < 0.5


def test_archive_decoder_accepts_only_crc_valid_blocks():
    frag = codec.build_fragment(0, bytes(20))
    bad = frag[:50] + ("A" if frag[50] != "A" else "C") + frag[51:]
    # Three corrupted reads outvote one good read under the plurality rule.
    assert archive.decode_reads([bad, bad, bad, frag], "paper") == {}
    assert archive.decode_reads([bad, bad, bad, frag], "crc") == {0: bytes(20)}
