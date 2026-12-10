"""
Module A — DNA Data Storage Pipeline Simulator
================================================
Based on: "Enzymes as green and sustainable tools for DNA data storage"
Liu et al., Chem. Commun., 2025, 61, 2891-2905

Pipeline:
Text → Binary → DNA encoding (with ECC)
→ TdT synthesis error simulation
→ PCR retrieval simulation
→ Decoding & accuracy measurement
→ Plots & report

Run:
    python dna_storage_pipeline.py
"""

import random
import math
from pathlib import Path

# Optional Module C integration:
# from crispr_offtarget_module import CRISPRRewriter

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from collections import Counter

# ─────────────────────────────────────────────
# 1. ENCODING (binary → DNA)
# ─────────────────────────────────────────────

BASE_MAP = {"00": "A", "01": "C", "10": "G", "11": "T"}
BASE_RMAP = {v: k for k, v in BASE_MAP.items()}
BASES = list("ACGT")


def text_to_binary(text: str) -> str:
    return "".join(f"{ord(c):08b}" for c in text)


def binary_to_dna(bits: str) -> str:
    if len(bits) % 2:
        bits += "0"
    return "".join(BASE_MAP[bits[i : i + 2]] for i in range(0, len(bits), 2))


def dna_to_binary(dna: str) -> str:
    return "".join(BASE_RMAP[b] for b in dna if b in BASE_RMAP)


def binary_to_text(bits: str) -> str:
    chars = []
    for i in range(0, len(bits) - 7, 8):
        byte = bits[i : i + 8]
        val = int(byte, 2)
        if 32 <= val <= 126:  # printable ASCII only
            chars.append(chr(val))
    return "".join(chars)


# ─────────────────────────────────────────────
# 2. SIMPLE REPETITION ERROR-CORRECTION CODE
# ─────────────────────────────────────────────


def encode_ecc(dna: str, repeat: int = 3) -> str:
    """Repeat each base `repeat` times (majority-vote ECC)."""
    return "".join(b * repeat for b in dna)


def decode_ecc(dna: str, repeat: int = 3) -> str:
    """Majority-vote decode; skip incomplete trailing chunk."""
    out = []
    for i in range(0, len(dna) - repeat + 1, repeat):
        chunk = dna[i : i + repeat]
        if len(chunk) == repeat:
            winner = Counter(chunk).most_common(1)[0][0]
            out.append(winner)
    return "".join(out)


# ─────────────────────────────────────────────
# 3. TdT SYNTHESIS ERROR MODEL
# ─────────────────────────────────────────────
# Models three enzymatic error types documented in the paper:
# • Substitution – wrong base incorporated
# • Insertion – extra base added (TdT's promiscuous addition)
# • Deletion – base skipped during extension


def simulate_tdt_errors(
    dna: str,
    sub_rate: float = 0.01,
    ins_rate: float = 0.005,
    del_rate: float = 0.005,
    seed: int = None,
) -> str:
    """
    Simulate TdT-like synthesis errors on a DNA strand.
    Returns the error-containing strand.
    """
    if seed is not None:
        random.seed(seed)

    result = []
    for base in dna:
        r = random.random()
        if r < del_rate:
            continue  # deletion
        elif r < del_rate + ins_rate:
            result.append(random.choice(BASES))  # insertion before
            result.append(base)
        elif r < del_rate + ins_rate + sub_rate:
            wrong = random.choice([b for b in BASES if b != base])
            result.append(wrong)  # substitution
        else:
            result.append(base)  # correct
    return "".join(result)


# ─────────────────────────────────────────────
# 4. PCR RETRIEVAL SIMULATION
# ─────────────────────────────────────────────


def simulate_pcr(dna: str, cycles: int = 30, polymerase_fidelity: float = 0.9999) -> str:
    """
    Simplified PCR amplification model.
    Each cycle may introduce a polymerase error with prob (1 - fidelity).
    Returns one amplified copy after `cycles` rounds.
    """
    strand = dna
    for _ in range(cycles):
        new_strand = []
        for base in strand:
            if random.random() > polymerase_fidelity:
                new_strand.append(random.choice([b for b in BASES if b != base]))
            else:
                new_strand.append(base)
        strand = "".join(new_strand)
    return strand


# ─────────────────────────────────────────────
# 5. ACCURACY METRICS
# ─────────────────────────────────────────────


def base_accuracy(original: str, recovered: str) -> float:
    """Per-base accuracy on the overlapping length."""
    min_len = min(len(original), len(recovered))
    if min_len == 0:
        return 0.0
    matches = sum(a == b for a, b in zip(original[:min_len], recovered[:min_len]))
    return matches / min_len


def levenshtein(s1: str, s2: str) -> int:
    """Edit distance between two strings."""
    m, n = len(s1), len(s2)
    dp = list(range(n + 1))
    for i in range(1, m + 1):
        prev, dp[0] = dp[0], i
        for j in range(1, n + 1):
            temp = dp[j]
            dp[j] = prev if s1[i - 1] == s2[j - 1] else 1 + min(prev, dp[j], dp[j - 1])
            prev = temp
    return dp[n]


# ─────────────────────────────────────────────
# 6. FULL PIPELINE (single run)
# ─────────────────────────────────────────────


def run_pipeline(
    message: str,
    sub_rate: float = 0.01,
    ins_rate: float = 0.005,
    del_rate: float = 0.005,
    use_ecc: bool = True,
    ecc_repeat: int = 3,
    verbose: bool = True,
) -> dict:
    """
    End-to-end pipeline: encode → synthesise (with errors) → retrieve → decode.
    Returns a results dict.
    """
    # --- Encode ---
    binary = text_to_binary(message)
    dna_original = binary_to_dna(binary)
    dna_stored = encode_ecc(dna_original, ecc_repeat) if use_ecc else dna_original

    # --- Synthesis errors (TdT model) ---
    dna_after_synthesis = simulate_tdt_errors(
        dna_stored, sub_rate=sub_rate, ins_rate=ins_rate, del_rate=del_rate
    )

    # --- PCR retrieval ---
    dna_retrieved = simulate_pcr(dna_after_synthesis)

    # --- Decode ---
    dna_decoded = decode_ecc(dna_retrieved, ecc_repeat) if use_ecc else dna_retrieved
    bits_decoded = dna_to_binary(dna_decoded)
    msg_decoded = binary_to_text(bits_decoded)

    # --- Metrics ---
    acc = base_accuracy(dna_original, dna_decoded)
    edit_d = levenshtein(dna_original, dna_decoded[: len(dna_original)])
    len_orig = len(dna_original)
    len_rec = len(dna_decoded)

    if verbose:
        print(f"\n{'=' * 55}")
        print(f" Original message : {message}")
        print(f" Recovered message : {msg_decoded}")
        print(f" DNA length (orig) : {len_orig} bases")
        print(f" DNA length (rec.) : {len_rec} bases")
        print(f" Base accuracy : {acc * 100:.2f}%")
        print(f" Edit distance : {edit_d}")
        print(f" ECC used : {'Yes (3x repeat)' if use_ecc else 'No'}")
        print(f"{'=' * 55}")

    return {
        "message": message,
        "recovered": msg_decoded,
        "dna_original": dna_original,
        "dna_decoded": dna_decoded,
        "accuracy": acc,
        "edit_distance": edit_d,
        "len_orig": len_orig,
        "len_rec": len_rec,
        "use_ecc": use_ecc,
    }


# ─────────────────────────────────────────────
# 7. SWEEP EXPERIMENTS (for plots)
# ─────────────────────────────────────────────


def sweep_error_rate(message: str, rates: list, use_ecc: bool = True) -> list:
    """Run pipeline across a range of substitution error rates."""
    results = []
    for r in rates:
        res = run_pipeline(
            message,
            sub_rate=r,
            ins_rate=r / 2,
            del_rate=r / 2,
            use_ecc=use_ecc,
            verbose=False,
        )
        results.append(res["accuracy"])
    return results


def sweep_message_length(lengths: list, error_rate: float = 0.01, use_ecc: bool = True) -> list:
    """Run pipeline across increasing message lengths."""
    alphabet = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz 0123456789"
    results = []
    for length in lengths:
        msg = "".join(random.choices(alphabet, k=length))
        res = run_pipeline(
            msg,
            sub_rate=error_rate,
            ins_rate=error_rate / 2,
            del_rate=error_rate / 2,
            use_ecc=use_ecc,
            verbose=False,
        )
        results.append(res["accuracy"])
    return results


# ─────────────────────────────────────────────
# 8. GC CONTENT ANALYSIS
# ─────────────────────────────────────────────


def gc_content(dna: str) -> float:
    if not dna:
        return 0.0
    return (dna.count("G") + dna.count("C")) / len(dna)


def base_composition(dna: str) -> dict:
    total = len(dna)
    return {b: dna.count(b) / total * 100 for b in BASES}


# ─────────────────────────────────────────────
# 9. PLOTTING
# ─────────────────────────────────────────────


def generate_plots(message: str):
    random.seed(42)
    np.random.seed(42)

    rates = np.linspace(0.001, 0.08, 20)
    lengths = list(range(5, 105, 10))

    # --- data collection ---
    acc_no_ecc = sweep_error_rate(message, rates, use_ecc=False)
    acc_ecc = sweep_error_rate(message, rates, use_ecc=True)

    len_no_ecc = sweep_message_length(lengths, use_ecc=False)
    len_ecc = sweep_message_length(lengths, use_ecc=True)

    # base composition
    binary = text_to_binary(message)
    dna_clean = binary_to_dna(binary)
    comp = base_composition(dna_clean)

    # error breakdown for a single run
    err_types = ["Substitution", "Insertion", "Deletion"]
    err_counts = [0, 0, 0]
    test_dna = dna_clean * 5
    for base in test_dna:
        r = random.random()
        if r < 0.005:
            err_counts[2] += 1
        elif r < 0.01:
            err_counts[1] += 1
        elif r < 0.02:
            err_counts[0] += 1

    # ---- figure ----
    fig = plt.figure(figsize=(14, 10))
    fig.patch.set_facecolor("#0f1117")
    gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.45, wspace=0.35)

    DARK_BG = "#1a1d27"
    ACCENT1 = "#7c6fe0"  # purple
    ACCENT2 = "#1dbf91"  # teal
    ACCENT3 = "#e85d30"  # coral
    TEXT_COL = "#c2c0b6"

    def style_ax(ax, title):
        ax.set_facecolor(DARK_BG)
        ax.tick_params(colors=TEXT_COL, labelsize=8)
        for spine in ax.spines.values():
            spine.set_edgecolor("#444441")
        ax.set_title(title, color=TEXT_COL, fontsize=10, pad=8, fontweight="medium")
        ax.yaxis.label.set_color(TEXT_COL)
        ax.xaxis.label.set_color(TEXT_COL)

    # ── Plot 1: accuracy vs error rate ──
    ax1 = fig.add_subplot(gs[0, 0])
    ax1.plot(
        rates * 100,
        acc_no_ecc,
        color=ACCENT3,
        lw=2,
        label="No ECC",
        marker="o",
        ms=3,
    )
    ax1.plot(
        rates * 100,
        acc_ecc,
        color=ACCENT2,
        lw=2,
        label="With ECC (3x)",
        marker="s",
        ms=3,
    )
    ax1.set_xlabel("Substitution error rate (%)")
    ax1.set_ylabel("Base recovery accuracy")
    ax1.set_ylim(0, 1.05)
    ax1.legend(
        fontsize=8,
        labelcolor=TEXT_COL,
        facecolor=DARK_BG,
        edgecolor="#444441",
    )
    style_ax(ax1, "Recovery accuracy vs error rate")

    # ── Plot 2: accuracy vs message length ──
    ax2 = fig.add_subplot(gs[0, 1])
    ax2.plot(
        lengths,
        len_no_ecc,
        color=ACCENT3,
        lw=2,
        label="No ECC",
        marker="o",
        ms=3,
    )
    ax2.plot(
        lengths,
        len_ecc,
        color=ACCENT2,
        lw=2,
        label="With ECC",
        marker="s",
        ms=3,
    )
    ax2.set_xlabel("Message length (chars)")
    ax2.set_ylabel("Base recovery accuracy")
    ax2.set_ylim(0, 1.05)
    ax2.legend(
        fontsize=8,
        labelcolor=TEXT_COL,
        facecolor=DARK_BG,
        edgecolor="#444441",
    )
    style_ax(ax2, "Recovery accuracy vs message length")

    # ── Plot 3: base composition ──
    ax3 = fig.add_subplot(gs[0, 2])
    cols3 = [ACCENT1, ACCENT2, ACCENT3, "#f0a830"]
    bars = ax3.bar(comp.keys(), comp.values(), color=cols3, width=0.5)
    ax3.set_ylabel("Frequency (%)")
    ax3.set_ylim(0, 40)
    for bar, val in zip(bars, comp.values()):
        ax3.text(
            bar.get_x() + bar.get_width() / 2,
            bar.get_height() + 0.5,
            f"{val:.1f}%",
            ha="center",
            va="bottom",
            color=TEXT_COL,
            fontsize=8,
        )
    style_ax(ax3, "Base composition of encoded DNA")

    # ── Plot 4: error type distribution ──
    ax4 = fig.add_subplot(gs[1, 0])
    cols4 = [ACCENT3, ACCENT1, ACCENT2]
    _, _, autotexts = ax4.pie(
        err_counts,
        labels=err_types,
        colors=cols4,
        autopct="%1.1f%%",
        startangle=140,
        textprops={"color": TEXT_COL, "fontsize": 8},
        wedgeprops={"linewidth": 0.5, "edgecolor": DARK_BG},
    )
    for at in autotexts:
        at.set_color(DARK_BG)
        at.set_fontsize(8)
    style_ax(ax4, "TdT synthesis error breakdown")

    # ── Plot 5: ECC overhead vs accuracy gain ──
    ax5 = fig.add_subplot(gs[1, 1])
    repeats = [1, 2, 3, 4, 5]
    ecc_acc = []
    ecc_overhead = []
    base_dna = binary_to_dna(text_to_binary(message))
    for rep in repeats:
        enc = encode_ecc(base_dna, rep)
        err = simulate_tdt_errors(
            enc, sub_rate=0.02, ins_rate=0.01, del_rate=0.01, seed=42
        )
        dec = decode_ecc(err, rep)
        ecc_acc.append(base_accuracy(base_dna, dec))
        ecc_overhead.append(rep)
    ax5_r = ax5.twinx()
    ax5.bar(
        repeats,
        ecc_overhead,
        color=ACCENT1,
        alpha=0.5,
        width=0.4,
        label="Storage overhead (x)",
    )
    ax5_r.plot(repeats, ecc_acc, color=ACCENT2, lw=2, marker="D", ms=5, label="Accuracy")
    ax5.set_xlabel("ECC repeat factor")
    ax5.set_ylabel("Storage overhead (x)", color=ACCENT1)
    ax5_r.set_ylabel("Recovery accuracy", color=ACCENT2)
    ax5_r.set_ylim(0, 1.05)
    ax5.tick_params(axis="y", colors=ACCENT1, labelsize=8)
    ax5_r.tick_params(axis="y", colors=ACCENT2, labelsize=8)
    style_ax(ax5, "ECC overhead vs accuracy trade-off")

    # ── Plot 6: cumulative error along strand ──
    ax6 = fig.add_subplot(gs[1, 2])
    test = base_dna[:100] if len(base_dna) >= 100 else base_dna
    errs = simulate_tdt_errors(
        test, sub_rate=0.05, ins_rate=0.02, del_rate=0.02, seed=7
    )
    positions, cum_err = [], []
    count = 0
    for i, (o, e) in enumerate(zip(test, errs[: len(test)])):
        if o != e:
            count += 1
        positions.append(i)
        cum_err.append(count)
    ax6.fill_between(positions, cum_err, alpha=0.3, color=ACCENT3)
    ax6.plot(positions, cum_err, color=ACCENT3, lw=2)
    ax6.set_xlabel("Position along DNA strand")
    ax6.set_ylabel("Cumulative errors")
    style_ax(ax6, "Error accumulation along strand")

    fig.suptitle(
        "Module A — DNA Data Storage Pipeline Simulation",
        color="white",
        fontsize=13,
        fontweight="medium",
        y=0.98,
    )

    out_dir = Path(__file__).resolve().parent / "outputs"
    out_dir.mkdir(exist_ok=True)
    out_path = out_dir / "dna_pipeline_results.png"
    plt.savefig(
        out_path,
        dpi=150,
        bbox_inches="tight",
        facecolor=fig.get_facecolor(),
    )
    plt.close()
    print(f"\n [OK] Plot saved -> {out_path}")
    return out_path


# ─────────────────────────────────────────────
# 10. MAIN
# ─────────────────────────────────────────────

if __name__ == "__main__":
    random.seed(42)

    print("\n" + "=" * 55)
    print(" DNA DATA STORAGE PIPELINE SIMULATOR")
    print(" Module A — Encode / Synthesise / Retrieve / Decode")
    print("=" * 55)

    # ── Demo 1: short message, no ECC ──
    run_pipeline(
        "Hello DNA",
        sub_rate=0.02,
        ins_rate=0.01,
        del_rate=0.01,
        use_ecc=False,
    )

    # ── Demo 2: same message, with ECC ──
    run_pipeline(
        "Hello DNA",
        sub_rate=0.02,
        ins_rate=0.01,
        del_rate=0.01,
        use_ecc=True,
    )

    # ── Demo 3: longer research message ──
    run_pipeline(
        "TdT enzyme enables de novo DNA synthesis for data storage",
        sub_rate=0.01,
        ins_rate=0.005,
        del_rate=0.005,
        use_ecc=True,
    )

    # ── Demo 4: stress test at high error rate ──
    run_pipeline(
        "CRISPR Cas9 rewrites stored information in living cells",
        sub_rate=0.05,
        ins_rate=0.02,
        del_rate=0.02,
        use_ecc=True,
    )

    # ── Generate all plots ──
    print("\n Generating analysis plots...")
    generate_plots("DNA storage simulation research project 2025")

    print("\n [OK] All demos complete.")
    print(" -> Show your mentor: the plots + the terminal output above.\n")
