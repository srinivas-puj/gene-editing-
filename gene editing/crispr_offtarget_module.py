"""
Module C — CRISPR Off-Target Simulation for In-Vivo DNA Data Rewriting
=======================================================================
Based on: "Enzymes as green and sustainable tools for DNA data storage"
Liu et al., Chem. Commun., 2025, 61, 2891-2905

Run standalone:
    python crispr_offtarget_module.py

Or import into the main pipeline:
    from crispr_offtarget_module import CRISPRRewriter
"""

import random
import os
from pathlib import Path
from dataclasses import dataclass
from typing import List, Tuple, Dict

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

# ─────────────────────────────────────────────
# CONSTANTS
# ─────────────────────────────────────────────

BASES      = list("ACGT")
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
PAM        = "NGG"   # SpCas9 PAM

# Position-specific mismatch penalty weights
POSITION_WEIGHTS = np.array([
    0.1, 0.1, 0.2, 0.2, 0.3, 0.4, 0.4, 0.5,
    0.5, 0.6, 0.6, 0.7, 0.7, 0.8, 0.8, 0.9,
    0.9, 1.0, 1.0, 1.0
])

MISMATCH_PENALTY = {
    ("A", "A"): 0.0, ("A", "C"): 0.5, ("A", "G"): 0.4, ("A", "T"): 1.0,
    ("C", "A"): 0.5, ("C", "C"): 0.0, ("C", "G"): 1.0, ("C", "T"): 0.4,
    ("G", "A"): 0.4, ("G", "C"): 1.0, ("G", "G"): 0.0, ("G", "T"): 0.5,
    ("T", "A"): 1.0, ("T", "C"): 0.4, ("T", "G"): 0.5, ("T", "T"): 0.0,
}

# ─────────────────────────────────────────────
# 1. SEQUENCE UTILITIES
# ─────────────────────────────────────────────

def reverse_complement(seq: str) -> str:
    return "".join(COMPLEMENT.get(b, "N") for b in reversed(seq))


def random_dna(length: int, seed: int = None) -> str:
    if seed is not None:
        random.seed(seed)
    return "".join(random.choices(BASES, k=length))


def gc_content(seq: str) -> float:
    return (seq.count("G") + seq.count("C")) / len(seq) if seq else 0.0


def has_pam(seq: str, pam: str = "NGG") -> bool:
    if len(seq) < len(pam):
        return False
    for s, p in zip(seq[-len(pam):], pam):
        if p != "N" and s != p:
            return False
    return True

# ─────────────────────────────────────────────
# 2. gRNA DESIGN
# ─────────────────────────────────────────────

@dataclass
class GuideRNA:
    sequence:    str
    target_site: str
    gc_content:  float = 0.0
    on_target_score: float = 0.0

    def __post_init__(self):
        self.gc_content = gc_content(self.sequence)
        self.on_target_score = self._score_on_target()

    def _score_on_target(self) -> float:
        gc = self.gc_content
        gc_score  = 1.0 - abs(gc - 0.55) * 2
        poly_runs = max(
            self.sequence.count("AAAA"),
            self.sequence.count("TTTT"),
            self.sequence.count("CCCC"),
            self.sequence.count("GGGG"),
        )
        poly_penalty = 0.3 * poly_runs
        return max(0.0, min(1.0, gc_score - poly_penalty))


def design_grna(target_dna: str, guide_len: int = 20) -> List[GuideRNA]:
    guides = []
    for i in range(len(target_dna) - guide_len - 2):
        candidate = target_dna[i:i + guide_len]
        pam_region = target_dna[i + guide_len:i + guide_len + 3]
        if len(pam_region) == 3 and has_pam(pam_region):
            g = GuideRNA(
                sequence    = candidate,
                target_site = candidate + pam_region,
            )
            if g.gc_content >= 0.3:
                guides.append(g)
    return guides

# ─────────────────────────────────────────────
# 3. OFF-TARGET SCORING
# ─────────────────────────────────────────────

@dataclass
class OffTargetSite:
    sequence:       str
    mismatches:     int
    bulges:         int
    cfd_score:      float
    position:       int
    strand:         str
    is_dangerous:   bool = False

    def __post_init__(self):
        self.is_dangerous = self.cfd_score > 0.1 and self.mismatches <= 3


def cfd_score(guide: str, target: str, weights: np.ndarray = POSITION_WEIGHTS) -> float:
    if len(guide) != len(target):
        min_len = min(len(guide), len(target))
        guide, target = guide[:min_len], target[:min_len]

    score = 1.0
    for i, (g, t) in enumerate(zip(guide, target)):
        if g != t:
            w = weights[i] if i < len(weights) else 1.0
            penalty = MISMATCH_PENALTY.get((g, t), 0.5)
            score  *= (1.0 - w * penalty)
    return max(0.0, score)


def find_off_targets(
    guide:        GuideRNA,
    genome_pool:  str,
    max_mismatches: int = 4,
    guide_len:    int   = 20
) -> List[OffTargetSite]:
    off_targets = []
    strands = [(genome_pool, "+"), (reverse_complement(genome_pool), "-")]

    for seq, strand in strands:
        for i in range(len(seq) - guide_len - 2):
            site = seq[i:i + guide_len]
            pam  = seq[i + guide_len:i + guide_len + 3]

            if not has_pam(pam):
                continue

            mm = sum(g != t for g, t in zip(guide.sequence, site))
            if mm > max_mismatches:
                continue

            score = cfd_score(guide.sequence, site)

            off_targets.append(OffTargetSite(
                sequence   = site + pam,
                mismatches = mm,
                bulges     = 0,
                cfd_score  = score,
                position   = i,
                strand     = strand,
            ))

    off_targets = [o for o in off_targets if o.mismatches > 0]
    off_targets.sort(key=lambda x: x.cfd_score, reverse=True)
    return off_targets

# ─────────────────────────────────────────────
# 4. REWRITING ACCURACY SIMULATION
# ─────────────────────────────────────────────

@dataclass
class RewriteResult:
    original_data:    str
    new_data:         str
    target_edited:    bool
    off_target_edits: int
    rewrite_accuracy: float
    off_target_rate:  float
    guide:            GuideRNA = None


def simulate_crispr_rewrite(
    stored_dna:       str,
    new_data_dna:     str,
    genome_pool:      str,
    guide:            GuideRNA,
    off_targets:      List[OffTargetSite],
    cleavage_threshold: float = 0.5,
    repair_fidelity:  float = 0.95,
) -> RewriteResult:
    target_cleaved = guide.on_target_score > 0.4
    target_edited  = target_cleaved and random.random() < repair_fidelity

    if target_edited:
        edited_dna = list(new_data_dna)
        for i in range(len(edited_dna)):
            if random.random() > repair_fidelity:
                edited_dna[i] = random.choice([b for b in BASES if b != edited_dna[i]])
        result_dna = "".join(edited_dna)
    else:
        result_dna = stored_dna

    ot_fires = [
        ot for ot in off_targets
        if ot.cfd_score > cleavage_threshold and random.random() < ot.cfd_score
    ]

    min_len  = min(len(new_data_dna), len(result_dna))
    accuracy = sum(a == b for a, b in zip(new_data_dna[:min_len], result_dna[:min_len])) / min_len if min_len else 0.0

    return RewriteResult(
        original_data    = stored_dna,
        new_data         = result_dna,
        target_edited    = target_edited,
        off_target_edits = len(ot_fires),
        rewrite_accuracy = accuracy,
        off_target_rate  = len(ot_fires) / max(1, len(off_targets)),
        guide            = guide,
    )

# ─────────────────────────────────────────────
# 5. dCas9-APOBEC3A BASE EDITING SIMULATION
# ─────────────────────────────────────────────

def simulate_base_editing(
    dna:           str,
    guide:         GuideRNA,
    window_start:  int   = 4,
    window_end:    int   = 8,
    edit_efficiency: float = 0.7,
    bystander_rate:  float = 0.1,
) -> Tuple[str, Dict]:
    dna_list = list(dna)
    edits    = {"intended": 0, "bystander": 0, "positions": []}

    target_start = dna.find(guide.sequence[:15])
    if target_start == -1:
        return dna, edits

    for pos in range(len(dna_list)):
        relative = pos - target_start
        if dna_list[pos] == "C":
            if window_start <= relative <= window_end:
                if random.random() < edit_efficiency:
                    dna_list[pos] = "T"
                    edits["intended"] += 1
                    edits["positions"].append(pos)
            elif abs(relative - window_start) <= 2:
                if random.random() < bystander_rate:
                    dna_list[pos] = "T"
                    edits["bystander"] += 1
                    edits["positions"].append(pos)

    return "".join(dna_list), edits

# ─────────────────────────────────────────────
# 6. FULL CRISPR MODULE PIPELINE
# ─────────────────────────────────────────────

class CRISPRRewriter:
    def __init__(self, genome_size: int = 5000, seed: int = 42):
        random.seed(seed)
        np.random.seed(seed)
        self.genome = random_dna(genome_size, seed=seed)
        self.results_log: List[RewriteResult] = []

    def rewrite(
        self,
        stored_dna:  str,
        new_dna:     str,
        verbose:     bool = True
    ) -> RewriteResult:
        insert_pos = len(self.genome) // 2
        genome_ctx = (self.genome[:insert_pos] + stored_dna + self.genome[insert_pos:])

        guides = design_grna(stored_dna)
        if not guides:
            guides = [GuideRNA(
                sequence    = (stored_dna + "AAAAAAAAAAAAAAAAAAAAAA")[:20],
                target_site = (stored_dna + "AAAAAAAAAAAAAAAAAAAAAA")[:23],
            )]

        guide = max(guides, key=lambda g: g.on_target_score)
        off_targets = find_off_targets(guide, genome_ctx, max_mismatches=4)

        result = simulate_crispr_rewrite(
            stored_dna  = stored_dna,
            new_data_dna= new_dna,
            genome_pool = genome_ctx,
            guide       = guide,
            off_targets = off_targets,
        )
        self.results_log.append(result)

        if verbose:
            print(f"\n{'='*55}")
            print(f"  CRISPR REWRITE SIMULATION")
            print(f"  Guide RNA (20nt)  : {guide.sequence}")
            print(f"  On-target score   : {guide.on_target_score:.3f}")
            print(f"  GC content        : {guide.gc_content*100:.1f}%")
            print(f"  Off-target sites  : {len(off_targets)} found")
            dangerous = [o for o in off_targets if o.is_dangerous]
            print(f"  Dangerous sites   : {len(dangerous)} (CFD > 0.1, ≤3 mismatches)")
            if dangerous:
                print(f"  Top off-target    : {dangerous[0].sequence} "
                      f"(CFD={dangerous[0].cfd_score:.3f}, "
                      f"mm={dangerous[0].mismatches})")
            print(f"  Target edited     : {'Yes' if result.target_edited else 'No'}")
            print(f"  Off-target edits  : {result.off_target_edits}")
            print(f"  Rewrite accuracy  : {result.rewrite_accuracy*100:.2f}%")
            print(f"  Off-target rate   : {result.off_target_rate*100:.2f}%")
            print(f"{'='*55}")

        return result

    def sweep_thresholds(self, stored_dna: str, new_dna: str,
                         thresholds: list) -> Tuple[list, list]:
        accs, ot_rates = [], []
        guides = design_grna(stored_dna) or [GuideRNA(
            sequence=(stored_dna + "A"*20)[:20],
            target_site=(stored_dna + "A"*20)[:23])]
        guide = max(guides, key=lambda g: g.on_target_score)
        genome_ctx = self.genome[:2500] + stored_dna + self.genome[2500:]
        off_targets = find_off_targets(guide, genome_ctx)

        for thresh in thresholds:
            results = [
                simulate_crispr_rewrite(stored_dna, new_dna, genome_ctx,
                                        guide, off_targets,
                                        cleavage_threshold=thresh)
                for _ in range(30)
            ]
            accs.append(np.mean([r.rewrite_accuracy for r in results]))
            ot_rates.append(np.mean([r.off_target_rate for r in results]))
        return accs, ot_rates

# ─────────────────────────────────────────────
# 7. PLOTTING
# ─────────────────────────────────────────────

def generate_crispr_plots(rewriter: CRISPRRewriter, stored_dna: str, new_dna: str) -> str:
    random.seed(42)
    np.random.seed(42)

    guides = design_grna(stored_dna)
    if not guides:
        guides = [GuideRNA(sequence=(stored_dna+"A"*20)[:20],
                           target_site=(stored_dna+"A"*20)[:23])]
    guide       = max(guides, key=lambda g: g.on_target_score)
    genome_ctx  = rewriter.genome[:2500] + stored_dna + rewriter.genome[2500:]
    off_targets = find_off_targets(guide, genome_ctx, max_mismatches=4)

    mm_counts = [0, 0, 0, 0, 0]
    for ot in off_targets:
        if ot.mismatches <= 4:
            mm_counts[ot.mismatches] += 1

    cfd_scores = [ot.cfd_score for ot in off_targets]
    thresholds = np.linspace(0.05, 0.95, 20)
    accs, ot_rates = rewriter.sweep_thresholds(stored_dna, new_dna, thresholds)

    fidelities = np.linspace(0.5, 1.0, 15)
    fid_accs   = []
    for fid in fidelities:
        rws = [simulate_crispr_rewrite(stored_dna, new_dna, genome_ctx,
                                       guide, off_targets,
                                       repair_fidelity=fid)
               for _ in range(20)]
        fid_accs.append(np.mean([r.rewrite_accuracy for r in rws]))

    be_intended, be_bystander = [], []
    for _ in range(50):
        _, edits = simulate_base_editing(stored_dna, guide)
        be_intended.append(edits["intended"])
        be_bystander.append(edits["bystander"])

    fig = plt.figure(figsize=(15, 10))
    fig.patch.set_facecolor("#0f1117")
    gs  = gridspec.GridSpec(2, 3, figure=fig, hspace=0.45, wspace=0.38)

    DARK_BG  = "#1a1d27"
    ACCENT1  = "#7c6fe0"
    ACCENT2  = "#1dbf91"
    ACCENT3  = "#e85d30"
    ACCENT4  = "#f0a830"
    TEXT_COL = "#c2c0b6"

    def style_ax(ax, title):
        ax.set_facecolor(DARK_BG)
        ax.tick_params(colors=TEXT_COL, labelsize=8)
        for spine in ax.spines.values():
            spine.set_edgecolor("#444441")
        ax.set_title(title, color=TEXT_COL, fontsize=10, pad=8, fontweight="medium")
        ax.yaxis.label.set_color(TEXT_COL)
        ax.xaxis.label.set_color(TEXT_COL)

    ax1 = fig.add_subplot(gs[0, 0])
    bars = ax1.bar(range(5), mm_counts,
                   color=[ACCENT2, ACCENT1, ACCENT4, ACCENT3, "#c04820"],
                   width=0.6, edgecolor=DARK_BG, linewidth=0.5)
    ax1.set_xlabel("Number of mismatches")
    ax1.set_ylabel("Off-target site count")
    ax1.set_xticks(range(5))
    ax1.set_xticklabels(["0 (on)", "1", "2", "3", "4"])
    for bar, val in zip(bars, mm_counts):
        if val > 0:
            ax1.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.3,
                     str(val), ha="center", va="bottom", color=TEXT_COL, fontsize=8)
    style_ax(ax1, "Off-target sites by mismatch count")

    ax2 = fig.add_subplot(gs[0, 1])
    if cfd_scores:
        ax2.hist(cfd_scores, bins=20, color=ACCENT1, edgecolor=DARK_BG,
                 linewidth=0.4, alpha=0.85)
        ax2.axvline(0.1, color=ACCENT3, lw=1.5, linestyle="--",
                    label="Danger threshold (0.1)")
        ax2.legend(fontsize=8, labelcolor=TEXT_COL,
                   facecolor=DARK_BG, edgecolor="#444441")
    ax2.set_xlabel("CFD off-target score")
    ax2.set_ylabel("Count")
    style_ax(ax2, "CFD score distribution of off-target sites")

    ax3 = fig.add_subplot(gs[0, 2])
    sc = ax3.scatter(ot_rates, accs,
                     c=thresholds, cmap="plasma",
                     s=40, zorder=3, edgecolors="none")
    ax3.plot(ot_rates, accs, color=ACCENT2, lw=1, alpha=0.5, zorder=2)
    cb = plt.colorbar(sc, ax=ax3)
    cb.set_label("Cleavage threshold", color=TEXT_COL, fontsize=8)
    cb.ax.yaxis.set_tick_params(color=TEXT_COL, labelsize=7)
    plt.setp(plt.getp(cb.ax.axes, "yticklabels"), color=TEXT_COL)
    ax3.set_xlabel("Off-target edit rate")
    ax3.set_ylabel("Rewrite accuracy")
    style_ax(ax3, "Accuracy vs off-target rate\n(sweep cleavage threshold)")

    ax4 = fig.add_subplot(gs[1, 0])
    ax4.plot(fidelities * 100, fid_accs, color=ACCENT2, lw=2.5,
             marker="o", ms=4)
    ax4.fill_between(fidelities * 100, fid_accs, alpha=0.2, color=ACCENT2)
    ax4.set_xlabel("HDR repair fidelity (%)")
    ax4.set_ylabel("Rewrite accuracy")
    ax4.set_ylim(0, 1.05)
    style_ax(ax4, "Rewrite accuracy vs HDR fidelity")

    ax5 = fig.add_subplot(gs[1, 1])
    ax5.boxplot([be_intended, be_bystander],
                patch_artist=True,
                boxprops   =dict(facecolor=ACCENT1, color=TEXT_COL, alpha=0.7),
                medianprops=dict(color=ACCENT2, lw=2),
                whiskerprops=dict(color=TEXT_COL),
                capprops   =dict(color=TEXT_COL),
                flierprops =dict(markerfacecolor=ACCENT3, markersize=4))
    ax5.set_xticklabels(["Intended\n(C→T in window)",
                          "Bystander\n(off-window)"])
    ax5.set_ylabel("Edit count per run")
    style_ax(ax5, "dCas9-APOBEC3A base editing\n(intended vs bystander)")

    ax6 = fig.add_subplot(gs[1, 2])
    all_guides = design_grna(stored_dna + rewriter.genome[:200])[:20]
    if all_guides:
        gc_vals  = [g.gc_content * 100 for g in all_guides]
        ot_vals  = [g.on_target_score  for g in all_guides]
        sc6 = ax6.scatter(gc_vals, ot_vals,
                          c=ot_vals, cmap="RdYlGn",
                          s=60, zorder=3, edgecolors=DARK_BG, linewidth=0.5)
        best = max(all_guides, key=lambda g: g.on_target_score)
        ax6.scatter([best.gc_content * 100], [best.on_target_score],
                    s=120, color=ACCENT2, marker="*", zorder=4,
                    label="Selected guide")
        ax6.axvspan(40, 70, alpha=0.08, color=ACCENT2, label="Ideal GC range")
        ax6.legend(fontsize=8, labelcolor=TEXT_COL,
                   facecolor=DARK_BG, edgecolor="#444441")
        cb6 = plt.colorbar(sc6, ax=ax6)
        cb6.set_label("On-target score", color=TEXT_COL, fontsize=8)
        cb6.ax.yaxis.set_tick_params(color=TEXT_COL, labelsize=7)
        plt.setp(plt.getp(cb6.ax.axes, "yticklabels"), color=TEXT_COL)
    ax6.set_xlabel("GC content (%)")
    ax6.set_ylabel("On-target efficiency score")
    style_ax(ax6, "Guide RNA quality landscape")

    fig.suptitle(
        "Module C — CRISPR Off-Target Simulation for In-Vivo DNA Data Rewriting",
        color="white", fontsize=12, fontweight="medium", y=0.98
    )

    out_dir = Path(__file__).resolve().parent / "outputs"
    out_dir.mkdir(exist_ok=True)
    out_path = out_dir / "crispr_offtarget_results.png"
    plt.savefig(out_path, dpi=150, bbox_inches="tight",
                facecolor=fig.get_facecolor())
    plt.close()
    print(f"\n  ✓ Plot saved → {out_path}")
    return str(out_path)

# ─────────────────────────────────────────────
# 8. INTEGRATION WITH MODULE A
# ─────────────────────────────────────────────

def integrated_pipeline_demo():
    import sys
    import os

    sys.path.insert(0, os.path.dirname(__file__))
    from dna_storage_pipeline import (
        text_to_binary, binary_to_dna, dna_to_binary,
        binary_to_text, encode_ecc, decode_ecc,
        simulate_tdt_errors
    )

    print("\n" + "="*55)
    print("  INTEGRATED PIPELINE: Module A + Module C")
    print("="*55)

    original_msg = "Version 1: research data alpha"
    binary       = text_to_binary(original_msg)
    dna_stored   = encode_ecc(binary_to_dna(binary), repeat=3)
    dna_stored   = simulate_tdt_errors(dna_stored, sub_rate=0.005)
    print(f"\n  [Module A] Stored message : '{original_msg}'")
    print(f"  [Module A] DNA length     : {len(dna_stored)} bases (with 3× ECC)")

    new_msg    = "Version 2: research data beta updated"
    new_binary = text_to_binary(new_msg)
    new_dna    = binary_to_dna(new_binary)

    rewriter = CRISPRRewriter(genome_size=3000, seed=99)
    seg      = dna_stored[:60]
    new_seg  = new_dna[:60]
    result   = rewriter.rewrite(seg, new_seg, verbose=True)

    recovered_bits = dna_to_binary(decode_ecc(result.new_data, repeat=1))
    recovered_msg  = binary_to_text(recovered_bits)
    print(f"\n  [Module A] Decoded rewrite: '{recovered_msg}'")
    print(f"  [Combined] Rewrite accuracy: {result.rewrite_accuracy*100:.2f}%")
    print(f"  [Combined] Off-target edits: {result.off_target_edits}")

# ─────────────────────────────────────────────
# 9. MAIN
# ─────────────────────────────────────────────

if __name__ == "__main__":
    random.seed(42)
    np.random.seed(42)

    print("\n" + "="*55)
    print("  CRISPR OFF-TARGET MODULE")
    print("  Module C — In-Vivo DNA Data Rewriting Simulator")
    print("="*55)

    rewriter = CRISPRRewriter(genome_size=5000, seed=42)

    stored = "ATGCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG"
    new    = "TTGCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCA"
    rewriter.rewrite(stored, new)

    stored2 = "GCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
    new2    = "ACTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAC"
    rewriter.rewrite(stored2, new2)

    print(f"\n{'='*55}")
    print(f"  dCas9-APOBEC3A BASE EDITING DEMO")
    guide_ex = GuideRNA(sequence=stored[:20], target_site=stored[:23])
    edited, edits = simulate_base_editing(stored, guide_ex)
    print(f"  Original : {stored[:30]}...")
    print(f"  Edited   : {edited[:30]}...")
    print(f"  Intended C→T edits : {edits['intended']}")
    print(f"  Bystander edits    : {edits['bystander']}")
    print(f"{'='*55}")

    integrated_pipeline_demo()

    print("\n  Generating CRISPR analysis plots...")
    generate_crispr_plots(rewriter, stored, new)

    print("\n  ✓ Module C complete.")
    print("  → You now have Module A + Module C ready for your review.\n")