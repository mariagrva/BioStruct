"""Clean RNA secondary-structure folding & pharmaceutical stability module (ViennaRNA + pure-Python fallback)."""

from __future__ import annotations

import math
import re
from typing import Dict, List, Tuple

try:
    import RNA  # type: ignore

    HAS_VIENNARNA = True
except ImportError:
    RNA = None
    HAS_VIENNARNA = False

# Curated pharmaceutical & therapeutic RNA examples
RNA_EXAMPLES: Dict[str, Dict[str, str]] = {
    "mRNA Vaccine 5'-UTR (BNT162b2 / α-Globin Leader, 55 nt)": {
        "seq": "GAAUAAACUAGUAUUCUUCUGGUCCCCACAGACUCAGAGAGAACCCGCCACCAUG",
        "note": (
            "Human α-globin 5'-UTR used in Pfizer/BioNTech BNT162b2 mRNA. Notice how the region right around the "
            "AUG start codon stays unpaired/open so ribosomes can initiate translation efficiently."
        ),
    },
    "Anti-VEGF RNA Aptamer Core (Pegaptanib-Style Stem-Loop, 27 nt)": {
        "seq": "CGGAAGAAUUGGGAAGGACGCUUCCCG",
        "note": (
            "Compact therapeutic RNA aptamer motif (inspired by Pegaptanib / Macugen® targeting VEGF). "
            "A tight, low-energy paired stem holds the binding loop in the right 3D shape."
        ),
    },
    "Therapeutic shRNA / siRNA Precursor Hairpin (49 nt)": {
        "seq": "GGACUACUUCGUGGUGAAGUUCAAGAGACUUCACCACGAAGUAGUCCUU",
        "note": (
            "Classic 21-bp double-stranded stem + loop precursor processed by Dicer into an active siRNA duplex "
            "for targeted mRNA gene silencing."
        ),
    },
}

# Average molecular weight of ssRNA nucleotides (Da)
RNA_NT_MW: Dict[str, float] = {
    "A": 329.21,
    "U": 306.17,
    "G": 345.21,
    "C": 305.18,
}

# Approximate base-pair stabilization weights (kcal/mol) for pure-Python fallback DP
_PAIR_ENERGY: Dict[Tuple[str, str], float] = {
    ("G", "C"): -3.0,
    ("C", "G"): -3.0,
    ("A", "U"): -2.0,
    ("U", "A"): -2.0,
    ("G", "U"): -1.0,
    ("U", "G"): -1.0,
}


def clean_rna_sequence(raw: str) -> str:
    """Clean FASTA/text input and convert DNA 'T' to RNA 'U', keeping only A, U, G, C."""
    lines = [ln.strip() for ln in raw.splitlines() if not ln.strip().startswith(">")]
    joined = "".join(lines).upper().replace("T", "U")
    return re.sub(r"[^AUGC]", "", joined)


def parse_base_pairs(dot_bracket: str) -> List[Tuple[int, int]]:
    """Return 0-based (i, j) index pairs from a dot-bracket secondary structure string."""
    stack: List[int] = []
    pairs: List[Tuple[int, int]] = []
    for idx, ch in enumerate(dot_bracket):
        if ch == "(":
            stack.append(idx)
        elif ch == ")" and stack:
            i = stack.pop()
            pairs.append((i, idx))
    return pairs


def _fallback_fold_rna(seq: str, temperature_c: float) -> Tuple[str, float, List[float], List[float], List[float]]:
    """Pure-Python weighted Nussinov DP RNA folder + circular/stem 2D layout (zero C dependencies)."""
    n = len(seq)
    min_loop = 3
    # Temperature scaling factor (higher temp weakens base pairs)
    temp_scale = max(0.35, 1.0 - (temperature_c - 37.0) * 0.012)

    # DP table storing minimum (most negative) energy on interval [i, j]
    dp = [[0.0] * n for _ in range(n)]
    for span in range(min_loop + 1, n):
        for i in range(n - span):
            j = i + span
            best = dp[i + 1][j]
            if dp[i][j - 1] < best:
                best = dp[i][j - 1]
            e_pair = _PAIR_ENERGY.get((seq[i], seq[j]), 0.0)
            if e_pair < 0.0:
                # Favor stacked base pairs (adjacent pair inside)
                stack_bonus = -0.8 if (i + 1 < j - 1 and _PAIR_ENERGY.get((seq[i + 1], seq[j - 1]), 0.0) < 0) else 0.0
                cand = dp[i + 1][j - 1] + (e_pair + stack_bonus) * temp_scale * 0.45
                if cand < best:
                    best = cand
            for k in range(i + 1, j):
                bif = dp[i][k] + dp[k + 1][j]
                if bif < best:
                    best = bif
            dp[i][j] = best

    # Traceback dot-bracket structure
    chars = ["."] * n

    def _trace(i: int, j: int) -> None:
        if j - i <= min_loop:
            return
        if abs(dp[i][j] - dp[i + 1][j]) < 1e-6:
            _trace(i + 1, j)
        elif abs(dp[i][j] - dp[i][j - 1]) < 1e-6:
            _trace(i, j - 1)
        else:
            e_pair = _PAIR_ENERGY.get((seq[i], seq[j]), 0.0)
            stack_bonus = -0.8 if (i + 1 < j - 1 and _PAIR_ENERGY.get((seq[i + 1], seq[j - 1]), 0.0) < 0) else 0.0
            if e_pair < 0.0 and abs(dp[i][j] - (dp[i + 1][j - 1] + (e_pair + stack_bonus) * temp_scale * 0.45)) < 1e-5:
                chars[i] = "("
                chars[j] = ")"
                _trace(i + 1, j - 1)
                return
            for k in range(i + 1, j):
                if abs(dp[i][j] - (dp[i][k] + dp[k + 1][j])) < 1e-5:
                    _trace(i, k)
                    _trace(k + 1, j)
                    return

    _trace(0, n - 1)
    structure = "".join(chars)
    mfe = round(dp[0][n - 1], 2)

    # Approximate per-base pairing confidence from local stem neighborhood
    paired_prob: List[float] = []
    for idx, ch in enumerate(structure):
        if ch in "()":
            neighbors = sum(
                1 for d in (-1, 1) if 0 <= idx + d < n and structure[idx + d] in "()"
            )
            paired_prob.append(88.0 if neighbors == 2 else (74.0 if neighbors == 1 else 58.0))
        else:
            paired_prob.append(12.0)

    # Clean circular chord 2D layout so base pairs render clearly without overlap
    radius = max(12.0, n * 0.35)
    xs: List[float] = []
    ys: List[float] = []
    for idx in range(n):
        angle = (2.0 * math.pi * idx) / n - math.pi / 2.0
        xs.append(radius * math.cos(angle))
        ys.append(radius * math.sin(angle))

    return structure, mfe, paired_prob, xs, ys


def fold_rna_viennarna(
    sequence: str,
    temperature_c: float = 37.0,
    force_fallback: bool = False,
) -> Dict[str, object]:
    """Run ViennaRNA MFE folding (with automatic pure-Python fallback if C library is unavailable)."""
    seq = clean_rna_sequence(sequence)
    if len(seq) < 8:
        raise ValueError("Please enter at least 8 RNA nucleotides (A, U, G, C — DNA 'T' is converted to 'U').")
    if len(seq) > 600:
        raise ValueError("For clean interactive 2D visualization, please enter up to 600 nucleotides.")

    n = len(seq)
    if HAS_VIENNARNA and not force_fallback:
        md = RNA.md()
        md.temperature = float(temperature_c)
        fc = RNA.fold_compound(seq, md)
        structure, mfe = fc.mfe()
        fc.pf()
        bpp = fc.bpp()
        paired_prob: List[float] = []
        for i in range(1, n + 1):
            p = 0.0
            for j in range(1, n + 1):
                if i < j:
                    p += bpp[i][j]
                elif j < i:
                    p += bpp[j][i]
            paired_prob.append(round(min(p, 1.0) * 100.0, 1))
        xy_obj = RNA.get_xy_coordinates(structure)
        xs = [float(xy_obj.get(i).X) for i in range(n)]
        ys = [float(xy_obj.get(i).Y) for i in range(n)]
        engine_used = "ViennaRNA (University of Vienna)"
    else:
        structure, mfe, paired_prob, xs, ys = _fallback_fold_rna(seq, float(temperature_c))
        engine_used = "Built-in Pure-Python Thermodynamic Folder (ViennaRNA unavailable on host)"

    pairs = parse_base_pairs(structure)
    paired_bases = len(pairs) * 2
    paired_pct = round((paired_bases / n) * 100.0, 1)
    unpaired_pct = round(100.0 - paired_pct, 1)
    gc_pct = round(((seq.count("G") + seq.count("C")) / n) * 100.0, 1)
    mw_kda = round((sum(RNA_NT_MW[b] for b in seq) + 159.0) / 1000.0, 2)
    unpaired_u_count = sum(1 for ch, nt in zip(structure, seq) if ch == "." and nt == "U")

    if mfe / n <= -0.35:
        stability_note = (
            f"Strongly folded structure ({mfe:.1f} kcal/mol, {paired_pct:.0f}% paired). High structural rigidity reduces "
            "single-stranded hydrolytic cleavage; if this is an mRNA 5'-UTR, check that the start codon isn't locked in a tight stem."
        )
    elif mfe / n <= -0.15:
        stability_note = (
            f"Moderately folded ({mfe:.1f} kcal/mol, {paired_pct:.0f}% paired) — balanced accessibility and structural protection."
        )
    else:
        stability_note = (
            f"Mostly open / single-stranded ({unpaired_pct:.0f}% unpaired). Good ribosome accessibility for translation, "
            "but higher exposure to in-line RNA hydrolysis during liquid storage (cold-chain / LNP protection is important)."
        )

    return {
        "engine": engine_used,
        "sequence": seq,
        "length": n,
        "temperature_c": temperature_c,
        "structure": structure,
        "mfe_kcal": round(float(mfe), 2),
        "gc_pct": gc_pct,
        "paired_pct": paired_pct,
        "unpaired_pct": unpaired_pct,
        "mw_kda": mw_kda,
        "unpaired_u_count": unpaired_u_count,
        "paired_prob": paired_prob,
        "pairs": pairs,
        "xs": xs,
        "ys": ys,
        "stability_note": stability_note,
    }
