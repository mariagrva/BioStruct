"""Clean RNA secondary-structure folding & pharmaceutical stability module powered by ViennaRNA."""

from __future__ import annotations

import re
from typing import Dict, List, Tuple

import RNA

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


def fold_rna_viennarna(sequence: str, temperature_c: float = 37.0) -> Dict[str, object]:
    """Run ViennaRNA MFE folding, partition function pairing probabilities, and 2D layout coordinates."""
    seq = clean_rna_sequence(sequence)
    if len(seq) < 8:
        raise ValueError("Please enter at least 8 RNA nucleotides (A, U, G, C — DNA 'T' is converted to 'U').")
    if len(seq) > 600:
        raise ValueError("For clean interactive 2D visualization, please enter up to 600 nucleotides.")

    md = RNA.md()
    md.temperature = float(temperature_c)

    fc = RNA.fold_compound(seq, md)
    structure, mfe = fc.mfe()

    # Partition function -> per-nucleotide base-pairing probability matrix (1-indexed in ViennaRNA)
    fc.pf()
    bpp = fc.bpp()
    n = len(seq)
    paired_prob: List[float] = []
    for i in range(1, n + 1):
        p = 0.0
        for j in range(1, n + 1):
            if i < j:
                p += bpp[i][j]
            elif j < i:
                p += bpp[j][i]
        paired_prob.append(round(min(p, 1.0) * 100.0, 1))

    # Exact 2D stem-loop layout coordinates from ViennaRNA
    xy_obj = RNA.get_xy_coordinates(structure)
    xs = [float(xy_obj.get(i).X) for i in range(n)]
    ys = [float(xy_obj.get(i).Y) for i in range(n)]

    pairs = parse_base_pairs(structure)
    paired_bases = len(pairs) * 2
    paired_pct = round((paired_bases / n) * 100.0, 1)
    unpaired_pct = round(100.0 - paired_pct, 1)
    gc_pct = round(((seq.count("G") + seq.count("C")) / n) * 100.0, 1)
    mw_kda = round((sum(RNA_NT_MW[b] for b in seq) + 159.0) / 1000.0, 2)  # +5'-triphosphate/monophosphate approx

    # Count unpaired pyrimidines/purines as a simple proxy for in-line hydrolytic cleavage exposure
    unpaired_u_count = sum(1 for ch, nt in zip(structure, seq) if ch == "." and nt == "U")

    # Simple pharmaceutical stability interpretation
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
