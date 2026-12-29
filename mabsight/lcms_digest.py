"""In silico proteolytic digestion and high-resolution LC-MS peptide mapping calculator."""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

from .liabilities import LiabilityHit

# Exact IUPAC monoisotopic amino acid residue masses (Da)
AA_MONO_MASS: Dict[str, float] = {
    "G": 57.021464,
    "A": 71.037114,
    "S": 87.032028,
    "P": 97.052764,
    "V": 99.068414,
    "T": 101.047678,
    "C": 103.009185,
    "I": 113.084064,
    "L": 113.084064,
    "N": 114.042927,
    "D": 115.026943,
    "Q": 128.058578,
    "K": 128.094963,
    "E": 129.042593,
    "M": 131.040485,
    "H": 137.058912,
    "F": 147.068414,
    "R": 156.101111,
    "Y": 163.063329,
    "W": 186.079313,
}

# Average amino acid residue masses (Da)
AA_AVG_MASS: Dict[str, float] = {
    "G": 57.0519,
    "A": 71.0788,
    "S": 87.0782,
    "P": 97.1167,
    "V": 99.1326,
    "T": 101.1051,
    "C": 103.1388,
    "I": 113.1594,
    "L": 113.1594,
    "N": 114.1038,
    "D": 115.0886,
    "Q": 128.1307,
    "K": 128.1741,
    "E": 129.1155,
    "M": 131.1926,
    "H": 137.1411,
    "F": 147.1766,
    "R": 156.1875,
    "Y": 163.1760,
    "W": 186.2132,
}

# Kyte-Doolittle hydropathy values (proxy for C18 RP-HPLC retention tendency)
KYTE_DOOLITTLE: Dict[str, float] = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5,
    "M": 1.9, "A": 1.8, "G": -0.4, "T": -0.7, "S": -0.8,
    "W": -0.9, "Y": -1.3, "P": -1.6, "H": -3.2, "E": -3.5,
    "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}

H2O_MONO = 18.010565
H2O_AVG = 18.01528
PROTON_MASS = 1.007276
CARBAMIDOMETHYL_MONO = 57.021464  # Standard IAA alkylation of reduced Cys
CARBAMIDOMETHYL_AVG = 57.0513
C13_DIFF = 1.003355  # 13C - 12C mass difference (Da)


@dataclass
class DigestPeptide:
    """An in silico proteolytic peptide with LC-MS mass-to-charge properties."""

    peptide_id: str
    chain_type: str
    enzyme: str
    start_idx: int  # 0-based inclusive
    end_idx: int  # 0-based exclusive
    sequence: str
    length: int
    missed_cleavages: int
    cys_count: int
    mono_mass: float
    avg_mass: float
    mz_1: float
    mz_2: float
    mz_3: float
    mz_4: float
    gravy: float
    lcms_suitability: str


@dataclass
class LiabilityPeptideMapping:
    """Links a 3D liability hit directly to its monitoring peptide for LC-MS peptide mapping."""

    site_label: str
    chain_type: str
    region: str
    category: str
    risk_tier: str
    risk_score: float
    rsa_pct: float
    enzyme: str
    peptide_id: str
    peptide_seq: str
    peptide_len: int
    site_pos_in_peptide: int  # 1-based position inside peptide
    native_mono_mass: float
    delta_mass_mono: Optional[float]
    modified_mono_mass: Optional[float]
    native_mz_2: float
    modified_mz_2: Optional[float]
    native_mz_3: float
    modified_mz_3: Optional[float]
    delta_mz_2: Optional[float]
    delta_mz_3: Optional[float]
    lcms_suitability: str
    hplc_shift: str
    ms_method: str


def calculate_peptide_masses(
    seq: str,
    alkylate_cys: bool = True,
) -> Tuple[float, float]:
    """Calculate neutral monoisotopic and average masses (Da) for a peptide sequence."""
    mono = H2O_MONO
    avg = H2O_AVG
    for aa in seq:
        mono += AA_MONO_MASS.get(aa, 0.0)
        avg += AA_AVG_MASS.get(aa, 0.0)
        if alkylate_cys and aa == "C":
            mono += CARBAMIDOMETHYL_MONO
            avg += CARBAMIDOMETHYL_AVG
    return mono, avg


def mz_for_charge(neutral_mass: float, charge: int) -> float:
    """Compute m/z for [M + zH]^z+ ion."""
    return (neutral_mass + charge * PROTON_MASS) / charge


def _cleavage_sites(seq: str, enzyme: str) -> List[int]:
    """Return 0-based end indices (exclusive) where the protease cleaves."""
    sites = [0]
    n = len(seq)
    for i, aa in enumerate(seq):
        next_aa = seq[i + 1] if i + 1 < n else ""
        cleave = False
        if enzyme == "Trypsin":
            # Cleaves C-terminal to K or R, unless followed by Proline
            cleave = aa in ("K", "R") and next_aa != "P"
        elif enzyme == "Lys-C":
            # Cleaves C-terminal to K (widely used in mAb peptide mapping)
            cleave = aa == "K"
        elif enzyme == "Chymotrypsin":
            # High-specificity cleavage C-terminal to F, Y, W, L (not before P)
            cleave = aa in ("F", "Y", "W", "L") and next_aa != "P"
        if cleave:
            sites.append(i + 1)
    if sites[-1] != n:
        sites.append(n)
    return sites


def _assess_lcms_suitability(length: int, mz2: float, mz3: float) -> str:
    """Evaluate whether a peptide falls in the optimal LC-MS/MS detection window."""
    if length < 5:
        return "Too Short (poor C18 retention -> try Lys-C/Chymotrypsin)"
    if length > 45:
        return "Very Long (low MS2 fragmentation -> try Chymotrypsin)"
    if 300.0 <= mz2 <= 1800.0 or 300.0 <= mz3 <= 1800.0:
        return "Optimal (300-1800 m/z)"
    return "High m/z (check z=+3/+4)"


def digest_sequence(
    sequence: str,
    chain_type: str,
    enzyme: str = "Trypsin",
    alkylate_cys: bool = True,
) -> List[DigestPeptide]:
    """Perform complete (0 missed cleavages) in silico digestion of an antibody chain."""
    cuts = _cleavage_sites(sequence, enzyme)
    prefix = "H" if chain_type == "Heavy" else "L"
    enz_tag = {"Trypsin": "T", "Lys-C": "K", "Chymotrypsin": "C"}.get(enzyme, "P")

    peptides: List[DigestPeptide] = []
    for p_idx in range(len(cuts) - 1):
        start = cuts[p_idx]
        end = cuts[p_idx + 1]
        p_seq = sequence[start:end]
        if not p_seq:
            continue
        mono, avg = calculate_peptide_masses(p_seq, alkylate_cys=alkylate_cys)
        mz1 = mz_for_charge(mono, 1)
        mz2 = mz_for_charge(mono, 2)
        mz3 = mz_for_charge(mono, 3)
        mz4 = mz_for_charge(mono, 4)
        gravy = sum(KYTE_DOOLITTLE.get(aa, 0.0) for aa in p_seq) / len(p_seq)
        suitability = _assess_lcms_suitability(len(p_seq), mz2, mz3)

        peptides.append(
            DigestPeptide(
                peptide_id=f"{prefix}-{enz_tag}{p_idx + 1}",
                chain_type=chain_type,
                enzyme=enzyme,
                start_idx=start,
                end_idx=end,
                sequence=p_seq,
                length=len(p_seq),
                missed_cleavages=0,
                cys_count=p_seq.count("C"),
                mono_mass=round(mono, 4),
                avg_mass=round(avg, 4),
                mz_1=round(mz1, 4),
                mz_2=round(mz2, 4),
                mz_3=round(mz3, 4),
                mz_4=round(mz4, 4),
                gravy=round(gravy, 2),
                lcms_suitability=suitability,
            )
        )
    return peptides


def map_liabilities_to_peptides(
    liabilities: List[LiabilityHit],
    peptides_by_chain: Dict[str, List[DigestPeptide]],
) -> List[LiabilityPeptideMapping]:
    """Map each detected 3D liability to its exact proteolytic monitoring peptide and m/z shift."""
    mappings: List[LiabilityPeptideMapping] = []
    for hit in liabilities:
        chain_peptides = peptides_by_chain.get(hit.chain_type, [])
        matched: Optional[DigestPeptide] = None
        for pep in chain_peptides:
            if pep.start_idx <= hit.seq_index < pep.end_idx:
                matched = pep
                break
        if matched is None:
            continue

        pos_in_pep = hit.seq_index - matched.start_idx + 1
        delta = hit.delta_mass_mono
        if delta is not None:
            mod_mono = round(matched.mono_mass + delta, 4)
            mod_mz2 = round(mz_for_charge(mod_mono, 2), 4)
            mod_mz3 = round(mz_for_charge(mod_mono, 3), 4)
            dmz2 = round(mod_mz2 - matched.mz_2, 4)
            dmz3 = round(mod_mz3 - matched.mz_3, 4)
        else:
            mod_mono = mod_mz2 = mod_mz3 = dmz2 = dmz3 = None

        mappings.append(
            LiabilityPeptideMapping(
                site_label=hit.site_label,
                chain_type=hit.chain_type,
                region=hit.region,
                category=hit.category,
                risk_tier=hit.risk_tier,
                risk_score=hit.risk_score,
                rsa_pct=round(min(hit.rsa, 1.0) * 100.0, 1),
                enzyme=matched.enzyme,
                peptide_id=matched.peptide_id,
                peptide_seq=matched.sequence,
                peptide_len=matched.length,
                site_pos_in_peptide=pos_in_pep,
                native_mono_mass=matched.mono_mass,
                delta_mass_mono=round(delta, 4) if delta is not None else None,
                modified_mono_mass=mod_mono,
                native_mz_2=matched.mz_2,
                modified_mz_2=mod_mz2,
                native_mz_3=matched.mz_3,
                modified_mz_3=mod_mz3,
                delta_mz_2=dmz2,
                delta_mz_3=dmz3,
                lcms_suitability=matched.lcms_suitability,
                hplc_shift=hit.hplc_shift,
                ms_method=hit.ms_method,
            )
        )
    return mappings


def simulate_isotopic_envelope(
    neutral_mono_mass: float,
    charge: int = 2,
    n_peaks: int = 6,
) -> List[Tuple[float, float]]:
    """Generate an approximate Averagine 13C isotopic envelope [(m/z, relative_intensity_%)] for a peptide.

    Uses the Averagine model (Senko et al., 1995): ~4.9384 carbons per 111.1254 Da residue,
    with natural 13C abundance ~1.07%, modeled as a Poisson distribution across M0..M5.
    """
    est_carbons = (neutral_mono_mass / 111.1254) * 4.9384
    lam = est_carbons * 0.0107
    base_mz = mz_for_charge(neutral_mono_mass, charge)

    raw_intensities = [math.exp(-lam) * (lam ** k) / math.factorial(k) for k in range(n_peaks)]
    max_i = max(raw_intensities) if raw_intensities else 1.0
    envelope = []
    for k, inten in enumerate(raw_intensities):
        mz_k = base_mz + (k * C13_DIFF) / charge
        envelope.append((round(mz_k, 4), round((inten / max_i) * 100.0, 2)))
    return envelope
