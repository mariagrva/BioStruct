"""Biopharmaceutical chemical degradation & PTM liability scanner with 3D SASA risk stratification."""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

from .structure_sasa import ResidueSurface


@dataclass(frozen=True)
class LiabilityRule:
    """Definition of a sequence motif associated with biologic instability or PTM."""

    name: str
    category: str
    pattern: str
    intrinsic_severity: str  # "High", "Medium", "Low"
    delta_mass_mono: Optional[float]  # Da; None for cleavage
    analytical_note: str
    hplc_shift: str
    ms_method: str


# Curated from biopharma CMC / antibody developability literature:
# Sydow et al. (2014) PLoS ONE; Lu et al. (2019) mAbs; Xu et al. (2019) mAbs
LIABILITY_RULES: List[LiabilityRule] = [
    LiabilityRule(
        name="Asn Deamidation (Fast Motif)",
        category="Deamidation",
        pattern=r"N[GSTH]",
        intrinsic_severity="High",
        delta_mass_mono=+0.984016,
        analytical_note="Converts Asn to Asp/isoAsp via succinimide intermediate; accelerated at neutral/alkaline pH.",
        hplc_shift="Acidic variant peak on IEX/cIEF; slight RP-HPLC shift (isoAsp elutes slightly earlier/later).",
        ms_method="High-res LC-MS (+0.9840 Da, overlaps M+1 13C peak -> requires Orbitrap/Q-TOF resolution).",
    ),
    LiabilityRule(
        name="Asn Deamidation (Moderate Motif)",
        category="Deamidation",
        pattern=r"N[NADFY]",
        intrinsic_severity="Medium",
        delta_mass_mono=+0.984016,
        analytical_note="Moderate deamidation kinetics; clinically relevant if highly exposed in CDR loop.",
        hplc_shift="Acidic charge variant on IEX/cIEF.",
        ms_method="High-res LC-MS (+0.9840 Da monoisotopic shift).",
    ),
    LiabilityRule(
        name="Asp Isomerization (Isobaric)",
        category="Isomerization",
        pattern=r"D[GSTDH]",
        intrinsic_severity="High",
        delta_mass_mono=0.0,
        analytical_note="Converts Asp to isoAsp (beta-linkage); introduces a methylene kink in CDR backbone that can abolish antigen binding.",
        hplc_shift="CRITICAL: 0.0000 Da mass shift! Detected by RP-HPLC retention-time split peak (isoAsp typically elutes earlier).",
        ms_method="LC-MS/MS with ETD (diagnostic c+57 / z-57 reporter ions) + RP-HPLC RT separation.",
    ),
    LiabilityRule(
        name="Met Oxidation",
        category="Oxidation",
        pattern=r"M",
        intrinsic_severity="Medium",
        delta_mass_mono=+15.994915,
        analytical_note="Methionine sulfoxide formation under oxidative/light stress; can impact FcRn or antigen affinity.",
        hplc_shift="More polar -> elutes significantly EARLIER on C18 RP-HPLC.",
        ms_method="LC-MS (+15.9949 Da sulfoxide; +31.9898 Da sulfone; diagnostic -64 Da CH3SOH neutral loss in MS/MS).",
    ),
    LiabilityRule(
        name="Trp Oxidation",
        category="Oxidation",
        pattern=r"W",
        intrinsic_severity="Medium",
        delta_mass_mono=+15.994915,
        analytical_note="Photo-oxidation under UV/visible light stress to hydroxy-Trp (+16 Da), kynurenine (+4 Da), or N-formylkynurenine (+32 Da).",
        hplc_shift="Earlier RP-HPLC elution + altered UV absorbance at 280/320 nm.",
        ms_method="LC-MS (+15.9949 Da, +3.9949 Da, +31.9898 Da) + photo-stress forced degradation.",
    ),
    LiabilityRule(
        name="Fab N-Linked Glycosylation",
        category="Glycosylation",
        pattern=r"N[^P][ST]",
        intrinsic_severity="High",
        delta_mass_mono=+1444.5339,
        analytical_note="Canonical N-X-S/T sequon in Fab variable domain can introduce heterogeneous glycans affecting affinity and PK.",
        hplc_shift="Broad/shifted RP-HPLC peaks; distinct glycoform ladder in intact/subunit MS.",
        ms_method="Intact/Fab LC-MS (+1444.5 Da for G0F) & PNGase F deglycosylation (+0.9840 Da N->D signature).",
    ),
    LiabilityRule(
        name="Asp-Pro Acid Hydrolysis",
        category="Fragmentation",
        pattern=r"DP",
        intrinsic_severity="Medium",
        delta_mass_mono=None,
        analytical_note="Labile peptide bond prone to non-enzymatic backbone cleavage at low pH (e.g., viral inactivation / low-pH elution).",
        hplc_shift="Low-molecular-weight (LMW) clip fragments on CE-SDS & SEC-HPLC.",
        ms_method="Reduced/non-reduced intact LC-MS showing truncated C-/N-terminal clip masses.",
    ),
]


@dataclass
class LiabilityHit:
    """A single detected liability motif enriched with 3D structural context."""

    chain_type: str  # "Heavy" or "Light"
    chain_id: str
    seq_index: int  # 0-based index in chain sequence
    pdb_resseq: int
    pdb_icode: str
    motif: str
    name: str
    category: str
    region: str  # e.g., "CDR-H3", "FR2"
    in_cdr: bool
    sasa: float
    rsa: float
    exposure_class: str
    intrinsic_severity: str
    risk_score: float  # 0-100 composite score
    risk_tier: str  # "Critical", "High", "Moderate", "Low (Buried)"
    delta_mass_mono: Optional[float]
    analytical_note: str
    hplc_shift: str
    ms_method: str

    @property
    def site_label(self) -> str:
        icode = self.pdb_icode.strip()
        prefix = "H" if self.chain_type == "Heavy" else "L"
        aa_char = self.motif[-1] if self.motif.startswith("N-term ") else self.motif[0]
        return f"{prefix}:{aa_char}{self.pdb_resseq}{icode} ({self.motif})"


def _compute_composite_risk(
    intrinsic_severity: str,
    in_cdr: bool,
    rsa: float,
    category: str,
) -> Tuple[float, str]:
    """Combine sequence motif kinetics, CDR location, and 3D solvent exposure into a 0-100 risk score.

    Key scientific principle:
    A fast motif (e.g., NG/DG) that is deeply buried (RSA < 10%) in framework is structurally shielded,
    whereas a solvent-exposed (RSA >= 25%) motif inside a CDR loop directly threatens antigen binding
    and potency during shelf-life stability studies.
    """
    base_map = {"High": 45.0, "Medium": 30.0, "Low": 15.0}
    score = base_map.get(intrinsic_severity, 25.0)

    # Region contribution (CDR loops directly mediate target binding)
    if in_cdr:
        score += 25.0
    elif category == "Pyroglutamate":
        score += 10.0  # N-terminus is always solvent-accessible and routine CQA

    # 3D solvent exposure contribution (the critical structural filter)
    if rsa >= 0.40:
        score += 30.0
    elif rsa >= 0.25:
        score += 22.0
    elif rsa >= 0.10:
        score += 8.0
    else:
        # Buried residues are strongly protected from solvent/reactants
        score = min(score * 0.42, 24.0)

    score = round(min(100.0, max(0.0, score)), 1)

    if rsa < 0.10 and category != "Pyroglutamate":
        tier = "Low (Buried)"
    elif score >= 80.0:
        tier = "Critical"
    elif score >= 60.0:
        tier = "High"
    elif score >= 35.0:
        tier = "Moderate"
    else:
        tier = "Low (Buried)"

    return score, tier


def scan_liabilities(
    chain_type: str,
    sequence: str,
    surfaces: List[ResidueSurface],
    fv_only: bool = True,
) -> List[LiabilityHit]:
    """Scan an antibody chain sequence for chemical liabilities and annotate with 3D SASA."""
    surface_by_idx: Dict[int, ResidueSurface] = {s.seq_index: s for s in surfaces}
    hits: List[LiabilityHit] = []

    # Optionally limit scan to variable domain (Fv) where binding & developability risks concentrate
    max_idx = len(sequence)
    if fv_only:
        fv_indices = [s.seq_index for s in surfaces if s.region != "Constant"]
        if fv_indices:
            max_idx = max(fv_indices) + 1

    scan_seq = sequence[:max_idx]

    # 1. N-terminal Pyroglutamate check (position 0)
    if scan_seq and scan_seq[0] in ("Q", "E") and 0 in surface_by_idx:
        s0 = surface_by_idx[0]
        is_q = scan_seq[0] == "Q"
        delta = -17.026549 if is_q else -18.010565
        sev = "Medium" if is_q else "Low"
        score, tier = _compute_composite_risk(sev, False, max(s0.rsa, 0.35), "Pyroglutamate")
        hits.append(
            LiabilityHit(
                chain_type=chain_type,
                chain_id=s0.chain_id,
                seq_index=0,
                pdb_resseq=s0.pdb_resseq,
                pdb_icode=s0.pdb_icode,
                motif=f"N-term {scan_seq[0]}",
                name="N-Terminal Pyroglutamate Cyclization",
                category="Pyroglutamate",
                region=s0.region,
                in_cdr=False,
                sasa=s0.sasa,
                rsa=s0.rsa,
                exposure_class=s0.exposure_class,
                intrinsic_severity=sev,
                risk_score=score,
                risk_tier=tier,
                delta_mass_mono=delta,
                analytical_note=(
                    "Spontaneous cyclization of N-terminal Gln (fast, loss of NH3) or Glu (slower, loss of H2O); "
                    "removes N-terminal positive charge -> routine CQA monitored in release testing."
                ),
                hplc_shift="Acidic shift on IEX/cIEF; slightly later elution on RP-HPLC.",
                ms_method=f"Intact/Peptide LC-MS ({delta:+.4f} Da loss).",
            )
        )

    # 2. Motif rules across variable domain
    for rule in LIABILITY_RULES:
        for match in re.finditer(f"(?=({rule.pattern}))", scan_seq):
            idx = match.start()
            motif_str = match.group(1)
            if idx not in surface_by_idx:
                continue
            surf = surface_by_idx[idx]
            in_cdr = surf.region.startswith("CDR-")
            score, tier = _compute_composite_risk(
                rule.intrinsic_severity, in_cdr, surf.rsa, rule.category
            )
            hits.append(
                LiabilityHit(
                    chain_type=chain_type,
                    chain_id=surf.chain_id,
                    seq_index=idx,
                    pdb_resseq=surf.pdb_resseq,
                    pdb_icode=surf.pdb_icode,
                    motif=motif_str,
                    name=rule.name,
                    category=rule.category,
                    region=surf.region,
                    in_cdr=in_cdr,
                    sasa=surf.sasa,
                    rsa=surf.rsa,
                    exposure_class=surf.exposure_class,
                    intrinsic_severity=rule.intrinsic_severity,
                    risk_score=score,
                    risk_tier=tier,
                    delta_mass_mono=rule.delta_mass_mono,
                    analytical_note=rule.analytical_note,
                    hplc_shift=rule.hplc_shift,
                    ms_method=rule.ms_method,
                )
            )

    # 3. Unpaired Cysteine check in variable domain (standard VH/VL has exactly 2 conserved disulfides)
    cys_indices = [i for i, aa in enumerate(scan_seq) if aa == "C" and i in surface_by_idx]
    if len(cys_indices) % 2 != 0:
        for idx in cys_indices:
            surf = surface_by_idx[idx]
            # Conserved Cys are usually buried in FR1 (~22) and FR3 (~92); flag exposed or CDR Cys
            if surf.region.startswith("CDR-") or surf.rsa >= 0.15:
                score, tier = _compute_composite_risk("High", surf.region.startswith("CDR-"), surf.rsa, "Unpaired Cys")
                hits.append(
                    LiabilityHit(
                        chain_type=chain_type,
                        chain_id=surf.chain_id,
                        seq_index=idx,
                        pdb_resseq=surf.pdb_resseq,
                        pdb_icode=surf.pdb_icode,
                        motif="C",
                        name="Potential Unpaired Free Cysteine",
                        category="Unpaired Cys",
                        region=surf.region,
                        in_cdr=surf.region.startswith("CDR-"),
                        sasa=surf.sasa,
                        rsa=surf.rsa,
                        exposure_class=surf.exposure_class,
                        intrinsic_severity="High",
                        risk_score=score,
                        risk_tier=tier,
                        delta_mass_mono=+119.0041,
                        analytical_note="Odd number of Cys in variable domain risks disulfide scrambling, covalent aggregation, or cysteinylation.",
                        hplc_shift="High-molecular-weight (HMW) dimer peak on SEC-HPLC; heterogeneous peaks on non-reduced RP-HPLC.",
                        ms_method="Non-reduced intact/peptide LC-MS (+119.004 Da cysteinylation or +305.068 Da glutathionylation).",
                    )
                )

    # Deduplicate overlapping Asn deamidation / N-glycosylation? Keep both because they are distinct PTMs,
    # and sort highest risk first.
    hits.sort(key=lambda h: (-h.risk_score, h.chain_type, h.seq_index))
    return hits


def summarize_filtering_impact(hits: List[LiabilityHit]) -> Dict[str, int]:
    """Quantify how 3D structural SASA filtering reduces false-positive sequence-only liabilities."""
    total_seq_hits = len(hits)
    cdr_seq_hits = sum(1 for h in hits if h.in_cdr)
    buried_deprioritized = sum(1 for h in hits if h.risk_tier == "Low (Buried)")
    actionable_3d = sum(1 for h in hits if h.risk_tier in ("Critical", "High"))
    cdr_exposed_3d = sum(1 for h in hits if h.in_cdr and h.rsa >= 0.10)

    return {
        "total_sequence_motifs": total_seq_hits,
        "cdr_sequence_motifs": cdr_seq_hits,
        "buried_deprioritized_by_3d": buried_deprioritized,
        "actionable_critical_high": actionable_3d,
        "exposed_cdr_liabilities": cdr_exposed_3d,
    }
