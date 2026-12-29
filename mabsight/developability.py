"""Biologics developability scorecard benchmarked against clinical-stage therapeutic mAbs."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List

from .liabilities import LiabilityHit


@dataclass
class BenchmarkMetric:
    """One developability criterion compared against clinical therapeutic mAb reference ranges."""

    metric: str
    value: float
    unit: str
    green_range: str
    status: str  # "Green", "Amber", "Red"
    rationale: str


def evaluate_developability(
    biophysics: Dict[str, float],
    liabilities: List[LiabilityHit],
) -> List[BenchmarkMetric]:
    """Score key antibody developability descriptors inspired by TAP (Raybould et al., PNAS 2019)."""
    metrics: List[BenchmarkMetric] = []

    # 1. CDR-H3 Length (clinical mAb typical range: 7-17 aa)
    h3_len = int(biophysics["cdr_h3_length"])
    h3_status = "Green" if 7 <= h3_len <= 17 else ("Amber" if 5 <= h3_len <= 20 else "Red")
    metrics.append(
        BenchmarkMetric(
            metric="CDR-H3 Length",
            value=h3_len,
            unit="aa",
            green_range="7 – 17 aa",
            status=h3_status,
            rationale="Excessively long CDR-H3 loops correlate with conformational flexibility, polyreactivity, and degradation.",
        )
    )

    # 2. Exposed Hydrophobic CDR Surface Area (proxy for TAP PSH - aggregation/viscosity risk)
    hyd_sasa = float(biophysics["cdr_hydrophobic_sasa_a2"])
    hyd_status = "Green" if hyd_sasa <= 900.0 else ("Amber" if hyd_sasa <= 1250.0 else "Red")
    metrics.append(
        BenchmarkMetric(
            metric="Exposed CDR Hydrophobic Area",
            value=hyd_sasa,
            unit="Å²",
            green_range="≤ 900 Å²",
            status=hyd_status,
            rationale="Large solvent-exposed aromatic/aliphatic patches in CDRs drive self-association, aggregation, and high viscosity.",
        )
    )

    # 3. Fv Isoelectric Point (pI)
    fv_pi = float(biophysics["fv_pi"])
    pi_status = "Green" if 6.5 <= fv_pi <= 9.2 else ("Amber" if 5.8 <= fv_pi <= 9.6 else "Red")
    metrics.append(
        BenchmarkMetric(
            metric="Fv Theoretical pI",
            value=fv_pi,
            unit="pH",
            green_range="6.5 – 9.2",
            status=pi_status,
            rationale="Extreme pI affects tissue clearance (PK), viscosity in pH 5.5-6.0 formulation buffers, and IEX polishing.",
        )
    )

    # 4. Fv Net Charge at Formulation pH 5.5
    q55 = float(biophysics["fv_charge_ph55"])
    q55_status = "Green" if 1.0 <= q55 <= 12.0 else ("Amber" if -1.0 <= q55 <= 15.0 else "Red")
    metrics.append(
        BenchmarkMetric(
            metric="Fv Net Charge (pH 5.5 Buffer)",
            value=q55,
            unit="e",
            green_range="+1.0 to +12.0",
            status=q55_status,
            rationale="Moderate positive net charge in standard pH 5.5-6.0 mAb formulation buffers provides colloidal repulsion against aggregation.",
        )
    )

    # 5. VH-VL Charge Symmetry Product at pH 7.4 (SFvCSP proxy)
    csp = float(biophysics["charge_symmetry_product"])
    csp_status = "Green" if csp >= -2.0 else ("Amber" if csp >= -10.0 else "Red")
    metrics.append(
        BenchmarkMetric(
            metric="VH×VL Charge Symmetry (pH 7.4)",
            value=csp,
            unit="e²",
            green_range="≥ -2.0",
            status=csp_status,
            rationale="Strong opposite charges between VH and VL create a dipole moment linked to high viscosity at >100 mg/mL.",
        )
    )

    # 6. Critical / High Exposed CDR Chemical Liabilities
    crit_cdr = sum(1 for h in liabilities if h.in_cdr and h.risk_tier in ("Critical", "High"))
    liab_status = "Green" if crit_cdr <= 1 else ("Amber" if crit_cdr <= 3 else "Red")
    metrics.append(
        BenchmarkMetric(
            metric="Exposed Critical/High CDR Liabilities",
            value=crit_cdr,
            unit="sites",
            green_range="0 – 1 sites",
            status=liab_status,
            rationale="Solvent-exposed deamidation, isomerization, or oxidation motifs inside CDRs require CQA monitoring by LC-MS/RP-HPLC.",
        )
    )

    return metrics
