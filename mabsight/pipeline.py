"""End-to-end analysis pipeline combining 3D structure parsing, liabilities, LC-MS digestion, and developability."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional

import pandas as pd

from .catalog import CLINICAL_ANTIBODIES, ClinicalAntibodySpec
from .developability import BenchmarkMetric, evaluate_developability
from .lcms_digest import (
    DigestPeptide,
    LiabilityPeptideMapping,
    digest_sequence,
    map_liabilities_to_peptides,
)
from .liabilities import LiabilityHit, scan_liabilities, summarize_filtering_impact
from .pdb_loader import ParsedAntibody, fetch_pdb_text, parse_antibody_structure
from .structure_sasa import compute_fv_biophysics


@dataclass
class AnalysisResult:
    """Full structured output of a mAbSight run for one antibody."""

    spec: Optional[ClinicalAntibodySpec]
    antibody: ParsedAntibody
    fab_only_pdb_text: str
    biophysics: Dict[str, float]
    scorecard: List[BenchmarkMetric]
    liabilities: List[LiabilityHit]
    filtering_stats: Dict[str, int]
    peptides_by_chain: Dict[str, List[DigestPeptide]]
    lcms_mappings: List[LiabilityPeptideMapping]
    enzyme: str
    alkylate_cys: bool

    def liabilities_dataframe(self) -> pd.DataFrame:
        rows = [
            {
                "Site": h.site_label,
                "Chain": h.chain_type,
                "PDB_Chain": h.chain_id,
                "PDB_ResSeq": h.pdb_resseq,
                "Region": h.region,
                "In_CDR": h.in_cdr,
                "Category": h.category,
                "Motif_Rule": h.name,
                "SASA_A2": h.sasa,
                "RSA_Pct": round(min(h.rsa, 1.0) * 100.0, 1),
                "Exposure": h.exposure_class,
                "Risk_Score": h.risk_score,
                "Risk_Tier": h.risk_tier,
                "Delta_Mass_Da": round(h.delta_mass_mono, 4) if h.delta_mass_mono is not None else None,
                "HPLC_Behavior": h.hplc_shift,
                "LCMS_Strategy": h.ms_method,
                "Analytical_Note": h.analytical_note,
            }
            for h in self.liabilities
        ]
        return pd.DataFrame(rows)

    def lcms_dataframe(self) -> pd.DataFrame:
        rows = [
            {
                "Site": m.site_label,
                "Region": m.region,
                "Category": m.category,
                "Risk_Tier": m.risk_tier,
                "RSA_Pct": m.rsa_pct,
                "Peptide_ID": m.peptide_id,
                "Enzyme": m.enzyme,
                "Peptide_Seq": m.peptide_seq,
                "Len": m.peptide_len,
                "Site_Pos": m.site_pos_in_peptide,
                "Native_Mono_Da": m.native_mono_mass,
                "Delta_Mass_Da": m.delta_mass_mono,
                "Modified_Mono_Da": m.modified_mono_mass,
                "Native_mz_2+": m.native_mz_2,
                "Mod_mz_2+": m.modified_mz_2,
                "Delta_mz_2+": m.delta_mz_2,
                "Native_mz_3+": m.native_mz_3,
                "Mod_mz_3+": m.modified_mz_3,
                "LCMS_Window": m.lcms_suitability,
                "HPLC_Shift": m.hplc_shift,
            }
            for m in self.lcms_mappings
        ]
        return pd.DataFrame(rows)

    def digest_dataframe(self) -> pd.DataFrame:
        all_peps = self.peptides_by_chain.get("Heavy", []) + self.peptides_by_chain.get("Light", [])
        return pd.DataFrame(
            [
                {
                    "Peptide_ID": p.peptide_id,
                    "Chain": p.chain_type,
                    "Start": p.start_idx + 1,
                    "End": p.end_idx,
                    "Length": p.length,
                    "Sequence": p.sequence,
                    "Cys_Count": p.cys_count,
                    "Mono_Mass_Da": p.mono_mass,
                    "Avg_Mass_Da": p.avg_mass,
                    "mz_1+": p.mz_1,
                    "mz_2+": p.mz_2,
                    "mz_3+": p.mz_3,
                    "mz_4+": p.mz_4,
                    "GRAVY": p.gravy,
                    "LCMS_Window": p.lcms_suitability,
                }
                for p in all_peps
            ]
        )


def extract_chains_pdb_text(pdb_text: str, keep_chains: List[str]) -> str:
    """Filter raw PDB text to keep only ATOM records of the antibody Heavy and Light chains."""
    keep_set = set(keep_chains)
    lines: List[str] = []
    for line in pdb_text.splitlines():
        if line.startswith(("ATOM  ", "TER   ")):
            if len(line) > 21 and line[21] in keep_set:
                lines.append(line)
        elif line.startswith("END"):
            lines.append("END")
            break
    if not lines or not lines[-1].startswith("END"):
        lines.append("END")
    return "\n".join(lines) + "\n"


def run_antibody_analysis(
    name: str,
    pdb_id: str,
    pdb_text: str,
    heavy_chain: Optional[str] = None,
    light_chain: Optional[str] = None,
    enzyme: str = "Trypsin",
    alkylate_cys: bool = True,
    spec: Optional[ClinicalAntibodySpec] = None,
) -> AnalysisResult:
    """Execute full mAbSight 3D developability & LC-MS peptide mapping pipeline."""
    ab = parse_antibody_structure(
        name=name,
        pdb_id=pdb_id,
        pdb_text=pdb_text,
        heavy_chain_id=heavy_chain,
        light_chain_id=light_chain,
    )

    h_hits = scan_liabilities("Heavy", ab.heavy.full_sequence, ab.heavy.surfaces, fv_only=True)
    l_hits = scan_liabilities("Light", ab.light.full_sequence, ab.light.surfaces, fv_only=True)
    all_liabilities = sorted(h_hits + l_hits, key=lambda h: (-h.risk_score, h.chain_type, h.seq_index))

    filtering_stats = summarize_filtering_impact(all_liabilities)
    biophysics = compute_fv_biophysics(
        ab.heavy.fv_sequence,
        ab.light.fv_sequence,
        ab.heavy.surfaces + ab.light.surfaces,
    )
    scorecard = evaluate_developability(biophysics, all_liabilities)

    peptides_by_chain = {
        "Heavy": digest_sequence(ab.heavy.fv_sequence, "Heavy", enzyme=enzyme, alkylate_cys=alkylate_cys),
        "Light": digest_sequence(ab.light.fv_sequence, "Light", enzyme=enzyme, alkylate_cys=alkylate_cys),
    }
    lcms_mappings = map_liabilities_to_peptides(all_liabilities, peptides_by_chain)

    fab_pdb = extract_chains_pdb_text(pdb_text, [ab.heavy.chain_id, ab.light.chain_id])

    return AnalysisResult(
        spec=spec,
        antibody=ab,
        fab_only_pdb_text=fab_pdb,
        biophysics=biophysics,
        scorecard=scorecard,
        liabilities=all_liabilities,
        filtering_stats=filtering_stats,
        peptides_by_chain=peptides_by_chain,
        lcms_mappings=lcms_mappings,
        enzyme=enzyme,
        alkylate_cys=alkylate_cys,
    )


def run_panel_comparison(
    cache_dir: Path,
    enzyme: str = "Trypsin",
    alkylate_cys: bool = True,
) -> pd.DataFrame:
    """Run all 5 clinical benchmark antibodies and return a comparative developability summary table."""
    rows = []
    for key, spec in CLINICAL_ANTIBODIES.items():
        pdb_text = fetch_pdb_text(spec.pdb_id, cache_dir=cache_dir)
        res = run_antibody_analysis(
            name=spec.key,
            pdb_id=spec.pdb_id,
            pdb_text=pdb_text,
            heavy_chain=spec.heavy_chain,
            light_chain=spec.light_chain,
            enzyme=enzyme,
            alkylate_cys=alkylate_cys,
            spec=spec,
        )
        rows.append(
            {
                "Antibody": spec.inn,
                "Brand": spec.brand,
                "Target": spec.target,
                "PDB": spec.pdb_id,
                "Fv_pI": res.biophysics["fv_pi"],
                "Charge_pH5.5": res.biophysics["fv_charge_ph55"],
                "VH×VL_CSP": res.biophysics["charge_symmetry_product"],
                "CDR_H3_Len": int(res.biophysics["cdr_h3_length"]),
                "CDR_Hydrophobic_A2": res.biophysics["cdr_hydrophobic_sasa_a2"],
                "Seq_Motifs": res.filtering_stats["total_sequence_motifs"],
                "Buried_Filtered": res.filtering_stats["buried_deprioritized_by_3d"],
                "Exposed_CDR_Risks": res.filtering_stats["exposed_cdr_liabilities"],
                "Critical_High_Total": res.filtering_stats["actionable_critical_high"],
            }
        )
    return pd.DataFrame(rows)
