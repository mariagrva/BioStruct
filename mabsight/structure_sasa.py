"""3D Solvent Accessible Surface Area (SASA), RSA normalization, and Fv biophysical descriptors."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

from Bio.PDB import Structure
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils.ProtParam import ProteinAnalysis

# Theoretical maximum residue SASA (Å^2) in Gly-X-Gly tripeptides
# Reference: Tien et al. (2013) PLoS ONE 8(11): e80635
MAX_SASA_TIEN2013: Dict[str, float] = {
    "A": 129.0,
    "R": 274.0,
    "N": 195.0,
    "D": 193.0,
    "C": 167.0,
    "E": 223.0,
    "Q": 225.0,
    "G": 104.0,
    "H": 224.0,
    "I": 197.0,
    "L": 201.0,
    "K": 236.0,
    "M": 224.0,
    "F": 240.0,
    "P": 159.0,
    "S": 155.0,
    "T": 172.0,
    "W": 285.0,
    "Y": 263.0,
    "V": 174.0,
}

# Standard 3-letter to 1-letter mapping for canonical amino acids
AA3_TO_AA1: Dict[str, str] = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLU": "E",
    "GLN": "Q",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
}

HYDROPHOBIC_RESIDUES = {"W", "Y", "F", "I", "L", "V", "M"}


@dataclass
class ResidueSurface:
    """3D surface exposure and annotation for a single residue."""

    chain_type: str  # "Heavy" or "Light"
    chain_id: str
    seq_index: int  # 0-based index in extracted Fv/Fab sequence
    pdb_resseq: int
    pdb_icode: str
    aa: str
    region: str  # e.g., "FR1", "CDR-H1", "CDR-H3", "Constant"
    sasa: float  # Å^2
    rsa: float  # 0.0 to 1.0+ (clipped at 1.0 for display)
    exposure_class: str  # "Exposed", "Partially Exposed", "Buried"

    @property
    def pdb_label(self) -> str:
        icode = self.pdb_icode.strip()
        return f"{self.aa}{self.pdb_resseq}{icode}"


def classify_exposure(rsa: float) -> str:
    """Classify residue solvent exposure based on Relative Solvent Accessibility (RSA)."""
    if rsa >= 0.25:
        return "Exposed"
    if rsa >= 0.10:
        return "Partially Exposed"
    return "Buried"


def compute_structure_sasa(
    structure: Structure.Structure,
    target_chain_ids: List[str],
    probe_radius: float = 1.4,
    n_points: int = 100,
) -> Dict[Tuple[str, int, str], float]:
    """Compute per-residue SASA (Å^2) in the context of the Fv/Fab dimer.

    Computing SASA over Heavy + Light chains together (excluding antigen/waters)
    ensures buried VH/VL interface residues are accurately scored as buried,
    while antigen-facing CDR loops remain accurately scored as exposed.
    """
    model = structure[0]

    # Temporarily compute SASA on a lightweight entity containing only the selected antibody chains
    # by running ShrakeRupley on a filtered copy or directly on an isolated model.
    from copy import deepcopy

    fab_model = deepcopy(model)
    chains_to_remove = [c.id for c in fab_model.get_chains() if c.id not in target_chain_ids]
    for cid in chains_to_remove:
        fab_model.detach_child(cid)

    # Remove hetero residues (waters, ligands, glycans) so pure protein surface is measured
    for chain in fab_model.get_chains():
        het_ids = [res.id for res in chain.get_residues() if res.id[0] != " "]
        for hid in het_ids:
            chain.detach_child(hid)

    sr = ShrakeRupley(probe_radius=probe_radius, n_points=n_points)
    sr.compute(fab_model, level="R")

    sasa_map: Dict[Tuple[str, int, str], float] = {}
    for chain in fab_model.get_chains():
        for res in chain.get_residues():
            if res.id[0] == " " and res.get_resname() in AA3_TO_AA1:
                sasa_map[(chain.id, res.id[1], res.id[2])] = float(getattr(res, "sasa", 0.0))

    return sasa_map


def compute_fv_biophysics(
    vh_seq: str,
    vl_seq: str,
    residue_surfaces: List[ResidueSurface],
) -> Dict[str, float]:
    """Compute Fv developability biophysical metrics (pI, net charge at pH 5.5/7.4, hydrophobic CDR area)."""
    fv_seq = vh_seq + vl_seq
    pa_fv = ProteinAnalysis(fv_seq)
    pa_vh = ProteinAnalysis(vh_seq)
    pa_vl = ProteinAnalysis(vl_seq)

    cdr_residues = [r for r in residue_surfaces if r.region.startswith("CDR-")]
    cdr_hydrophobic_sasa = sum(
        r.sasa for r in cdr_residues if r.aa in HYDROPHOBIC_RESIDUES and r.rsa >= 0.15
    )
    cdr_total_sasa = sum(r.sasa for r in cdr_residues)

    cdr_h3_residues = [r for r in residue_surfaces if r.region == "CDR-H3"]
    cdr_h3_len = len(cdr_h3_residues)

    # Charge symmetry product (VH charge * VL charge at pH 7.4, inspired by TAP SFvCSP)
    vh_charge_74 = pa_vh.charge_at_pH(7.4)
    vl_charge_74 = pa_vl.charge_at_pH(7.4)
    charge_symmetry_product = vh_charge_74 * vl_charge_74

    return {
        "fv_mw_da": round(pa_fv.molecular_weight(), 1),
        "fv_pi": round(pa_fv.isoelectric_point(), 2),
        "fv_charge_ph55": round(pa_fv.charge_at_pH(5.5), 2),
        "fv_charge_ph74": round(pa_fv.charge_at_pH(7.4), 2),
        "vh_charge_ph74": round(vh_charge_74, 2),
        "vl_charge_ph74": round(vl_charge_74, 2),
        "charge_symmetry_product": round(charge_symmetry_product, 2),
        "cdr_hydrophobic_sasa_a2": round(cdr_hydrophobic_sasa, 1),
        "cdr_total_sasa_a2": round(cdr_total_sasa, 1),
        "cdr_hydrophobic_fraction": round(
            (cdr_hydrophobic_sasa / cdr_total_sasa) * 100.0 if cdr_total_sasa > 0 else 0.0, 1
        ),
        "cdr_h3_length": cdr_h3_len,
        "gravy": round(pa_fv.gravy(), 3),
        "extinction_coeff_reduced": pa_fv.molar_extinction_coefficient()[0],
        "extinction_coeff_oxidized": pa_fv.molar_extinction_coefficient()[1],
    }
