"""RCSB PDB fetching, antibody chain parsing, and IMGT/Kabat-anchored CDR loop annotation."""

from __future__ import annotations

import io
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import requests
from Bio.PDB import PDBParser, Structure

from .structure_sasa import (
    AA3_TO_AA1,
    MAX_SASA_TIEN2013,
    ResidueSurface,
    classify_exposure,
    compute_structure_sasa,
)

RCSB_PDB_URL = "https://files.rcsb.org/download/{pdb_id}.pdb"


@dataclass
class AntibodyChainData:
    """Parsed sequence, PDB residue mapping, and CDR annotations for one antibody chain."""

    chain_type: str  # "Heavy" or "Light"
    chain_id: str
    full_sequence: str
    fv_sequence: str
    cdr_sequences: Dict[str, str]
    surfaces: List[ResidueSurface]


@dataclass
class ParsedAntibody:
    """Complete structural & sequence representation of a therapeutic antibody Fab/Fv."""

    name: str
    pdb_id: str
    heavy: AntibodyChainData
    light: AntibodyChainData
    pdb_text: str


def fetch_pdb_text(pdb_id: str, cache_dir: Optional[Path] = None) -> str:
    """Download a PDB file from RCSB PDB (with local disk caching)."""
    pdb_code = pdb_id.strip().upper()
    if cache_dir is not None:
        cache_dir.mkdir(parents=True, exist_ok=True)
        cached_path = cache_dir / f"{pdb_code}.pdb"
        if cached_path.exists() and cached_path.stat().st_size > 1000:
            return cached_path.read_text(encoding="utf-8", errors="replace")

    url = RCSB_PDB_URL.format(pdb_id=pdb_code)
    resp = requests.get(url, timeout=30)
    resp.raise_for_status()
    text = resp.text

    if cache_dir is not None:
        (cache_dir / f"{pdb_code}.pdb").write_text(text, encoding="utf-8")
    return text


def _extract_chain_residues(
    structure: Structure.Structure,
    chain_id: str,
) -> Tuple[str, List[Tuple[int, str, str]]]:
    """Return (1-letter sequence, [(pdb_resseq, pdb_icode, aa1), ...]) for a PDB chain."""
    model = structure[0]
    if chain_id not in model:
        available = [c.id for c in model.get_chains()]
        raise ValueError(f"Chain '{chain_id}' not found in PDB. Available chains: {available}")

    chain = model[chain_id]
    residues_meta: List[Tuple[int, str, str]] = []
    seq_chars: List[str] = []

    for res in chain.get_residues():
        if res.id[0] != " ":
            continue
        resname = res.get_resname().strip()
        aa = AA3_TO_AA1.get(resname)
        if aa is None:
            continue
        residues_meta.append((int(res.id[1]), str(res.id[2]), aa))
        seq_chars.append(aa)

    return "".join(seq_chars), residues_meta


def annotate_heavy_regions(seq: str) -> Tuple[List[str], Dict[str, str], int]:
    """Annotate VH framework/CDR loops using conserved IgG structural anchors (AbM/Kabat hybrid).

    Returns (region_per_residue, cdr_sequences_dict, fv_end_exclusive).
    """
    n = len(seq)
    regions = ["Constant"] * n
    cdrs: Dict[str, str] = {"CDR-H1": "", "CDR-H2": "", "CDR-H3": ""}

    # 1. Conserved FR1 Cys22 (typically idx 18-26) and FR2 Trp36 (WVRQ / WIRQ / WVKQ)
    cys1_match = re.search(r"C", seq[16:30])
    cys1 = (16 + cys1_match.start()) if cys1_match else 21

    trp36_match = re.search(r"W[VILMF][RKQ][QKH]", seq[cys1 + 8 : cys1 + 22])
    if trp36_match:
        trp36 = cys1 + 8 + trp36_match.start()
    else:
        w_fallback = re.search(r"W", seq[cys1 + 10 : cys1 + 20])
        trp36 = (cys1 + 10 + w_fallback.start()) if w_fallback else min(cys1 + 14, n - 1)

    # AbM/Chothia+Kabat unified CDR-H1: cys1+4 .. trp36
    h1_start = min(cys1 + 4, trp36)
    h1_end = trp36

    # 2. Conserved FR2 Trp47 (LEWIG / LEWVA / LEWMG) -> CDR-H2 starts at Trp47 + 3 (H50)
    trp47_match = re.search(r"[LI]EW[ILVM]", seq[trp36 + 6 : trp36 + 18])
    if trp47_match:
        trp47 = trp36 + 6 + trp47_match.start() + 2
    else:
        trp47 = min(trp36 + 11, n - 1)

    h2_start = min(trp47 + 3, n)
    # Conserved FR3 start motif (RFTIS / RVTIS / KATL / KFTIS / RLTIS) ~15-20 aa after H50
    fr3_match = re.search(r"[RK][FLIVM][TAISV][ILVM][STN]", seq[h2_start + 13 : h2_start + 24])
    if fr3_match:
        h2_end = h2_start + 13 + fr3_match.start()
    else:
        h2_end = min(h2_start + 17, n)

    # 3. Conserved FR3 Cys92 (YYC / YFC / YHC) and FR4 WGxG
    cys2_match = re.search(r"[YFHW][YF]C", seq[h2_end + 18 : min(h2_end + 42, n)])
    if cys2_match:
        cys2 = h2_end + 18 + cys2_match.start() + 2
    else:
        c_fb = re.search(r"C", seq[h2_end + 20 : min(h2_end + 40, n)])
        cys2 = (h2_end + 20 + c_fb.start()) if c_fb else min(h2_end + 30, n - 1)

    wgxg_match = re.search(r"WG[A-Z]G", seq[cys2 + 4 : min(cys2 + 35, n)])
    if wgxg_match:
        wgxg = cys2 + 4 + wgxg_match.start()
    else:
        wgxg = min(cys2 + 15, n)

    # CDR-H3 starts at Cys92 + 3 (after conserved CAR/CSR/CAK) up to WGxG
    h3_start = min(cys2 + 3, wgxg)
    h3_end = wgxg
    fv_end = min(wgxg + 11, n)

    for i in range(0, h1_start):
        regions[i] = "FR1"
    for i in range(h1_start, h1_end):
        regions[i] = "CDR-H1"
    for i in range(h1_end, h2_start):
        regions[i] = "FR2"
    for i in range(h2_start, h2_end):
        regions[i] = "CDR-H2"
    for i in range(h2_end, h3_start):
        regions[i] = "FR3"
    for i in range(h3_start, h3_end):
        regions[i] = "CDR-H3"
    for i in range(h3_end, fv_end):
        regions[i] = "FR4"

    cdrs["CDR-H1"] = seq[h1_start:h1_end]
    cdrs["CDR-H2"] = seq[h2_start:h2_end]
    cdrs["CDR-H3"] = seq[h3_start:h3_end]
    return regions, cdrs, fv_end


def annotate_light_regions(seq: str) -> Tuple[List[str], Dict[str, str], int]:
    """Annotate VL framework/CDR loops using conserved kappa/lambda structural anchors (Kabat)."""
    n = len(seq)
    regions = ["Constant"] * n
    cdrs: Dict[str, str] = {"CDR-L1": "", "CDR-L2": "", "CDR-L3": ""}

    # 1. Conserved FR1 Cys23 (typically idx 18-26) and FR2 Trp35 (WYQQ / WFQQ / WLQQ)
    cys1_match = re.search(r"C", seq[17:29])
    cys1 = (17 + cys1_match.start()) if cys1_match else 22

    trp35_match = re.search(r"W[YFHL][QLR][QK]", seq[cys1 + 9 : cys1 + 22])
    if trp35_match:
        trp35 = cys1 + 9 + trp35_match.start()
    else:
        w_fb = re.search(r"W", seq[cys1 + 9 : cys1 + 22])
        trp35 = (cys1 + 9 + w_fb.start()) if w_fb else min(cys1 + 12, n - 1)

    l1_start = min(cys1 + 1, trp35)
    l1_end = trp35

    # 2. Kabat CDR-L2 is strictly 15 residues after Trp35 and 7 residues long (L50-L56)
    l2_start = min(trp35 + 15, n)
    l2_end = min(l2_start + 7, n)

    # 3. Conserved FR3 Cys88 (YYC / YFC) and FR4 FGxG
    cys2_match = re.search(r"[YF][YF]C", seq[l2_end + 24 : min(l2_end + 42, n)])
    if cys2_match:
        cys2 = l2_end + 24 + cys2_match.start() + 2
    else:
        c_fb = re.search(r"C", seq[l2_end + 25 : min(l2_end + 40, n)])
        cys2 = (l2_end + 25 + c_fb.start()) if c_fb else min(l2_end + 32, n - 1)

    fgxg_match = re.search(r"FG[A-Z]G", seq[cys2 + 5 : min(cys2 + 22, n)])
    if fgxg_match:
        fgxg = cys2 + 5 + fgxg_match.start()
    else:
        fgxg = min(cys2 + 10, n)

    l3_start = min(cys2 + 1, fgxg)
    l3_end = fgxg
    fv_end = min(fgxg + 10, n)

    for i in range(0, l1_start):
        regions[i] = "FR1"
    for i in range(l1_start, l1_end):
        regions[i] = "CDR-L1"
    for i in range(l1_end, l2_start):
        regions[i] = "FR2"
    for i in range(l2_start, l2_end):
        regions[i] = "CDR-L2"
    for i in range(l2_end, l3_start):
        regions[i] = "FR3"
    for i in range(l3_start, l3_end):
        regions[i] = "CDR-L3"
    for i in range(l3_end, fv_end):
        regions[i] = "FR4"

    cdrs["CDR-L1"] = seq[l1_start:l1_end]
    cdrs["CDR-L2"] = seq[l2_start:l2_end]
    cdrs["CDR-L3"] = seq[l3_start:l3_end]
    return regions, cdrs, fv_end


def detect_antibody_chains(structure: Structure.Structure) -> Tuple[str, str]:
    """Heuristically auto-detect (heavy_chain_id, light_chain_id) from a custom PDB structure."""
    model = structure[0]
    heavy_candidates: List[Tuple[int, str]] = []
    light_candidates: List[Tuple[int, str]] = []

    for chain in model.get_chains():
        seq, _ = _extract_chain_residues(structure, chain.id)
        if len(seq) < 95:
            continue
        has_wgxg = bool(re.search(r"WG[A-Z]G", seq[:150]))
        has_fgxg = bool(re.search(r"FG[A-Z]G", seq[:140]))
        if has_wgxg:
            heavy_candidates.append((len(seq), chain.id))
        elif has_fgxg:
            light_candidates.append((len(seq), chain.id))

    if not heavy_candidates or not light_candidates:
        available = [c.id for c in model.get_chains()]
        raise ValueError(
            f"Could not auto-detect both VH (WGxG) and VL (FGxG) chains. Available chains: {available}"
        )

    # Prefer chains labeled H/L if present, otherwise first detected
    heavy_ids = [cid for _, cid in heavy_candidates]
    light_ids = [cid for _, cid in light_candidates]
    h_id = "H" if "H" in heavy_ids else heavy_ids[0]
    l_id = "L" if "L" in light_ids else light_ids[0]
    return h_id, l_id


def parse_antibody_structure(
    name: str,
    pdb_id: str,
    pdb_text: str,
    heavy_chain_id: Optional[str] = None,
    light_chain_id: Optional[str] = None,
) -> ParsedAntibody:
    """Parse PDB text, compute 3D SASA across the Fab/Fv dimer, and annotate all CDRs."""
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure(pdb_id, io.StringIO(pdb_text))

    if not heavy_chain_id or not light_chain_id:
        auto_h, auto_l = detect_antibody_chains(structure)
        heavy_chain_id = heavy_chain_id or auto_h
        light_chain_id = light_chain_id or auto_l

    h_seq, h_meta = _extract_chain_residues(structure, heavy_chain_id)
    l_seq, l_meta = _extract_chain_residues(structure, light_chain_id)

    h_regions, h_cdrs, h_fv_end = annotate_heavy_regions(h_seq)
    l_regions, l_cdrs, l_fv_end = annotate_light_regions(l_seq)

    sasa_map = compute_structure_sasa(structure, [heavy_chain_id, light_chain_id])

    def _build_surfaces(
        chain_type: str,
        chain_id: str,
        meta: List[Tuple[int, str, str]],
        regions: List[str],
    ) -> List[ResidueSurface]:
        out: List[ResidueSurface] = []
        for idx, (resseq, icode, aa) in enumerate(meta):
            sasa_val = sasa_map.get((chain_id, resseq, icode), 0.0)
            max_sasa = MAX_SASA_TIEN2013.get(aa, 180.0)
            rsa_val = min(sasa_val / max_sasa, 1.25)
            out.append(
                ResidueSurface(
                    chain_type=chain_type,
                    chain_id=chain_id,
                    seq_index=idx,
                    pdb_resseq=resseq,
                    pdb_icode=icode,
                    aa=aa,
                    region=regions[idx],
                    sasa=round(sasa_val, 2),
                    rsa=round(rsa_val, 3),
                    exposure_class=classify_exposure(rsa_val),
                )
            )
        return out

    heavy_data = AntibodyChainData(
        chain_type="Heavy",
        chain_id=heavy_chain_id,
        full_sequence=h_seq,
        fv_sequence=h_seq[:h_fv_end],
        cdr_sequences=h_cdrs,
        surfaces=_build_surfaces("Heavy", heavy_chain_id, h_meta, h_regions),
    )
    light_data = AntibodyChainData(
        chain_type="Light",
        chain_id=light_chain_id,
        full_sequence=l_seq,
        fv_sequence=l_seq[:l_fv_end],
        cdr_sequences=l_cdrs,
        surfaces=_build_surfaces("Light", light_chain_id, l_meta, l_regions),
    )

    return ParsedAntibody(
        name=name,
        pdb_id=pdb_id.upper(),
        heavy=heavy_data,
        light=light_data,
        pdb_text=pdb_text,
    )
