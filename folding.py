"""Clean helper functions for Seq2Fold: AlphaFold DB fetching, RCSB sequence search, Biopython stats, and 3D viewing."""

from __future__ import annotations

import io
import json
import re
from typing import Dict, List, Tuple

import requests
from Bio.PDB import PDBParser
from Bio.SeqUtils.ProtParam import ProteinAnalysis

# 5 famous human pharmaceutical targets available in DeepMind's free AlphaFold DB
PHARMA_TARGETS: Dict[str, Dict[str, str]] = {
    "Human Insulin (P01308)": {"uniprot": "P01308", "note": "Classic peptide hormone; diabetes biologic"},
    "GLP-1 Receptor (P43220)": {"uniprot": "P43220", "note": "Drug target of Semaglutide (Ozempic/Wegovy)"},
    "PD-1 Checkpoint (Q15116)": {"uniprot": "Q15116", "note": "Immune checkpoint target of Pembrolizumab (Keytruda)"},
    "TNF-alpha (P01375)": {"uniprot": "P01375", "note": "Inflammatory cytokine target of Adalimumab (Humira)"},
    "Human Lysozyme (P61626)": {"uniprot": "P61626", "note": "Textbook globular protein for folding & stability studies"},
}

AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLU": "E", "GLN": "Q", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


def clean_sequence(raw_seq: str) -> str:
    """Strip FASTA headers, spaces, and numbers, keeping only the 20 standard amino acids."""
    lines = [ln.strip() for ln in raw_seq.splitlines() if not ln.strip().startswith(">")]
    joined = "".join(lines).upper()
    return re.sub(r"[^ACDEFGHIKLMNPQRSTVWY]", "", joined)


def fetch_alphafold_pdb(uniprot_id: str) -> Tuple[str, Dict[str, str]]:
    """Download a predicted 3D structure (.pdb) from DeepMind's free AlphaFold Database."""
    uid = uniprot_id.strip().upper()
    meta_resp = requests.get(f"https://alphafold.ebi.ac.uk/api/prediction/{uid}", timeout=20)
    meta_resp.raise_for_status()
    entry = meta_resp.json()[0]

    pdb_url = entry["pdbUrl"]
    pdb_resp = requests.get(pdb_url, timeout=30)
    pdb_resp.raise_for_status()

    info = {
        "title": entry.get("uniprotDescription", uid),
        "uniprot_id": uid,
        "gene": entry.get("gene", "—"),
        "organism": entry.get("organismScientificName", "—"),
        "pdb_url": pdb_url,
    }
    return pdb_resp.text, info


def search_sequence_to_pdb(sequence: str) -> Tuple[str, str, float]:
    """Query RCSB PDB to find the closest experimental 3D structure for any amino acid sequence."""
    seq = clean_sequence(sequence)
    if len(seq) < 15:
        raise ValueError("Please enter at least 15 amino acids.")

    payload = {
        "query": {
            "type": "terminal",
            "service": "sequence",
            "parameters": {
                "evalue_cutoff": 0.1,
                "identity_cutoff": 0.3,
                "sequence_type": "protein",
                "value": seq,
            },
        },
        "return_type": "polymer_entity",
        "request_options": {"paginate": {"start": 0, "rows": 1}},
    }
    resp = requests.post("https://search.rcsb.org/rcsbsearch/v2/query", json=payload, timeout=20)
    if resp.status_code == 204 or not resp.text.strip():
        raise ValueError("No close experimental PDB match found. Try folding your custom sequence on Biohub Fold or AlphaFold Server and uploading the .pdb!")
    resp.raise_for_status()

    hits = resp.json().get("result_set", [])
    if not hits:
        raise ValueError("No close PDB structure found for this sequence.")

    top_hit = hits[0]
    pdb_id = top_hit["identifier"].split("_")[0].upper()
    score = float(top_hit.get("score", 0.0))

    pdb_resp = requests.get(f"https://files.rcsb.org/download/{pdb_id}.pdb", timeout=30)
    pdb_resp.raise_for_status()
    return pdb_resp.text, pdb_id, score


def parse_pdb_sequence_and_plddt(pdb_text: str) -> Tuple[str, List[float]]:
    """Extract the first chain's 1-letter sequence and per-residue B-factor (AlphaFold/ESMFold pLDDT)."""
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("model", io.StringIO(pdb_text))
    first_chain = next(structure[0].get_chains())

    seq_chars: List[str] = []
    plddts: List[float] = []
    for res in first_chain.get_residues():
        if res.id[0] != " ":
            continue
        aa = AA3_TO_1.get(res.get_resname().strip())
        if aa is None:
            continue
        seq_chars.append(aa)
        # AlphaFold & ESMFold store per-residue pLDDT confidence (0-100) in the CA atom B-factor
        bf = float(res["CA"].get_bfactor()) if "CA" in res else 0.0
        plddts.append(round(bf, 1))

    return "".join(seq_chars), plddts


def analyze_protein_sequence(sequence: str) -> Dict[str, object]:
    """Compute beginner-friendly Biopython protein properties and simple stability motifs."""
    seq = clean_sequence(sequence)
    if not seq:
        raise ValueError("Empty protein sequence.")

    pa = ProteinAnalysis(seq)
    motifs = {
        "Deamidation (NG / NS)": len(re.findall(r"N[GS]", seq)),
        "Isomerization (DG / DS)": len(re.findall(r"D[GS]", seq)),
        "Oxidation (Met / Trp)": seq.count("M") + seq.count("W"),
        "N-Glycosylation (N-X-S/T)": len(re.findall(r"N[^P][ST]", seq)),
    }
    return {
        "length": len(seq),
        "mw_kda": round(pa.molecular_weight() / 1000.0, 2),
        "pi": round(pa.isoelectric_point(), 2),
        "charge_ph74": round(pa.charge_at_pH(7.4), 2),
        "gravy": round(pa.gravy(), 3),
        "aa_counts": pa.count_amino_acids(),
        "motifs": motifs,
    }


def build_plddt_3d_html(pdb_text: str, color_by_plddt: bool = True, height_px: int = 460) -> str:
    """Render a 3D protein structure in 3Dmol.js colored by official AlphaFold pLDDT confidence or spectrum."""
    pdb_json = json.dumps(pdb_text)

    if color_by_plddt:
        style_js = """
        viewer.setStyle({}, {
          cartoon: {
            colorfunc: function(atom) {
              if (atom.b >= 90) return '#0053d6';
              if (atom.b >= 70) return '#65cbf3';
              if (atom.b >= 50) return '#ffdb13';
              return '#ff7d45';
            }
          }
        });
        """
        legend_html = """
        <span><span class="dot" style="background:#0053d6;"></span>Very High (&ge;90)</span>
        <span><span class="dot" style="background:#65cbf3;"></span>Confident (70–90)</span>
        <span><span class="dot" style="background:#ffdb13;"></span>Low (50–70)</span>
        <span><span class="dot" style="background:#ff7d45;"></span>Very Low / Flexible (&lt;50)</span>
        """
    else:
        style_js = "viewer.setStyle({}, {cartoon: {color: 'spectrum'}});"
        legend_html = "<span>Rainbow N-terminus (blue) &rarr; C-terminus (red)</span>"

    return f"""
    <!DOCTYPE html>
    <html>
    <head>
      <meta charset="utf-8" />
      <script src="https://3Dmol.org/build/3Dmol-min.js"></script>
      <style>
        body {{ margin: 0; background: #0f172a; font-family: -apple-system, sans-serif; }}
        #wrap {{ position: relative; width: 100%; height: {height_px}px; }}
        #viewer {{ width: 100%; height: 100%; }}
        .legend {{
          position: absolute; bottom: 10px; left: 10px; z-index: 10;
          background: rgba(15, 23, 42, 0.85); color: #f8fafc;
          padding: 7px 12px; border-radius: 8px; font-size: 12px; display: flex; gap: 12px; flex-wrap: wrap;
        }}
        .dot {{ display: inline-block; width: 10px; height: 10px; border-radius: 50%; margin-right: 5px; vertical-align: middle; }}
      </style>
    </head>
    <body>
      <div id="wrap">
        <div id="viewer"></div>
        <div class="legend">{legend_html}</div>
      </div>
      <script>
        const viewer = $3Dmol.createViewer(document.getElementById('viewer'), {{ backgroundColor: '#0f172a' }});
        viewer.addModel({pdb_json}, 'pdb');
        {style_js}
        viewer.zoomTo();
        viewer.render();
      </script>
    </body>
    </html>
    """
