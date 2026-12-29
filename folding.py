"""Clean helper functions for Seq2Fold: AlphaFold DB, RCSB search, R&D biophysics, UV280, and 3D viewer."""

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
        raise ValueError(
            "No close experimental PDB match found. Fold your custom sequence on Biohub Fold or AlphaFold Server and upload the .pdb!"
        )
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
        bf = float(res["CA"].get_bfactor()) if "CA" in res else 0.0
        plddts.append(round(bf, 1))

    return "".join(seq_chars), plddts


def compute_charge_curve(sequence: str) -> Tuple[List[float], List[float]]:
    """Calculate net protein charge across pH 3.0 to 11.0 (step 0.5) for formulation & IEX chromatography."""
    pa = ProteinAnalysis(clean_sequence(sequence))
    phs = [round(3.0 + 0.5 * i, 1) for i in range(17)]
    charges = [round(pa.charge_at_pH(ph), 2) for ph in phs]
    return phs, charges


def analyze_protein_sequence(sequence: str) -> Dict[str, object]:
    """Compute Pharma R&D Biopython properties: MW, pI, formulation charge, UV280 extinction, and motifs."""
    seq = clean_sequence(sequence)
    if not seq:
        raise ValueError("Empty protein sequence.")

    pa = ProteinAnalysis(seq)
    mw_da = pa.molecular_weight()
    pi = pa.isoelectric_point()
    q_55 = pa.charge_at_pH(5.5)
    q_74 = pa.charge_at_pH(7.4)
    eps_red, eps_ox = pa.molar_extinction_coefficient()  # M^-1 cm^-1 at 280 nm
    # Abs 0.1% (= 1 mg/mL in 1 cm pathlength) = eps / MW
    abs_1mg_red = round(eps_red / mw_da, 3) if mw_da > 0 else 0.0
    abs_1mg_ox = round(eps_ox / mw_da, 3) if mw_da > 0 else 0.0

    helix, turn, sheet = pa.secondary_structure_fraction()
    cys_count = seq.count("C")

    # Formulation buffer guidance (typical biologic buffer pH 5.5 - 6.5)
    if 5.2 <= pi <= 6.8:
        formulation_note = (
            f"pI ({pi:.2f}) sits inside the typical pH 5.5–6.5 biologic formulation window — "
            "higher risk of low solubility or self-association; consider shifting buffer pH ≥1.0 unit away from pI."
        )
        formulation_status = "caution"
    else:
        formulation_note = (
            f"pI ({pi:.2f}) is well separated from the pH 5.5–6.5 formulation window "
            f"(net charge at pH 5.5 is {q_55:+.1f}), supporting colloidal repulsion."
        )
        formulation_status = "good"

    # Ion-exchange chromatography resin guidance at physiological pH 7.4
    if q_74 > 1.0:
        iex_note = f"Positively charged at pH 7.4 ({q_74:+.1f}) → binds **Cation-Exchange (CEX)** resin."
    elif q_74 < -1.0:
        iex_note = f"Negatively charged at pH 7.4 ({q_74:+.1f}) → binds **Anion-Exchange (AEX)** resin."
    else:
        iex_note = f"Near-neutral at pH 7.4 ({q_74:+.1f}) → shift buffer pH by ±1.5 units for strong IEX binding."

    motifs = {
        "Deamidation (NG / NS)": len(re.findall(r"N[GS]", seq)),
        "Isomerization (DG / DS)": len(re.findall(r"D[GS]", seq)),
        "Oxidation (Met / Trp)": seq.count("M") + seq.count("W"),
        "N-Glycosylation (N-X-S/T)": len(re.findall(r"N[^P][ST]", seq)),
    }
    return {
        "length": len(seq),
        "mw_da": round(mw_da, 1),
        "mw_kda": round(mw_da / 1000.0, 2),
        "pi": round(pi, 2),
        "charge_ph55": round(q_55, 2),
        "charge_ph74": round(q_74, 2),
        "gravy": round(pa.gravy(), 3),
        "eps_reduced": eps_red,
        "eps_oxidized": eps_ox,
        "abs_1mg_reduced": abs_1mg_red,
        "abs_1mg_oxidized": abs_1mg_ox,
        "helix_pct": round(helix * 100.0, 1),
        "sheet_pct": round(sheet * 100.0, 1),
        "turn_pct": round(turn * 100.0, 1),
        "cys_count": cys_count,
        "formulation_note": formulation_note,
        "formulation_status": formulation_status,
        "iex_note": iex_note,
        "aa_counts": pa.count_amino_acids(),
        "motifs": motifs,
    }


def summarize_plddt_domains(plddts: List[float]) -> Dict[str, float]:
    """Summarize percentage of residues in confident folded domains vs flexible/disordered regions."""
    n = len(plddts)
    if n == 0:
        return {"mean": 0.0, "confident_pct": 0.0, "flexible_pct": 0.0}
    confident = sum(1 for x in plddts if x >= 70.0)
    flexible = sum(1 for x in plddts if x < 50.0)
    return {
        "mean": round(sum(plddts) / n, 1),
        "confident_pct": round((confident / n) * 100.0, 1),
        "flexible_pct": round((flexible / n) * 100.0, 1),
    }


def build_plddt_3d_html(pdb_text: str, color_by_plddt: bool = True, height_px: int = 470) -> str:
    """Render a 3D protein structure in 3Dmol.js with bottom-right Zoom & Rotate buttons."""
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
        <span><span class="dot" style="background:#0053d6;"></span>&ge;90</span>
        <span><span class="dot" style="background:#65cbf3;"></span>70–90</span>
        <span><span class="dot" style="background:#ffdb13;"></span>50–70</span>
        <span><span class="dot" style="background:#ff7d45;"></span>&lt;50</span>
        """
    else:
        style_js = "viewer.setStyle({}, {cartoon: {color: 'spectrum'}});"
        legend_html = "<span>N-term (blue) &rarr; C-term (red)</span>"

    return f"""
    <!DOCTYPE html>
    <html>
    <head>
      <meta charset="utf-8" />
      <script src="https://3Dmol.org/build/3Dmol-min.js"></script>
      <style>
        body {{ margin: 0; background: #0f172a; font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif; }}
        #wrap {{ position: relative; width: 100%; height: {height_px}px; border-radius: 10px; overflow: hidden; }}
        #viewer {{ width: 100%; height: 100%; }}
        .legend {{
          position: absolute; bottom: 12px; left: 12px; z-index: 20;
          background: rgba(15, 23, 42, 0.86); color: #f8fafc;
          padding: 7px 11px; border-radius: 8px; font-size: 11.5px;
          border: 1px solid rgba(148, 163, 184, 0.25);
          display: flex; gap: 10px; align-items: center;
        }}
        .dot {{ display: inline-block; width: 9px; height: 9px; border-radius: 50%; margin-right: 4px; vertical-align: middle; }}
        .controls {{
          position: absolute; bottom: 12px; right: 12px; z-index: 20;
          display: flex; gap: 6px; align-items: center;
          background: rgba(15, 23, 42, 0.88);
          padding: 6px 8px; border-radius: 10px;
          border: 1px solid rgba(148, 163, 184, 0.30);
          backdrop-filter: blur(6px);
        }}
        .ctrl-btn {{
          background: rgba(30, 41, 59, 0.95); color: #f8fafc;
          border: 1px solid rgba(148, 163, 184, 0.35);
          border-radius: 7px; padding: 5px 10px;
          font-size: 12.5px; font-weight: 600; cursor: pointer;
          transition: background 0.15s, border-color 0.15s;
          user-select: none;
        }}
        .ctrl-btn:hover {{ background: #0d9488; border-color: #14b8a6; }}
        .ctrl-btn.active {{ background: #0d9488; border-color: #2dd4bf; color: #ffffff; }}
      </style>
    </head>
    <body>
      <div id="wrap">
        <div id="viewer"></div>
        <div class="legend">{legend_html}</div>
        <div class="controls">
          <button class="ctrl-btn" id="btn-zoom-in" title="Zoom In">＋</button>
          <button class="ctrl-btn" id="btn-zoom-out" title="Zoom Out">－</button>
          <button class="ctrl-btn" id="btn-step" title="Rotate 45°">↻ 45°</button>
          <button class="ctrl-btn" id="btn-spin" title="Toggle Auto-Rotate">⟳ Spin</button>
          <button class="ctrl-btn" id="btn-reset" title="Reset View">Reset</button>
        </div>
      </div>
      <script>
        const viewer = $3Dmol.createViewer(document.getElementById('viewer'), {{ backgroundColor: '#0f172a' }});
        viewer.addModel({pdb_json}, 'pdb');
        {style_js}
        viewer.zoomTo();
        viewer.render();

        let spinning = false;
        const spinBtn = document.getElementById('btn-spin');

        document.getElementById('btn-zoom-in').addEventListener('click', () => {{
          viewer.zoom(1.25, 220);
        }});
        document.getElementById('btn-zoom-out').addEventListener('click', () => {{
          viewer.zoom(0.80, 220);
        }});
        document.getElementById('btn-step').addEventListener('click', () => {{
          viewer.rotate(45, 'y', 220);
        }});
        spinBtn.addEventListener('click', () => {{
          spinning = !spinning;
          viewer.spin(spinning ? 'y' : false, 1);
          spinBtn.classList.toggle('active', spinning);
          spinBtn.textContent = spinning ? '⏸ Stop' : '⟳ Spin';
        }});
        document.getElementById('btn-reset').addEventListener('click', () => {{
          spinning = false;
          viewer.spin(false);
          spinBtn.classList.remove('active');
          spinBtn.textContent = '⟳ Spin';
          viewer.zoomTo(250);
        }});
      </script>
    </body>
    </html>
    """
