"""Seq2Fold: Clean, Beginner-Friendly Protein Sequence -> 3D Structure & Folding Confidence App."""

from __future__ import annotations

import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from folding import (
    PHARMA_TARGETS,
    analyze_protein_sequence,
    build_plddt_3d_html,
    clean_sequence,
    fetch_alphafold_pdb,
    parse_pdb_sequence_and_plddt,
    search_sequence_to_pdb,
)

SAMPLE_TRASTUZUMAB_VH = (
    "EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVA"
    "RIYPTNGYTRYADSVKGRFTISADTSKNTAYLQMNSLRAEDTAVYYCSR"
    "WGGDGFYAMDYWGQGTLVTVSS"
)

st.set_page_config(page_title="Seq2Fold • Sequence to 3D Structure Explorer", page_icon="🧪", layout="wide")


@st.cache_data(show_spinner="Fetching AlphaFold 3D structure...")
def cached_alphafold(uniprot_id: str):
    return fetch_alphafold_pdb(uniprot_id)


@st.cache_data(show_spinner="Searching RCSB PDB for closest 3D structure...")
def cached_seq_search(seq: str):
    return search_sequence_to_pdb(seq)


# ── Sidebar ──────────────────────────────────────────────────────────────────
with st.sidebar:
    st.title("🧪 Seq2Fold")
    st.caption("Simple Protein Sequence → 3D Structure & Folding Confidence Explorer")
    st.divider()

    mode = st.radio(
        "How do you want to get a 3D structure?",
        [
            "1. AlphaFold Drug Targets (Free API)",
            "2. Paste Any Sequence (Find Closest 3D)",
            "3. Upload Your Own Folded .pdb File",
        ],
    )
    st.divider()
    st.caption(
        "Want to fold a brand-new mutated sequence? Fold it free on "
        "[Biohub ESMFold2](https://biohub.ai/tools/fold) or [AlphaFold Server](https://alphafoldserver.com), "
        "download the `.pdb`, and upload it in Mode 3!"
    )


# ── Load Structure & Sequence Based on Mode ──────────────────────────────────
pdb_text: str | None = None
sequence: str = ""
plddts: list[float] = []
title = ""
subtitle = ""
is_alphafold_plddt = False

if mode.startswith("1."):
    choice = st.sidebar.selectbox("Choose a Human Pharma Target", list(PHARMA_TARGETS.keys()))
    custom_uid = st.sidebar.text_input("Or type any UniProt ID (optional)", value="").strip().upper()
    uid = custom_uid or PHARMA_TARGETS[choice]["uniprot"]

    try:
        pdb_text, info = cached_alphafold(uid)
        sequence, plddts = parse_pdb_sequence_and_plddt(pdb_text)
        title = f"{info['title']} (AlphaFold DB: {uid})"
        subtitle = f"Gene: **{info['gene']}** • Organism: *{info['organism']}*"
        is_alphafold_plddt = True
    except Exception as exc:
        st.error(f"Could not fetch AlphaFold structure for UniProt ID `{uid}`: {exc}")
        st.stop()

elif mode.startswith("2."):
    st.title("Paste a Protein or Antibody Sequence → Find Its 3D Structure")
    raw_seq = st.text_area("Amino Acid Sequence (1-letter code or FASTA):", value=SAMPLE_TRASTUZUMAB_VH, height=110)
    sequence = clean_sequence(raw_seq)
    if len(sequence) >= 15:
        try:
            pdb_text, pdb_id, score = cached_seq_search(sequence)
            _, plddts = parse_pdb_sequence_and_plddt(pdb_text)
            title = f"Closest Experimental 3D Match: PDB `{pdb_id}`"
            subtitle = f"RCSB Sequence Search Score: **{score:.2f}** • Analyzing properties of your pasted sequence ({len(sequence)} aa)"
            is_alphafold_plddt = False
        except Exception as exc:
            st.warning(str(exc))
    else:
        st.info("Paste at least 15 amino acids to search for a 3D structure.")
        st.stop()

else:
    st.title("Upload Any Folded `.pdb` Structure (AlphaFold / ESMFold2 / ColabFold)")
    uploaded = st.file_uploader("Drop a `.pdb` file here:", type=["pdb", "ent"])
    color_mode = st.checkbox("Color by AlphaFold/ESMFold pLDDT confidence (B-factor)", value=True)
    if uploaded is None:
        st.info("Upload a `.pdb` file to inspect its 3D fold, confidence scores, and Biopython properties.")
        st.stop()
    pdb_text = uploaded.getvalue().decode("utf-8", errors="replace")
    sequence, plddts = parse_pdb_sequence_and_plddt(pdb_text)
    title = f"Uploaded 3D Model: {uploaded.name}"
    subtitle = f"Parsed first chain ({len(sequence)} amino acids)"
    is_alphafold_plddt = color_mode


# ── Main Page Display ────────────────────────────────────────────────────────
if mode.startswith("1."):
    st.title(title)
else:
    st.subheader(title)
st.caption(subtitle)

stats = analyze_protein_sequence(sequence)
avg_plddt = round(sum(plddts) / len(plddts), 1) if plddts else 0.0

k1, k2, k3, k4 = st.columns(4)
k1.metric("Length", f"{stats['length']} aa")
k2.metric("Molecular Weight", f"{stats['mw_kda']} kDa")
k3.metric("Theoretical pI", f"{stats['pi']:.2f}")
if is_alphafold_plddt and avg_plddt > 0:
    k4.metric("Mean Folding Confidence (pLDDT)", f"{avg_plddt} / 100")
else:
    k4.metric("Net Charge (pH 7.4)", f"{stats['charge_ph74']:+.1f}")

st.divider()
left, right = st.columns([1.4, 1.0])

with left:
    st.subheader("Interactive 3D Folded Structure")
    if pdb_text:
        st.iframe(build_plddt_3d_html(pdb_text, color_by_plddt=is_alphafold_plddt, height_px=460), width="stretch", height=470)
        st.download_button("⬇️ Download .pdb File", data=pdb_text.encode("utf-8"), file_name="structure.pdb", mime="chemical/x-pdb")

with right:
    st.subheader("Simple Sequence Motifs")
    motif_df = pd.DataFrame([{"Stability Motif": k, "Count": v} for k, v in stats["motifs"].items()])
    st.dataframe(motif_df, width="stretch", hide_index=True)

    st.subheader("Hydrophobicity & Charge")
    st.write(f"- **Net Charge at pH 7.4:** `{stats['charge_ph74']:+.2f}`")
    st.write(f"- **GRAVY Hydrophobicity:** `{stats['gravy']:+.3f}` *(negative = hydrophilic/soluble, positive = hydrophobic)*")

    with st.expander("View Sequence"):
        st.code(sequence, language=None)

# AlphaFold Confidence Plot (only shown when pLDDT scores are present)
if is_alphafold_plddt and plddts:
    st.divider()
    st.subheader("Folding Confidence (pLDDT) Along the Sequence")
    st.caption("High scores (>70) mean rigid, well-folded helices/sheets. Low scores (<50) usually mean flexible or disordered loops.")
    fig = go.Figure(
        go.Scatter(x=list(range(1, len(plddts) + 1)), y=plddts, mode="lines", line=dict(color="#38bdf8", width=2))
    )
    fig.add_hline(y=70, line_dash="dash", line_color="#22c55e", annotation_text="Confident (70)")
    fig.add_hline(y=50, line_dash="dot", line_color="#f97316", annotation_text="Flexible / Low (50)")
    fig.update_layout(xaxis_title="Residue Position", yaxis_title="pLDDT Confidence (0–100)", yaxis=dict(range=[0, 105]), height=300, margin=dict(l=40, r=20, t=20, b=40))
    st.plotly_chart(fig, width="stretch")
