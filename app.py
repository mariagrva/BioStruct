"""Seq2Fold: Clean Biotech Edition — Protein Sequence to 3D Structure & R&D Lab Characterization."""

from __future__ import annotations

import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from folding import (
    PHARMA_TARGETS,
    analyze_protein_sequence,
    build_plddt_3d_html,
    clean_sequence,
    compute_charge_curve,
    fetch_alphafold_pdb,
    parse_pdb_sequence_and_plddt,
    search_sequence_to_pdb,
    summarize_plddt_domains,
)

SAMPLE_TRASTUZUMAB_VH = (
    "EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVA"
    "RIYPTNGYTRYADSVKGRFTISADTSKNTAYLQMNSLRAEDTAVYYCSR"
    "WGGDGFYAMDYWGQGTLVTVSS"
)

st.set_page_config(page_title="Seq2Fold • Sequence to 3D & R&D Lab Explorer", page_icon="🧪", layout="wide")

# ── Cohesive Biotech Portfolio Theme CSS ─────────────────────────────────────
st.markdown(
    """
    <style>
      .block-container { padding-top: 1.6rem; padding-bottom: 2.5rem; max-width: 1220px; }
      .suite-pill {
        display: inline-block; background: #CCFBF1; color: #0F766E;
        font-size: 11px; font-weight: 700; letter-spacing: 0.06em;
        padding: 4px 10px; border-radius: 999px; margin-bottom: 8px;
      }
      .purpose-box {
        background: #F0FDFA; border-left: 4px solid #0D9488;
        padding: 14px 18px; border-radius: 0 10px 10px 0;
        margin: 10px 0 18px 0; color: #134E4A; font-size: 14.5px; line-height: 1.5;
      }
      .purpose-box strong { color: #0F172A; }
      .lab-card {
        background: #F8FAFC; border: 1px solid #E2E8F0; border-radius: 10px;
        padding: 14px 16px; margin-bottom: 12px; font-size: 14px; color: #334155; line-height: 1.5;
      }
      [data-testid="stMetric"] {
        background: #F8FAFC; border: 1px solid #E2E8F0;
        padding: 14px 16px; border-radius: 12px;
      }
      [data-testid="stMetricLabel"] { font-size: 13px; color: #475569; }
      [data-testid="stMetricValue"] { font-size: 25px; color: #0F172A; }
      .section-tag {
        font-size: 12px; font-weight: 700; text-transform: uppercase;
        letter-spacing: 0.06em; color: #0D9488; margin-bottom: 2px;
      }
      .footer-bar {
        margin-top: 2.2rem; padding-top: 1rem; border-top: 1px solid #E2E8F0;
        font-size: 13px; color: #64748B; display: flex; justify-content: space-between; flex-wrap: wrap; gap: 8px;
      }
      .footer-bar a { color: #0D9488; text-decoration: none; font-weight: 600; }
    </style>
    """,
    unsafe_allow_html=True,
)


@st.cache_data(show_spinner="Fetching AlphaFold 3D structure...")
def cached_alphafold(uniprot_id: str):
    return fetch_alphafold_pdb(uniprot_id)


@st.cache_data(show_spinner="Searching RCSB PDB for closest 3D structure...")
def cached_seq_search(seq: str):
    return search_sequence_to_pdb(seq)


if "selected_target" not in st.session_state:
    st.session_state.selected_target = "GLP-1 Receptor (P43220)"


# ── Sidebar ──────────────────────────────────────────────────────────────────
with st.sidebar:
    st.markdown("### 🧪 Seq2Fold")
    st.caption("Protein 3D Folding, Formulation Buffer & UV280 Lab Calculator")
    st.divider()

    mode = st.radio(
        "Structure Source",
        [
            "1. AlphaFold Drug Targets (Free API)",
            "2. Paste Any Sequence (Find Closest 3D)",
            "3. Upload Your Own Folded .pdb File",
        ],
    )
    custom_uid = ""
    if mode.startswith("1."):
        keys = list(PHARMA_TARGETS.keys())
        idx = keys.index(st.session_state.selected_target) if st.session_state.selected_target in keys else 0
        choice = st.selectbox("Choose Human Pharma Target", keys, index=idx)
        st.session_state.selected_target = choice
        custom_uid = st.text_input("Or enter any UniProt ID (optional)", value="").strip().upper()

    st.divider()
    st.caption(
        "Fold a brand-new mutated sequence free on "
        "[Biohub ESMFold2](https://biohub.ai/tools/fold) or [AlphaFold Server](https://alphafoldserver.com), "
        "then upload the `.pdb` in Mode 3."
    )
    st.caption("Part of the **Biologics R&D Python Portfolio** by Maria Grigorova (MPharm).")


# ── Hero & Industry Purpose Banner ───────────────────────────────────────────
st.markdown('<span class="suite-pill">PROTEIN STRUCTURE, FORMULATION &amp; ANALYTICAL R&amp;D • APP 2 OF 3</span>', unsafe_allow_html=True)
st.markdown(
    """
    <div class="purpose-box">
      <strong>Why a pharmacist in Pharma R&amp;D uses this:</strong> Before expressing, purifying, or formulating a protein biologic,
      teams inspect its <strong>3D fold &amp; AlphaFold confidence (pLDDT)</strong> to separate rigid domains from flexible degradation-prone loops—and
      calculate <strong>formulation buffer pH vs. pI</strong>, <strong>ion-exchange (IEX) chromatography charge</strong>, and
      <strong>UV280 extinction coefficients</strong> used daily on NanoDrop and HPLC-UV instruments.
    </div>
    """,
    unsafe_allow_html=True,
)

# 1-Click Quick Target Buttons in Mode 1
if mode.startswith("1."):
    b1, b2, b3, _ = st.columns([1.3, 1.3, 1.3, 1.8])
    if b1.button("Try: GLP-1R (Ozempic Target)", width="stretch"):
        st.session_state.selected_target = "GLP-1 Receptor (P43220)"
        st.rerun()
    if b2.button("Try: PD-1 (Keytruda Target)", width="stretch"):
        st.session_state.selected_target = "PD-1 Checkpoint (Q15116)"
        st.rerun()
    if b3.button("Try: Human Insulin", width="stretch"):
        st.session_state.selected_target = "Human Insulin (P01308)"
        st.rerun()


# ── Load Structure & Sequence Based on Mode ──────────────────────────────────
pdb_text: str | None = None
sequence: str = ""
plddts: list[float] = []
title = ""
subtitle = ""
is_alphafold_plddt = False

if mode.startswith("1."):
    uid = custom_uid or PHARMA_TARGETS[st.session_state.selected_target]["uniprot"]
    try:
        pdb_text, info = cached_alphafold(uid)
        sequence, plddts = parse_pdb_sequence_and_plddt(pdb_text)
        title = f"{info['title']} — AlphaFold `{uid}`"
        note = "" if custom_uid else f" • {PHARMA_TARGETS[st.session_state.selected_target]['note']}"
        subtitle = f"**Gene:** {info['gene']}  •  **Organism:** *{info['organism']}*{note}"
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
        st.info("Upload a `.pdb` file to inspect its 3D fold, confidence scores, and R&D lab parameters.")
        st.stop()
    pdb_text = uploaded.getvalue().decode("utf-8", errors="replace")
    sequence, plddts = parse_pdb_sequence_and_plddt(pdb_text)
    title = f"Uploaded 3D Model: {uploaded.name}"
    subtitle = f"Parsed first chain ({len(sequence)} amino acids)"
    is_alphafold_plddt = color_mode


# ── Main Display & 4 Crisp KPI Cards ─────────────────────────────────────────
if mode.startswith("1."):
    st.title(title)
else:
    st.subheader(title)
st.caption(subtitle)

stats = analyze_protein_sequence(sequence)
plddt_summary = summarize_plddt_domains(plddts)

k1, k2, k3, k4 = st.columns(4)
k1.metric("Molecular Weight", f"{stats['mw_kda']} kDa", delta=f"{stats['length']} aa", delta_color="off")
k2.metric("Theoretical pI", f"{stats['pi']:.2f}", delta=f"q(pH 5.5) = {stats['charge_ph55']:+.1f}", delta_color="off")
k3.metric("UV280 (1 mg/mL)", f"{stats['abs_1mg_oxidized']:.2f} AU", delta=f"ε = {stats['eps_oxidized']:,} M⁻¹cm⁻¹", delta_color="off")
if is_alphafold_plddt and plddt_summary["mean"] > 0:
    k4.metric("Folded Confidence (pLDDT)", f"{plddt_summary['mean']} / 100", delta=f"{plddt_summary['confident_pct']}% rigid (≥70)", delta_color="off")
else:
    k4.metric("Cysteines / GRAVY", f"{stats['cys_count']} Cys", delta=f"GRAVY {stats['gravy']:+.2f}", delta_color="off")


# ── Section 1: Interactive 3D Viewer (with Zoom/Rotate Buttons) + Motifs ─────
st.divider()
left, right = st.columns([1.45, 1.0], gap="large")

with left:
    st.markdown('<div class="section-tag">Step 1 • Interactive 3D Model</div>', unsafe_allow_html=True)
    st.subheader("3D Folded Structure")
    st.caption("Use the **＋ / － / ↻ 45° / ⟳ Spin / Reset** buttons in the bottom-right corner (or drag with your mouse).")
    if pdb_text:
        st.iframe(build_plddt_3d_html(pdb_text, color_by_plddt=is_alphafold_plddt, height_px=470), width="stretch", height=480)
        st.download_button("⬇️ Download .pdb File", data=pdb_text.encode("utf-8"), file_name="structure.pdb", mime="chemical/x-pdb")

with right:
    st.markdown('<div class="section-tag">Step 2 • Stability &amp; Structural Snapshot</div>', unsafe_allow_html=True)
    st.subheader("Chemical Stability Motifs")
    motif_df = pd.DataFrame([{"Degradation / PTM Motif": k, "Count": v} for k, v in stats["motifs"].items()])
    st.dataframe(motif_df, width="stretch", hide_index=True)

    st.subheader("Structural Composition")
    st.markdown(
        f"""
        <div class="lab-card">
          <strong>Secondary Structure Tendency:</strong> α-Helix <code>{stats['helix_pct']}%</code> · β-Sheet <code>{stats['sheet_pct']}%</code> · Turn <code>{stats['turn_pct']}%</code><br/>
          <strong>Cysteines (Disulfide Potential):</strong> <code>{stats['cys_count']}</code> residues<br/>
          <strong>GRAVY Hydrophobicity:</strong> <code>{stats['gravy']:+.3f}</code> <em>(negative = more hydrophilic/soluble)</em>
        </div>
        """,
        unsafe_allow_html=True,
    )

    with st.expander("View Clean Amino Acid Sequence"):
        st.code(sequence, language=None)


# ── Section 2: Formulation Buffer pH Curve & UV280 Lab Calculator ────────────
st.divider()
st.markdown('<div class="section-tag">Step 3 • Practical Pharma R&amp;D Lab Tools</div>', unsafe_allow_html=True)
st.subheader("Formulation Buffer pH, Ion-Exchange Chromatography & UV280 Assay")

f_left, f_right = st.columns([1.35, 1.0], gap="large")

with f_left:
    phs, charges = compute_charge_curve(sequence)
    fig_q = go.Figure(
        go.Scatter(
            x=phs,
            y=charges,
            mode="lines+markers",
            line=dict(color="#0D9488", width=2.5),
            marker=dict(size=6, color="#0D9488"),
            hovertemplate="pH %{x:.1f}<br>Net Charge: %{y:+.2f}<extra></extra>",
        )
    )
    fig_q.add_vrect(
        x0=5.5, x1=6.5, fillcolor="#16A34A", opacity=0.12, line_width=0,
        annotation_text="Typical Buffer (pH 5.5–6.5)", annotation_position="top left",
    )
    fig_q.add_hline(y=0, line_dash="dash", line_color="#64748B", opacity=0.7)
    fig_q.add_vline(x=float(stats["pi"]), line_dash="dot", line_color="#E11D48", annotation_text=f"pI = {stats['pi']:.2f}")
    fig_q.update_layout(
        template="plotly_white",
        title="Net Protein Charge Across pH (Formulation & IEX Guide)",
        xaxis_title="Buffer pH",
        yaxis_title="Net Charge (e)",
        height=330,
        margin=dict(l=40, r=20, t=42, b=35),
    )
    st.plotly_chart(fig_q, width="stretch")

    if stats["formulation_status"] == "caution":
        st.warning(f"**Formulation Note:** {stats['formulation_note']}")
    else:
        st.success(f"**Formulation Note:** {stats['formulation_note']}")
    st.info(f"**Purification (Chromatography):** {stats['iex_note']}")

with f_right:
    st.markdown("#### UV280 Concentration Calculator (NanoDrop / HPLC-UV)")
    st.caption(
        "Uses the Beer–Lambert law (`A280 = ε · c · l`) and Biopython's theoretical extinction coefficient "
        "to convert a lab UV280 absorbance reading directly into concentration."
    )
    a280_val = st.number_input("Measured Absorbance at 280 nm (A280, 1 cm path):", min_value=0.0, max_value=50.0, value=1.00, step=0.10)
    cys_state = st.radio("Cysteine State", ["Oxidized (Disulfide bonds)", "Reduced (Free Cys)"], horizontal=True)

    eps_used = int(stats["eps_oxidized"]) if cys_state.startswith("Oxidized") else int(stats["eps_reduced"])
    mw_da = float(stats["mw_da"])
    if eps_used > 0 and mw_da > 0:
        conc_molar = a280_val / eps_used
        conc_um = conc_molar * 1e6
        conc_mg_ml = conc_molar * mw_da
        u1, u2 = st.columns(2)
        u1.metric("Concentration (mg/mL)", f"{conc_mg_ml:.3f} mg/mL")
        u2.metric("Molarity (µM)", f"{conc_um:.1f} µM")
        st.caption(f"Calculated with ε₂₈₀ = `{eps_used:,} M⁻¹cm⁻¹` and MW = `{mw_da:,.1f} Da`.")
    else:
        st.warning("This sequence contains no Trp, Tyr, or Cystine residues (ε₂₈₀ = 0), so UV280 quantification cannot be used — try BCA/Bradford or A205.")


# ── Section 3: AlphaFold Confidence Profile (when pLDDT is available) ────────
if is_alphafold_plddt and plddts:
    st.divider()
    st.markdown('<div class="section-tag">Step 4 • Per-Residue Folding Reliability</div>', unsafe_allow_html=True)
    st.subheader("AlphaFold Folding Confidence (pLDDT) Along the Sequence")
    st.caption(
        f"**{plddt_summary['confident_pct']}%** of residues sit in confidently folded domains (pLDDT ≥ 70) and "
        f"**{plddt_summary['flexible_pct']}%** sit in flexible/disordered regions (pLDDT < 50, often prone to proteolysis or aggregation)."
    )
    fig = go.Figure(
        go.Scatter(
            x=list(range(1, len(plddts) + 1)),
            y=plddts,
            mode="lines",
            line=dict(color="#0D9488", width=2.2),
            fill="tozeroy",
            fillcolor="rgba(13, 148, 136, 0.10)",
        )
    )
    fig.add_hline(y=70, line_dash="dash", line_color="#16A34A", annotation_text="Confident Folded (70)")
    fig.add_hline(y=50, line_dash="dot", line_color="#EA580C", annotation_text="Flexible / Disordered (50)")
    fig.update_layout(
        template="plotly_white",
        xaxis_title="Residue Position",
        yaxis_title="pLDDT Confidence (0–100)",
        yaxis=dict(range=[0, 105]),
        height=290,
        margin=dict(l=40, r=20, t=20, b=40),
    )
    st.plotly_chart(fig, width="stretch")

st.markdown(
    """
    <div class="footer-bar">
      <span><strong>Seq2Fold</strong> • Built by Maria Grigorova (MPharm) • Powered by AlphaFold DB, RCSB PDB &amp; Biopython.</span>
      <span><a href="https://github.com/mariagrva" target="_blank">GitHub Portfolio →</a></span>
    </div>
    """,
    unsafe_allow_html=True,
)
