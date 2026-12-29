"""BioStruct: Unified Biologics R&D Workbench — Antibodies (3D + LC-MS), Proteins (AlphaFold + Formulation), and RNA (ViennaRNA)."""

from __future__ import annotations

from pathlib import Path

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
from mabsight.catalog import CLINICAL_ANTIBODIES
from mabsight.pdb_loader import fetch_pdb_text
from mabsight.pipeline import AnalysisResult, run_antibody_analysis, run_panel_comparison
from mabsight.viewer_3d import build_3dmol_html
from rna_folding import RNA_EXAMPLES, fold_rna_viennarna

CACHE_DIR = Path(__file__).resolve().parent / "data" / "pdbs"

SAMPLE_TRASTUZUMAB_VH = (
    "EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVA"
    "RIYPTNGYTRYADSVKGRFTISADTSKNTAYLQMNSLRAEDTAVYYCSR"
    "WGGDGFYAMDYWGQGTLVTVSS"
)

st.set_page_config(page_title="BioStruct • Biologics R&D Workbench (Antibodies, Proteins & RNA)", page_icon="🧬", layout="wide")

# ── Cohesive Clean Biotech Theme CSS ─────────────────────────────────────────
st.markdown(
    """
    <style>
      .block-container { padding-top: 2.2rem; padding-bottom: 2.5rem; max-width: 1220px; }
      .purpose-box {
        background: #F8FAFC; border: 1px solid #E2E8F0; border-left: 4px solid #0D9488;
        padding: 14px 18px; border-radius: 0 10px 10px 0;
        margin: 0 0 18px 0; color: #334155; font-size: 14.5px; line-height: 1.6;
      }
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


# ── Cached Data Loaders ──────────────────────────────────────────────────────
@st.cache_data(show_spinner="Loading antibody 3D structure & computing surface exposure...")
def cached_clinical_mab(ab_key: str, enzyme: str) -> AnalysisResult:
    spec = CLINICAL_ANTIBODIES[ab_key]
    pdb_text = fetch_pdb_text(spec.pdb_id, cache_dir=CACHE_DIR)
    return run_antibody_analysis(
        name=spec.key,
        pdb_id=spec.pdb_id,
        pdb_text=pdb_text,
        heavy_chain=spec.heavy_chain,
        light_chain=spec.light_chain,
        enzyme=enzyme,
        alkylate_cys=True,
        spec=spec,
    )


@st.cache_data(show_spinner="Fetching antibody PDB from RCSB...")
def cached_custom_mab(pdb_id: str, enzyme: str) -> AnalysisResult:
    pdb_text = fetch_pdb_text(pdb_id, cache_dir=CACHE_DIR)
    return run_antibody_analysis(
        name=f"PDB {pdb_id.upper()}",
        pdb_id=pdb_id.upper(),
        pdb_text=pdb_text,
        enzyme=enzyme,
        alkylate_cys=True,
    )


@st.cache_data(show_spinner="Comparing all 5 clinical antibodies...")
def cached_mab_panel(enzyme: str) -> pd.DataFrame:
    return run_panel_comparison(CACHE_DIR, enzyme=enzyme, alkylate_cys=True)


@st.cache_data(show_spinner="Fetching AlphaFold 3D structure...")
def cached_alphafold(uniprot_id: str):
    return fetch_alphafold_pdb(uniprot_id)


@st.cache_data(show_spinner="Searching RCSB PDB for closest 3D structure...")
def cached_seq_search(seq: str):
    return search_sequence_to_pdb(seq)


@st.cache_data(show_spinner="Folding RNA with ViennaRNA...")
def cached_rna_fold(seq: str, temp_c: float):
    return fold_rna_viennarna(seq, temperature_c=temp_c)


def build_rna_2d_figure(res: dict) -> go.Figure:
    """Plot an interactive 2D RNA stem-loop structure using ViennaRNA's exact XY layout."""
    xs, ys = res["xs"], res["ys"]
    seq, struct = res["sequence"], res["structure"]
    probs, pairs = res["paired_prob"], res["pairs"]

    fig = go.Figure()
    fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines", line=dict(color="#94A3B8", width=2.2), hoverinfo="skip", showlegend=False))

    bp_x, bp_y = [], []
    for i, j in pairs:
        bp_x.extend([xs[i], xs[j], None])
        bp_y.extend([ys[i], ys[j], None])
    if bp_x:
        fig.add_trace(go.Scatter(x=bp_x, y=bp_y, mode="lines", line=dict(color="#0D9488", width=1.6, dash="dot"), hoverinfo="skip", showlegend=False))

    colors = ["#0D9488" if ch in "()" else "#F97316" for ch in struct]
    hover = [
        f"Pos {i + 1}: <b>{seq[i]}</b><br>"
        f"State: {'Paired Stem' if struct[i] in '()' else 'Unpaired Loop'}<br>"
        f"Pairing Probability: {probs[i]:.1f}%"
        for i in range(len(seq))
    ]
    fig.add_trace(
        go.Scatter(
            x=xs,
            y=ys,
            mode="markers+text" if len(seq) <= 90 else "markers",
            text=list(seq),
            textfont=dict(color="#FFFFFF", size=9 if len(seq) <= 65 else 7),
            marker=dict(size=18 if len(seq) <= 65 else (13 if len(seq) <= 120 else 9), color=colors, line=dict(width=1, color="#FFFFFF")),
            hovertext=hover,
            hovertemplate="%{hovertext}<extra></extra>",
            showlegend=False,
        )
    )
    fig.add_annotation(x=xs[0], y=ys[0], text="5'", showarrow=True, arrowhead=2, ay=-22, font=dict(size=12, color="#0F172A"))
    fig.add_annotation(x=xs[-1], y=ys[-1], text="3'", showarrow=True, arrowhead=2, ay=22, font=dict(size=12, color="#0F172A"))

    fig.update_layout(
        template="plotly_white",
        title=f"2D RNA Secondary Structure at {res['temperature_c']:.0f} °C (Teal = Paired Stem • Orange = Unpaired Loop)",
        xaxis=dict(visible=False, scaleanchor="y", scaleratio=1),
        yaxis=dict(visible=False),
        height=470,
        margin=dict(l=15, r=15, t=45, b=15),
        showlegend=False,
    )
    return fig


def render_footer(engines: str) -> None:
    st.markdown(
        f"""
        <div class="footer-bar">
          <span><strong>BioStruct</strong> • Built by Maria Grigorova (MPharm) • {engines}</span>
          <span><a href="https://github.com/mariagrva" target="_blank">GitHub Portfolio →</a></span>
        </div>
        """,
        unsafe_allow_html=True,
    )


# ── Sidebar: Clean 3-Molecule Selector ───────────────────────────────────────
with st.sidebar:
    st.markdown("### 🧬 BioStruct")
    st.caption("Biologics R&D Workbench — Antibodies, Proteins & RNA")
    st.divider()

    molecule_mode = st.radio(
        "Molecule Type",
        [
            "🧬 Antibody (3D CDRs & LC-MS)",
            "🧪 Protein (AlphaFold & Lab Checks)",
            "🔬 RNA (ViennaRNA 2D Fold)",
        ],
        index=0,
    )
    st.divider()

    # Context-specific sidebar controls (clean & uncluttered)
    mab_source = "5 Clinical Antibodies"
    mab_choice = "Trastuzumab (Herceptin)"
    mab_pdb_in = "1N8Z"
    mab_upload = None
    mab_enzyme = "Trypsin"
    mab_surface = False
    mab_labels = True

    prot_source = "AlphaFold Drug Targets"
    prot_choice = "GLP-1 Receptor (P43220)"
    prot_custom_uid = ""

    if molecule_mode.startswith("🧬"):
        mab_source = st.radio("Antibody Source", ["5 Clinical Antibodies", "Any RCSB PDB ID", "Upload .pdb File"])
        if mab_source == "5 Clinical Antibodies":
            mab_choice = st.selectbox("Select Approved mAb", list(CLINICAL_ANTIBODIES.keys()))
        elif mab_source == "Any RCSB PDB ID":
            mab_pdb_in = st.text_input("4-letter PDB ID", value="1N8Z").strip().upper()
        else:
            mab_upload = st.file_uploader("Upload Antibody .pdb File", type=["pdb", "ent"])
        mab_enzyme = st.selectbox("LC-MS Digest Enzyme", ["Trypsin", "Lys-C", "Chymotrypsin"])
        mab_surface = st.checkbox("Overlay 3D Solvent Surface", value=False)
        mab_labels = st.checkbox("Label Hotspots in 3D", value=True)

    elif molecule_mode.startswith("🧪"):
        prot_source = st.radio("Protein Source", ["AlphaFold Drug Targets", "Paste Any Sequence (Find 3D)", "Upload Folded .pdb File"])
        if prot_source == "AlphaFold Drug Targets":
            prot_choice = st.selectbox("Choose Human Pharma Target", list(PHARMA_TARGETS.keys()), index=1)
            prot_custom_uid = st.text_input("Or enter any UniProt ID (optional)", value="").strip().upper()
        st.caption(
            "Fold a custom mutated sequence free on "
            "[Biohub ESMFold2](https://biohub.ai/tools/fold) or [AlphaFold Server](https://alphafoldserver.com) and upload the `.pdb`."
        )
    else:
        st.caption("Powered by the official **ViennaRNA** library (University of Vienna) — supports RNA or DNA sequences (`T → U`).")

    st.divider()
    st.caption("Built by Maria Grigorova (MPharm) — Biologics & Analytical R&D Portfolio.")


# ── Natural First-Person Intro Note ──────────────────────────────────────────
st.markdown(
    """
    <div class="purpose-box">
      I built <strong>BioStruct</strong> to bring my pharmacy, analytical chemistry (LC-MS/HPLC), and Python skills together in one R&amp;D workbench.
      You can inspect <strong>therapeutic antibodies</strong> (3D CDR loops, surface exposure, and LC-MS mass shifts),
      analyze <strong>proteins</strong> (AlphaFold 3D confidence, formulation pH vs. pI, and UV280 concentration),
      or fold <strong>RNA sequences</strong> with ViennaRNA to explore stability and temperature effects.
    </div>
    """,
    unsafe_allow_html=True,
)


# ═════════════════════════════════════════════════════════════════════════════
# MODE 1: ANTIBODY 3D STRUCTURE, SASA & LC-MS PEPTIDE MAPPING
# ═════════════════════════════════════════════════════════════════════════════
if molecule_mode.startswith("🧬"):
    result: AnalysisResult | None = None
    if mab_source == "5 Clinical Antibodies":
        result = cached_clinical_mab(mab_choice, mab_enzyme)
    elif mab_source == "Any RCSB PDB ID":
        if mab_pdb_in:
            try:
                result = cached_custom_mab(mab_pdb_in, mab_enzyme)
            except Exception as exc:
                st.error(f"Could not load PDB `{mab_pdb_in}`: {exc}")
                st.stop()
    else:
        if mab_upload is not None:
            try:
                raw = mab_upload.getvalue().decode("utf-8", errors="replace")
                result = run_antibody_analysis(
                    name=mab_upload.name,
                    pdb_id=Path(mab_upload.name).stem.upper(),
                    pdb_text=raw,
                    enzyme=mab_enzyme,
                    alkylate_cys=True,
                )
            except Exception as exc:
                st.error(f"Could not parse uploaded PDB: {exc}")
                st.stop()
        else:
            st.info("Upload an antibody `.pdb` file in the sidebar to begin.")
            st.stop()

    if result is None:
        st.stop()

    if result.spec:
        st.title(f"{result.spec.inn} ({result.spec.brand}) — PDB `{result.spec.pdb_id}`")
        st.caption(
            f"**Originator:** {result.spec.originator}  •  **Target:** {result.spec.target}  •  "
            f"**Isotype:** {result.spec.isotype}  •  **Indication:** {result.spec.indication}"
        )
    else:
        st.title(result.antibody.name)

    stats = result.filtering_stats
    bio = result.biophysics
    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Exposed CDR Hotspots", stats["exposed_cdr_liabilities"])
    c2.metric("Buried Noise Filtered (3D)", f"{stats['buried_deprioritized_by_3d']} of {stats['total_sequence_motifs']}")
    c3.metric("Fv Theoretical pI", f"{bio['fv_pi']:.2f}")
    c4.metric("Fv Net Charge (pH 5.5)", f"{bio['fv_charge_ph55']:+.1f}")

    st.divider()
    left, right = st.columns([1.45, 1.0], gap="large")
    with left:
        st.markdown('<div class="section-tag">Step 1 • 3D Structural Mapping</div>', unsafe_allow_html=True)
        st.subheader("Interactive 3D Fab/Fv Structure")
        st.caption("Purple/cyan = CDR binding loops • Red/amber spheres = surface-exposed degradation sites • Use bottom-right buttons to zoom/rotate.")
        html_3d = build_3dmol_html(
            pdb_text=result.fab_only_pdb_text,
            antibody=result.antibody,
            liabilities=result.liabilities,
            show_surface=mab_surface,
            show_labels=mab_labels,
            height_px=470,
        )
        st.iframe(html_3d, width="stretch", height=480)

    with right:
        st.markdown('<div class="section-tag">Binding Regions</div>', unsafe_allow_html=True)
        st.subheader("Annotated CDR Loops")
        cdr_df = pd.DataFrame(
            [{"Chain": "Heavy", "Loop": k, "Sequence": v, "Len": len(v)} for k, v in result.antibody.heavy.cdr_sequences.items()]
            + [{"Chain": "Light", "Loop": k, "Sequence": v, "Len": len(v)} for k, v in result.antibody.light.cdr_sequences.items()]
        )
        st.dataframe(cdr_df, width="stretch", hide_index=True)

        if result.spec and result.spec.published_cmc_notes:
            st.markdown('<div class="section-tag">Literature Validation</div>', unsafe_allow_html=True)
            st.subheader("Published CMC Benchmarks")
            for note in result.spec.published_cmc_notes:
                st.info(note)

    st.divider()
    st.markdown('<div class="section-tag">Step 2 • Analytical LC-MS Monitoring</div>', unsafe_allow_html=True)
    st.subheader(f"Exposed Degradation Hotspots & {mab_enzyme} LC-MS Mass Shifts")
    st.caption(
        "Filtering out buried residues (<10% surface exposure) focuses analytical testing on exposed CDR risks—and flags "
        "isobaric **0.000 Da Asp isomerization**, which requires RP-HPLC retention-time separation rather than mass shift alone."
    )

    exposed_only = st.checkbox("Show exposed hotspots only (hide buried motifs)", value=True)
    rows = []
    for m in result.lcms_mappings:
        if exposed_only and m.risk_tier == "Low (Buried)":
            continue
        dm_str = f"{m.delta_mass_mono:+.3f} Da" if m.delta_mass_mono is not None else "Chain clip"
        if m.delta_mass_mono == 0.0:
            dm_str = "0.000 Da (RP-HPLC!)"
        rows.append(
            {
                "Site": m.site_label,
                "Region": m.region,
                "Modification": m.category,
                "Risk": m.risk_tier,
                "3D Exposure": m.rsa_pct,
                f"{mab_enzyme} Peptide": m.peptide_seq,
                "Mass Shift": dm_str,
                "Native m/z (2+)": m.native_mz_2,
                "Modified m/z (2+)": m.modified_mz_2,
            }
        )

    hot_df = pd.DataFrame(rows)
    if not hot_df.empty:
        st.dataframe(
            hot_df,
            width="stretch",
            hide_index=True,
            column_config={
                "3D Exposure": st.column_config.ProgressColumn("3D Surface Exposure", format="%.0f%%", min_value=0, max_value=100),
                "Native m/z (2+)": st.column_config.NumberColumn(format="%.3f"),
                "Modified m/z (2+)": st.column_config.NumberColumn(format="%.3f"),
            },
        )
        st.download_button(
            "⬇️ Download LC-MS Monitoring Table (CSV)",
            data=hot_df.to_csv(index=False).encode("utf-8"),
            file_name=f"{result.antibody.pdb_id}_hotspots_lcms.csv",
            mime="text/csv",
        )
    else:
        st.success("No exposed hotspots found with current filter.")

    with st.expander("📊 Compare All 5 Approved Clinical Antibodies"):
        panel = cached_mab_panel(mab_enzyme)[
            ["Antibody", "Brand", "Target", "PDB", "Fv_pI", "CDR_H3_Len", "Seq_Motifs", "Buried_Filtered", "Exposed_CDR_Risks"]
        ]
        st.dataframe(panel, width="stretch", hide_index=True)

    render_footer("Antibody 3D SASA & LC-MS powered by Biopython, RCSB PDB & 3Dmol.js.")
    st.stop()


# ═════════════════════════════════════════════════════════════════════════════
# MODE 2: PROTEIN 3D FOLDING, FORMULATION BUFFER & UV280 LAB CALCULATOR
# ═════════════════════════════════════════════════════════════════════════════
if molecule_mode.startswith("🧪"):
    pdb_text: str | None = None
    sequence: str = ""
    plddts: list[float] = []
    title = ""
    subtitle = ""
    is_alphafold_plddt = False

    if prot_source == "AlphaFold Drug Targets":
        uid = prot_custom_uid or PHARMA_TARGETS[prot_choice]["uniprot"]
        try:
            pdb_text, info = cached_alphafold(uid)
            sequence, plddts = parse_pdb_sequence_and_plddt(pdb_text)
            title = f"{info['title']} — AlphaFold `{uid}`"
            note = "" if prot_custom_uid else f" • {PHARMA_TARGETS[prot_choice]['note']}"
            subtitle = f"**Gene:** {info['gene']}  •  **Organism:** *{info['organism']}*{note}"
            is_alphafold_plddt = True
        except Exception as exc:
            st.error(f"Could not fetch AlphaFold structure for UniProt ID `{uid}`: {exc}")
            st.stop()

    elif prot_source == "Paste Any Sequence (Find 3D)":
        st.title("Paste a Protein or Antibody Sequence → Find Its 3D Structure")
        raw_seq = st.text_area("Amino Acid Sequence (1-letter code or FASTA):", value=SAMPLE_TRASTUZUMAB_VH, height=110)
        sequence = clean_sequence(raw_seq)
        if len(sequence) >= 15:
            try:
                pdb_text, pdb_id, score = cached_seq_search(sequence)
                _, plddts = parse_pdb_sequence_and_plddt(pdb_text)
                title = f"Closest Experimental 3D Match: PDB `{pdb_id}`"
                subtitle = f"RCSB Sequence Search Score: **{score:.2f}** • Analyzing properties of your pasted sequence ({len(sequence)} aa)"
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

    if prot_source == "AlphaFold Drug Targets":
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

    st.divider()
    st.markdown('<div class="section-tag">Step 3 • Practical Pharma R&amp;D Lab Tools</div>', unsafe_allow_html=True)
    st.subheader("Formulation Buffer pH, Ion-Exchange Chromatography & UV280 Assay")

    f_left, f_right = st.columns([1.35, 1.0], gap="large")
    with f_left:
        phs, charges = compute_charge_curve(sequence)
        fig_q = go.Figure(
            go.Scatter(
                x=phs, y=charges, mode="lines+markers",
                line=dict(color="#0D9488", width=2.5), marker=dict(size=6, color="#0D9488"),
                hovertemplate="pH %{x:.1f}<br>Net Charge: %{y:+.2f}<extra></extra>",
            )
        )
        fig_q.add_vrect(x0=5.5, x1=6.5, fillcolor="#16A34A", opacity=0.12, line_width=0, annotation_text="Typical Buffer (pH 5.5–6.5)", annotation_position="top left")
        fig_q.add_hline(y=0, line_dash="dash", line_color="#64748B", opacity=0.7)
        fig_q.add_vline(x=float(stats["pi"]), line_dash="dot", line_color="#E11D48", annotation_text=f"pI = {stats['pi']:.2f}")
        fig_q.update_layout(template="plotly_white", title="Net Protein Charge Across pH (Formulation & IEX Guide)", xaxis_title="Buffer pH", yaxis_title="Net Charge (e)", height=330, margin=dict(l=40, r=20, t=42, b=35))
        st.plotly_chart(fig_q, width="stretch")

        if stats["formulation_status"] == "caution":
            st.warning(f"**Formulation Note:** {stats['formulation_note']}")
        else:
            st.success(f"**Formulation Note:** {stats['formulation_note']}")
        st.info(f"**Purification (Chromatography):** {stats['iex_note']}")

    with f_right:
        st.markdown("#### UV280 Concentration Calculator (NanoDrop / HPLC-UV)")
        st.caption("Uses the Beer–Lambert law (`A280 = ε · c · l`) and Biopython's theoretical extinction coefficient to convert a lab A280 reading directly into concentration.")
        a280_val = st.number_input("Measured Absorbance at 280 nm (A280, 1 cm path):", min_value=0.0, max_value=50.0, value=1.00, step=0.10)
        cys_state = st.radio("Cysteine State", ["Oxidized (Disulfide bonds)", "Reduced (Free Cys)"], horizontal=True)
        eps_used = int(stats["eps_oxidized"]) if cys_state.startswith("Oxidized") else int(stats["eps_reduced"])
        mw_da = float(stats["mw_da"])
        if eps_used > 0 and mw_da > 0:
            conc_molar = a280_val / eps_used
            u1, u2 = st.columns(2)
            u1.metric("Concentration (mg/mL)", f"{conc_molar * mw_da:.3f} mg/mL")
            u2.metric("Molarity (µM)", f"{conc_molar * 1e6:.1f} µM")
            st.caption(f"Calculated with ε₂₈₀ = `{eps_used:,} M⁻¹cm⁻¹` and MW = `{mw_da:,.1f} Da`.")
        else:
            st.warning("Sequence has no Trp, Tyr, or Cystine residues (ε₂₈₀ = 0) — use BCA/Bradford or A205.")

    if is_alphafold_plddt and plddts:
        st.divider()
        st.markdown('<div class="section-tag">Step 4 • Per-Residue Folding Reliability</div>', unsafe_allow_html=True)
        st.subheader("AlphaFold Folding Confidence (pLDDT) Along the Sequence")
        st.caption(f"**{plddt_summary['confident_pct']}%** confidently folded (pLDDT ≥ 70) • **{plddt_summary['flexible_pct']}%** flexible/disordered (pLDDT < 50).")
        fig = go.Figure(go.Scatter(x=list(range(1, len(plddts) + 1)), y=plddts, mode="lines", line=dict(color="#0D9488", width=2.2), fill="tozeroy", fillcolor="rgba(13, 148, 136, 0.10)"))
        fig.add_hline(y=70, line_dash="dash", line_color="#16A34A", annotation_text="Confident Folded (70)")
        fig.add_hline(y=50, line_dash="dot", line_color="#EA580C", annotation_text="Flexible / Disordered (50)")
        fig.update_layout(template="plotly_white", xaxis_title="Residue Position", yaxis_title="pLDDT Confidence (0–100)", yaxis=dict(range=[0, 105]), height=290, margin=dict(l=40, r=20, t=20, b=40))
        st.plotly_chart(fig, width="stretch")

    render_footer("Protein 3D folding & R&D biophysics powered by AlphaFold DB, RCSB PDB & Biopython.")
    st.stop()


# ═════════════════════════════════════════════════════════════════════════════
# MODE 3: RNA FOLDING & STABILITY (VIENNARNA)
# ═════════════════════════════════════════════════════════════════════════════
st.title("RNA Secondary Structure & Stability (ViennaRNA)")
st.caption("Powered by the official **ViennaRNA** thermodynamic library (University of Vienna) — paste any RNA or DNA sequence (`T` auto-converts to `U`).")

ex_col, temp_col = st.columns([2.0, 1.0])
rna_example = ex_col.selectbox("Load a Pharma RNA Example (or choose Custom Sequence):", list(RNA_EXAMPLES.keys()) + ["Custom RNA / DNA Sequence"], index=0)
temp_c = temp_col.slider("Folding Temperature (°C)", min_value=4, max_value=65, value=37, step=1, help="Compare 4 °C fridge storage vs. 25 °C room temp vs. 37 °C body temp!")

default_rna = RNA_EXAMPLES[rna_example]["seq"] if rna_example in RNA_EXAMPLES else ""
if rna_example in RNA_EXAMPLES:
    st.info(RNA_EXAMPLES[rna_example]["note"])

raw_rna = st.text_area("RNA / DNA Sequence (A, U/T, G, C — up to 600 nt):", value=default_rna, height=95)
if not raw_rna.strip():
    st.info("Paste an RNA or DNA sequence above to fold it with ViennaRNA.")
    st.stop()

try:
    rna_res = cached_rna_fold(raw_rna, float(temp_c))
except Exception as exc:
    st.error(str(exc))
    st.stop()

m1, m2, m3, m4 = st.columns(4)
m1.metric("Minimum Free Energy (ΔG)", f"{rna_res['mfe_kcal']:.2f} kcal/mol", delta=f"at {temp_c} °C", delta_color="off")
m2.metric("Paired vs. Unpaired", f"{rna_res['paired_pct']:.0f}% paired", delta=f"{rna_res['unpaired_pct']:.0f}% single-stranded", delta_color="off")
m3.metric("GC Content", f"{rna_res['gc_pct']:.1f}%", delta=f"{rna_res['length']} nt", delta_color="off")
m4.metric("Approx. Molecular Weight", f"{rna_res['mw_kda']} kDa", delta=f"{rna_res['unpaired_u_count']} unpaired U", delta_color="off")

st.divider()
r_left, r_right = st.columns([1.45, 1.0], gap="large")
with r_left:
    st.markdown('<div class="section-tag">Step 1 • ViennaRNA 2D Fold</div>', unsafe_allow_html=True)
    st.plotly_chart(build_rna_2d_figure(rna_res), width="stretch")

with r_right:
    st.markdown('<div class="section-tag">Step 2 • Pharma Stability &amp; UV260 Lab Check</div>', unsafe_allow_html=True)
    st.subheader("Formulation & Translation Stability")
    st.markdown(f'<div class="lab-card">{rna_res["stability_note"]}</div>', unsafe_allow_html=True)

    st.subheader("UV260 RNA Concentration Calculator")
    st.caption("Standard ssRNA NanoDrop factor: **1.0 A260 ≈ 40 µg/mL** (1 cm pathlength).")
    a260_val = st.number_input("Measured Absorbance at 260 nm (A260):", min_value=0.0, max_value=50.0, value=1.00, step=0.10)
    rna_ug_ml = a260_val * 40.0
    rna_um = (rna_ug_ml / rna_res["mw_kda"]) if rna_res["mw_kda"] > 0 else 0.0
    u1, u2 = st.columns(2)
    u1.metric("Concentration", f"{rna_ug_ml:.1f} µg/mL")
    u2.metric("Molarity", f"{rna_um:.2f} µM")

    with st.expander("View Dot-Bracket Structure & Clean RNA Sequence"):
        st.code(f"{rna_res['sequence']}\n{rna_res['structure']}", language=None)

st.divider()
st.markdown('<div class="section-tag">Step 3 • Hydrolytic Exposure Profile</div>', unsafe_allow_html=True)
st.subheader("Base-Pairing Probability Along the RNA Sequence")
st.caption("High probability (>70%) = stably paired stem. Low probability (<30%) = single-stranded loop (more accessible to ribosomes, but more exposed to in-line hydrolysis).")

fig_p = go.Figure(
    go.Scatter(
        x=list(range(1, rna_res["length"] + 1)),
        y=rna_res["paired_prob"],
        mode="lines",
        line=dict(color="#0D9488", width=2.2),
        fill="tozeroy",
        fillcolor="rgba(13, 148, 136, 0.12)",
        text=[f"Pos {i + 1}: {b}" for i, b in enumerate(rna_res["sequence"])],
        hovertemplate="%{text}<br>Paired Probability: %{y:.1f}%<extra></extra>",
    )
)
fig_p.add_hline(y=50, line_dash="dash", line_color="#94A3B8")
fig_p.update_layout(template="plotly_white", xaxis_title="Nucleotide Position (5' → 3')", yaxis_title="Pairing Probability (%)", yaxis=dict(range=[0, 105]), height=280, margin=dict(l=40, r=20, t=20, b=40))
st.plotly_chart(fig_p, width="stretch")

render_footer("RNA thermodynamics powered by ViennaRNA (University of Vienna).")
