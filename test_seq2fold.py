"""Tests for Seq2Fold."""

from folding import (
    analyze_protein_sequence,
    build_plddt_3d_html,
    clean_sequence,
    compute_charge_curve,
    fetch_alphafold_pdb,
    parse_pdb_sequence_and_plddt,
    search_sequence_to_pdb,
    summarize_plddt_domains,
)


def test_clean_and_analyze_sequence_and_rd_tools():
    raw = ">GLP1\nHAEGT FTSDV SSYLE GQAAK EFIAW LVKGR G 123"
    cleaned = clean_sequence(raw)
    assert cleaned == "HAEGTFTSDVSSYLEGQAAKEFIAWLVKGRG"

    stats = analyze_protein_sequence(cleaned)
    assert stats["length"] == 31
    assert 3.0 < stats["mw_kda"] < 4.0
    assert stats["eps_oxidized"] > 0  # Has Trp & Tyr
    assert stats["abs_1mg_oxidized"] > 0
    assert stats["motifs"]["Oxidation (Met / Trp)"] == 1

    phs, charges = compute_charge_curve(cleaned)
    assert len(phs) == 17 and len(charges) == 17
    # Net charge must decrease monotonically as pH rises from 3 to 11
    assert charges[0] > charges[-1]


def test_3d_viewer_contains_bottom_right_controls():
    html = build_plddt_3d_html("END\n", color_by_plddt=True)
    assert "btn-zoom-in" in html
    assert "btn-zoom-out" in html
    assert "btn-spin" in html
    assert "btn-step" in html
    assert "right: 12px" in html


def test_live_alphafold_insulin_and_plddt():
    pdb_text, info = fetch_alphafold_pdb("P01308")
    seq, plddts = parse_pdb_sequence_and_plddt(pdb_text)
    assert info["uniprot_id"] == "P01308"
    assert len(seq) == 110
    assert len(plddts) == 110
    dom = summarize_plddt_domains(plddts)
    assert dom["mean"] > 50.0
    assert 0.0 <= dom["confident_pct"] <= 100.0


def test_live_rcsb_sequence_search():
    vh = "EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYADSVKGRFTISADTSKNTAYLQMNSLRAEDTAVYYCSRWGGDGFYAMDYWGQGTLVTVSS"
    pdb_text, pdb_id, score = search_sequence_to_pdb(vh)
    assert len(pdb_id) == 4
    assert score >= 0.9
    assert "ATOM" in pdb_text


def test_viennarna_folding_and_temperature_effect():
    from rna_folding import RNA_EXAMPLES, clean_rna_sequence, fold_rna_viennarna

    assert clean_rna_sequence(">test\nATG ctu") == "AUGCUU"
    bnt_seq = RNA_EXAMPLES["mRNA Vaccine 5'-UTR (BNT162b2 / α-Globin Leader, 55 nt)"]["seq"]
    res_37 = fold_rna_viennarna(bnt_seq, temperature_c=37.0)
    res_04 = fold_rna_viennarna(bnt_seq, temperature_c=4.0)

    assert res_37["length"] == 55
    assert len(res_37["structure"]) == 55
    assert len(res_37["xs"]) == 55 and len(res_37["ys"]) == 55
    assert res_37["mfe_kcal"] < 0.0
    # Lower storage temperature (4 C) yields a more negative (stronger) MFE than 37 C
    assert res_04["mfe_kcal"] < res_37["mfe_kcal"]

    # Also verify pure-Python fallback works cleanly with zero crashes if ViennaRNA wheel is missing
    fb = fold_rna_viennarna(bnt_seq, temperature_c=37.0, force_fallback=True)
    assert fb["length"] == 55
    assert len(fb["structure"]) == 55
    assert fb["mfe_kcal"] < 0.0


def test_merged_antibody_3d_sasa_and_lcms_mode():
    from pathlib import Path
    from mabsight.catalog import CLINICAL_ANTIBODIES
    from mabsight.pdb_loader import fetch_pdb_text
    from mabsight.pipeline import run_antibody_analysis
    from mabsight.viewer_3d import build_3dmol_html

    spec = CLINICAL_ANTIBODIES["Trastuzumab (Herceptin)"]
    pdb_text = fetch_pdb_text(spec.pdb_id, cache_dir=Path("data/pdbs"))
    res = run_antibody_analysis(
        name=spec.key,
        pdb_id=spec.pdb_id,
        pdb_text=pdb_text,
        heavy_chain=spec.heavy_chain,
        light_chain=spec.light_chain,
        spec=spec,
    )
    by_label = {h.site_label: h for h in res.liabilities}
    assert "H:N55 (NG)" in by_label
    assert "H:D102 (DG)" in by_label
    assert res.filtering_stats["buried_deprioritized_by_3d"] >= 5

    html_3d = build_3dmol_html(res.fab_only_pdb_text, res.antibody, res.liabilities)
    assert "btn-zoom-in" in html_3d and "btn-spin" in html_3d


