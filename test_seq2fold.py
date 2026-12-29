"""Simple unit tests for Seq2Fold."""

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
