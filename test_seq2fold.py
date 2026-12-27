"""Simple unit tests for Seq2Fold."""

from folding import analyze_protein_sequence, clean_sequence, fetch_alphafold_pdb, parse_pdb_sequence_and_plddt, search_sequence_to_pdb


def test_clean_and_analyze_sequence():
    raw = ">GLP1\nHAEGT FTSDV SSYLE GQAAK EFIAW LVKGR G 123"
    cleaned = clean_sequence(raw)
    assert cleaned == "HAEGTFTSDVSSYLEGQAAKEFIAWLVKGRG"
    stats = analyze_protein_sequence(cleaned)
    assert stats["length"] == 31
    assert 3.0 < stats["mw_kda"] < 4.0
    assert stats["motifs"]["Oxidation (Met / Trp)"] == 1


def test_live_alphafold_insulin_and_plddt():
    pdb_text, info = fetch_alphafold_pdb("P01308")
    seq, plddts = parse_pdb_sequence_and_plddt(pdb_text)
    assert info["uniprot_id"] == "P01308"
    assert len(seq) == 110
    assert len(plddts) == 110
    assert max(plddts) > 80.0


def test_live_rcsb_sequence_search():
    vh = "EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYADSVKGRFTISADTSKNTAYLQMNSLRAEDTAVYYCSRWGGDGFYAMDYWGQGTLVTVSS"
    pdb_text, pdb_id, score = search_sequence_to_pdb(vh)
    assert len(pdb_id) == 4
    assert score >= 0.9
    assert "ATOM" in pdb_text
