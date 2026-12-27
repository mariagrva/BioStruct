# Seq2Fold — Protein Sequence to 3D Structure Explorer

A clean, lightweight Python + Biopython web app (~2 files!) for exploring **3D protein folding** and basic pharmaceutical sequence properties.

## What It Does
1. **AlphaFold DB Drug Targets:** Fetches real AlphaFold predicted 3D structures for famous human drug targets (Insulin, GLP-1 Receptor, PD-1, TNF-α, Lysozyme, or any UniProt ID) and colors them by official **pLDDT folding confidence**.
2. **Sequence → 3D Structure Search:** Paste any amino acid sequence (e.g., an antibody VH domain or peptide) to find its closest experimental 3D structure via RCSB PDB and compute basic Biopython stats (molecular weight, pI, charge, hydrophobicity, and stability motifs).
3. **Custom Folded `.pdb` Viewer:** Upload `.pdb` structures folded on free servers (Biohub ESMFold2, AlphaFold Server, ColabFold) to inspect pLDDT confidence along the sequence.

## Quick Start
```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
pytest -v
streamlit run app.py
```
