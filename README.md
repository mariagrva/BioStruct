# BioStruct — Unified Biologics R&D Workbench (Antibodies, Proteins & RNA)

An interactive Python + Biopython + ViennaRNA web app covering three core workflows in pharmaceutical biologics R&D:

1. **🧬 Antibodies (3D CDRs, Surface Exposure & LC-MS Peptide Mapping):** Analyzes 5 approved clinical mAbs from RCSB PDB (Trastuzumab, Pembrolizumab, Adalimumab, Bevacizumab, Rituximab) plus any custom PDB, filters buried sequence motifs via Shrake-Rupley 3D SASA, and calculates Trypsin/Lys-C/Chymotrypsin LC-MS mass shifts (`+0.984 Da` deamidation vs. `0.000 Da` isobaric Asp isomerization).
2. **🧪 Proteins (AlphaFold 3D Folding, Formulation pH & UV280 Lab Tools):** Fetches AlphaFold predicted 3D structures for human pharma targets (GLP-1R, PD-1, Insulin, TNF-α, Lysozyme, or any UniProt ID), searches RCSB by amino acid sequence, plots net charge across pH 3–11 for formulation/IEX chromatography, and includes a Beer–Lambert UV280 NanoDrop calculator.
3. **🔬 RNA (ViennaRNA Secondary Structure & Stability):** Folds therapeutic RNA/DNA sequences using the official **ViennaRNA** library (University of Vienna) with interactive 2D stem-loop plots, a `4–65 °C` temperature slider, base-pairing probability curves, and a UV260 calculator.

## Quick Start
```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
pytest -v
streamlit run app.py
```
