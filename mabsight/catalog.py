"""Curated panel of clinical FDA/EMA-approved therapeutic antibodies with published CMC benchmarks."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List


@dataclass(frozen=True)
class ClinicalAntibodySpec:
    """Metadata and published analytical CQA benchmarks for a clinical mAb."""

    key: str
    inn: str
    brand: str
    originator: str
    target: str
    isotype: str
    indication: str
    pdb_id: str
    heavy_chain: str
    light_chain: str
    resolution_a: float
    published_cmc_notes: List[str]


CLINICAL_ANTIBODIES: Dict[str, ClinicalAntibodySpec] = {
    "Trastuzumab (Herceptin)": ClinicalAntibodySpec(
        key="Trastuzumab (Herceptin)",
        inn="Trastuzumab",
        brand="Herceptin®",
        originator="Roche / Genentech",
        target="HER2 (ErbB2)",
        isotype="Humanized IgG1 κ",
        indication="HER2+ Breast & Gastric Cancer",
        pdb_id="1FVE",
        heavy_chain="B",
        light_chain="A",
        resolution_a=1.81,
        published_cmc_notes=[
            "Classic CMC benchmark (Harris et al., J. Chromatogr. B 2001): LC-Asn30 (CDR-L1) and HC-Asn55 (CDR-H2) undergo deamidation (+0.984 Da).",
            "HC-Asp102 (CDR-H3) undergoes isobaric isomerization to isoAsp (0.000 Da mass shift), causing severe loss of HER2 binding potency; monitored via RP-HPLC / IEX.",
        ],
    ),
    "Pembrolizumab (Keytruda)": ClinicalAntibodySpec(
        key="Pembrolizumab (Keytruda)",
        inn="Pembrolizumab",
        brand="Keytruda®",
        originator="MSD (Merck)",
        target="PD-1",
        isotype="Humanized IgG4 κ (S228P)",
        indication="Oncology Immunotherapy (Checkpoint Inhibitor)",
        pdb_id="5B8C",
        heavy_chain="H",
        light_chain="A",
        resolution_a=2.15,
        published_cmc_notes=[
            "HC-Met105 (CDR-H3) oxidation (+15.995 Da) is a flagship Critical Quality Attribute (CQA) monitored by LC-MS peptide mapping under oxidative/light stress.",
            "HC-Asn55 (CDR-H2, NG motif) is a high-exposure deamidation site; N-terminal Gln1 cyclizes to pyroglutamate (-17.027 Da).",
        ],
    ),
    "Adalimumab (Humira)": ClinicalAntibodySpec(
        key="Adalimumab (Humira)",
        inn="Adalimumab",
        brand="Humira®",
        originator="AbbVie",
        target="TNF-α",
        isotype="Fully Human IgG1 κ",
        indication="Autoimmune Diseases (RA, Crohn's, Psoriasis)",
        pdb_id="4NYL",
        heavy_chain="H",
        light_chain="L",
        resolution_a=2.80,
        published_cmc_notes=[
            "HC-Trp53 / HC-Asn54 (CDR-H2) sit in a solvent-exposed loop susceptible to photo-oxidation (+15.995 Da) and deamidation (+0.984 Da).",
            "Notable opposite net charges between VH and VL at physiological pH (a classic developability case study in formulation viscosity).",
        ],
    ),
    "Bevacizumab (Avastin)": ClinicalAntibodySpec(
        key="Bevacizumab (Avastin)",
        inn="Bevacizumab",
        brand="Avastin®",
        originator="Roche / Genentech",
        target="VEGF-A",
        isotype="Humanized IgG1 κ",
        indication="Metastatic Colorectal, Lung & Renal Cancers",
        pdb_id="1BJ1",
        heavy_chain="H",
        light_chain="L",
        resolution_a=2.40,
        published_cmc_notes=[
            "HC-Trp108 (CDR-H3) and HC-Asn31 (CDR-H1) are surface-exposed CDR residues evaluated in forced degradation / photo-stress studies.",
            "Contains a relatively long aromatic-rich CDR-H3 (14 aa), contributing to a larger exposed hydrophobic surface area.",
        ],
    ),
    "Rituximab (MabThera)": ClinicalAntibodySpec(
        key="Rituximab (MabThera)",
        inn="Rituximab",
        brand="MabThera® / Rituxan®",
        originator="Roche / Biogen",
        target="CD20",
        isotype="Chimeric IgG1 κ",
        indication="Non-Hodgkin Lymphoma, CLL & Rheumatoid Arthritis",
        pdb_id="4KAQ",
        heavy_chain="H",
        light_chain="L",
        resolution_a=2.30,
        published_cmc_notes=[
            "HC-Asn55 (CDR-H2, NG motif) and HC-Asp57 (CDR-H2, DT motif) are exposed CDR-H2 degradation hotspots monitored during biosimilar comparability (EMA/FDA).",
            "High Fv pI (~9.1) gives strong positive colloidal charge in standard acidic formulation buffers.",
        ],
    ),
}
