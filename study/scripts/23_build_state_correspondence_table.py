"""Summarize correspondence between transfer states and source-study annotations (Table S2)."""
import os
import pandas as pd

BASE = r"./paired_sat_vat_independent_then_integrated_v1/analysis"
OUT_DIR = r"./study/results/state_correspondence_v1"
os.makedirs(OUT_DIR, exist_ok=True)

ct_emont = pd.read_csv(os.path.join(OUT_DIR, "crosstab_Emont2022_Cohort2.csv"), index_col=0)
ct_loft = pd.read_csv(os.path.join(OUT_DIR, "crosstab_Loft2026_SCP2849.csv"), index_col=0)
ct_mir_ad_mye = pd.read_csv(os.path.join(OUT_DIR, "crosstab_Miranda2025_SCP3116_state.csv"), index_col=0)
ct_mir_apc = pd.read_csv(os.path.join(OUT_DIR, "crosstab_Miranda2025_SCP3116_APC.csv"), index_col=0)
ct_mir = pd.concat([ct_mir_ad_mye, ct_mir_apc], axis=0).fillna(0)


def top_matches(ct, sid, min_n=15, second_cutoff=0.15):
    if sid not in ct.index:
        return "Not detected (<15 mapped nuclei)"
    row = ct.loc[sid].drop(labels=[c for c in ["Unassigned"] if c in ct.columns], errors="ignore")
    tot = row.sum()
    if tot < min_n:
        return f"Rare in query (n={int(tot)})"
    s = row.sort_values(ascending=False)
    parts = [f"{s.index[0]} ({s.iloc[0]/tot*100:.0f}%)"]
    if len(s) > 1 and (s.iloc[1] / tot) >= second_cutoff:
        parts.append(f"{s.index[1]} ({s.iloc[1]/tot*100:.0f}%)")
    return ", ".join(parts) + f" [n={int(tot):,}]"


STATES_19 = [
    # Adipocyte (5 expanded reference states)
    ("ADP.002", "Adipocyte", "ATP1B3/CIDEA oxidative adipocyte", "Core (18)", "Both (slight VAT)",
     "PGAP1+/ATP1B3+ adipocyte (Emont hAd5); thermogenic/oxidative mature adipocyte"),
    ("ADP.003", "Adipocyte", "BTNL9/SLC27A2-EBF2/ALDH1A1 adipocyte", "Core (18)", "VAT-enriched",
     "Visceral EBF2+/ALDH1A1+ mature adipocyte (Emont hAd2/hAd6)"),
    ("ADP.004", "Adipocyte", "DDB2/CDKN1A DNA-damage adipocyte", "Core (18)", "Depot-shared minor",
     "p53/CDKN1A senescent / DNA-damage stressed adipocyte (Miranda stressed AD signature)"),
    ("ADP.005", "Adipocyte", "SAA1/SCD metabolic adipocyte", "Core (18)", "VAT-enriched (paired)",
     "AdipoSAA (Bäckdahl 2021); SAA1+/G0S2+ lipogenic adipocyte (Emont hAd3)"),
    ("ADP.006", "Adipocyte", "NRCAM/TBX15 neural-adhesion adipocyte", "Expanded (19th)", "SAT-enriched (17/17)",
     "sAdipo5 NRCAM+ MUO-associated SAT adipocyte (Reinisch 2025); dominant SAT hAd1 + GRIA4+ hAd4 (Emont 2022)"),
    # Stromal/ASC (7 core reference states)
    ("ASC.001", "Stromal/ASC", "ADAMTS16/MFAP5 ASC", "Core (18)", "VAT-leaning",
     "DPP4+/CD55+/MFAP5+ reticular interstitial progenitor subset (Merrick 2019; Emont hASPC2)"),
    ("ASC.005", "Stromal/ASC", "CXCL14/SEMA3A adipogenic ASC", "Core (18)", "SAT-enriched",
     "Committed ICAM1+/PPARG+/CXCL14+ preadipocyte (Merrick 2019; Emont hASPC1)"),
    ("ASC.006", "Stromal/ASC", "EPHA3/NRP1 guidance-associated ASC", "Core (18)", "SAT-enriched",
     "F3 (CD142)+/EPHA3+ anti-adipogenic Areg-like progenitor (Schwalie 2018; Emont hASPC4)"),
    ("ASC.007", "Stromal/ASC", "FMO2 adipogenic ASC", "Core (18)", "VAT-enriched",
     "Visceral FMO2+/FGF10+ preadipocyte (Emont hASPC3)"),
    ("ASC.010", "Stromal/ASC", "KIF21A/SOX6-CLDN1/IGFBP2 progenitor ASC", "Core (18)", "VAT-enriched",
     "Visceral WT1+/CLDN1+/IGFBP2+ mesothelial-like stromal progenitor (Emont hASPC6/hASPC3; Vijay 2020)"),
    ("ASC.011", "Stromal/ASC", "NTN1/PIEZO2 ECM ASC", "Core (18)", "SAT-enriched (17/17)",
     "Mechanosensitive PIEZO2+/NTN1+ & DPP4+/CD55+ SAT ECM progenitor (Emont obesity-enriched hASPC5 + hASPC2)"),
    ("ASC.013", "Stromal/ASC", "SFRP2/RORA-C7/LSAMP ECM stromal", "Core (18)", "VAT-enriched",
     "Visceral C7+/SFRP2+ matrix fibroblast (Emont hASPC3)"),
    # Myeloid/DC (7 core reference states)
    ("MYE.002", "Myeloid/DC", "CD1C/FCER1A cDC2", "Core (18)", "Depot-shared",
     "Classical type 2 dendritic cell (Emont hcDC2; Hildreth 2021 cDC2)"),
    ("MYE.007", "Myeloid/DC", "FCN1/VCAN monocyte", "Core (18)", "Depot-shared",
     "Classical CD14+/FCN1+/VCAN+ tissue monocyte (Emont hMono1)"),
    ("MYE.011", "Myeloid/DC", "Lipid-associated macrophage", "Core (18)", "Obesity-enriched",
     "TREM2+/APOC1+/DCSTAMP+ crown-like structure LAM (Jaitin 2019; Emont hMac2)"),
    ("MYE.012", "Myeloid/DC", "MAMDC2/F13A1 resident macrophage", "Core (18)", "Homeostatic / VAT-leaning",
     "LYVE1+/MRC1+/F13A1+ homeostatic perivascular resident macrophage (Chakarov 2019; quiescent subset of Emont hMac1)"),
    ("MYE.013", "Myeloid/DC", "NR4A-responsive macrophage", "Core (18)", "Acute inflammatory",
     "NR4A1/2+/NAMPT+/EGR1+ inflammatory-activated resident macrophage (activated subset merged inside Emont hMac1 / Loft ATM / Miranda MYE1)"),
    ("MYE.015", "Myeloid/DC", "PLAC8 monocyte", "Core (18)", "Depot-shared",
     "Non-classical FCGR3A (CD16)+/PLAC8+ patrolling monocyte (Emont hMono2)"),
    ("MYE.017", "Myeloid/DC", "TIMD4/MARCO resident macrophage", "Core (18)", "VAT-enriched",
     "TIMD4+/MARCO+ serosal/visceral cavity-like resident macrophage (Emont hMac3)"),
]

rows = []
for sid, lin, name, tier, depot, lit in STATES_19:
    rows.append({
        "State ID": sid,
        "Lineage": lin,
        "Atlas state": name,
        "Reference tier": tier,
        "Paired depot bias": depot,
        "Emont 2022 (Cohort 2 direct overlap)": top_matches(ct_emont, sid),
        "Loft 2026 (SCP2849 SAT mapped)": top_matches(ct_loft, sid),
        "Miranda 2025 (SCP3116 SAT mapped)": top_matches(ct_mir, sid),
        "Published counterparts & resolution gain": lit,
    })

df = pd.DataFrame(rows)
csv_path = os.path.join(OUT_DIR, "Supplementary_Table_19state_correspondence.csv")
df.to_csv(csv_path,index=False,encoding="utf-8-sig")
