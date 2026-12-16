"""Plot within-cohort gene expression and detection rates across lineage states (Figure S2)."""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Rectangle
from PIL import Image

plt.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["svg.fonttype"] = "none"

ROOT = r"."
ANALYSIS = os.path.join(ROOT, "paired_sat_vat_independent_then_integrated_v1", "analysis")
STUDY_DIR = os.path.join(ROOT, "study")
OUT_DIR = os.path.join(STUDY_DIR, "generated_panels", "programs")
os.makedirs(OUT_DIR, exist_ok=True)
INK = "#0F172A"

# Order marker blocks by state, with shared states first.
MARKERS_Z = {
    "Adipocyte": [
        ("NRCAM/TBX15 neural-adhesion adipocyte", "NRCAM/TBX15 neural-adhesion", ["NRCAM", "TBX15", "GRIA4", "ABLIM3"]),
        ("IGF1/PCK1 metabolic adipocyte", "SAA1/SCD metabolic", ["SAA1", "SCD", "ADIPOQ-AS1"]),
        ("BTNL9/SLC27A2-EBF2/ALDH1A1 adipocyte", "BTNL9/SLC27A2-EBF2/ALDH1A1", ["BTNL9", "SLC27A2", "EBF2", "ALDH1A1"]),
        ("ATP1B3/CIDEA oxidative adipocyte", "ATP1B3/CIDEA oxidative", ["ATP1B3", "CIDEA", "PGAP1"]),
        ("DDB2/CDKN1A DNA-damage adipocyte", "DDB2/CDKN1A DNA-damage", ["DDB2", "CDKN1A", "ZMAT3", "PTCHD4"]),
        ("OSMR/MT stress adipocyte", "OSMR/MT stress", ["OSMR", "MT1E", "MT2A", "LBP"]),
        ("ACOT11-enriched adipocyte (provisional)", "ACOT11-enriched (provisional)", ["ACOT11", "ELN", "COL15A1"]),
        ("VAT-enriched adipocyte continuum", "VAT-enriched adipocyte", ["C6", "C7", "ISL1"]),
    ],
    "Stromal_ASC": [
        ("NTN1/ITGA11 ECM ASC", "NTN1/PIEZO2 ECM", ["NTN1", "PIEZO2", "ALPK2"]),
        ("CXCL14/SEMA3A adipogenic ASC", "CXCL14/SEMA3A adipogenic", ["CXCL14", "SEMA3A", "CD36"]),
        ("EPHA3/NRP1 guidance-associated ASC", "EPHA3/NRP1 guidance", ["EPHA3", "NRP1", "PTCH2"]),
        ("KIF21A/SOX6-CLDN1/IGFBP2 progenitor ASC", "KIF21A/SOX6-CLDN1/IGFBP2", ["KIF21A", "SOX6", "CLDN1", "IGFBP2"]),
        ("ADAMTS16/MFAP5 ASC", "ADAMTS16/MFAP5", ["ADAMTS16", "MFAP5", "PTH2R"]),
        ("FMO2 adipogenic ASC", "FMO2 adipogenic", ["FMO2", "FMO1", "LIFR"]),
        ("SFRP2/RORA-C7/LSAMP ECM stromal", "SFRP2/RORA-C7/LSAMP ECM", ["SFRP2", "RORA", "LSAMP"]),
        ("BMPER/IGF1-enriched stromal state", "BMPER/IGF1-enriched stromal", ["BMPER", "IGF1"]),
        ("Immediate-early activated ASC", "Immediate-early activated", ["FOS", "JUN", "EGR1"]),
        ("PLXNA4/VEGFC guidance-associated stromal", "PLXNA4/VEGFC guidance", ["PLXNA4", "VEGFC"]),
        ("HAS1/UGDH activated ASC (donor-skewed)", "HAS1/UGDH activated (donor-skewed)", ["HAS1", "UGDH"]),
        ("CNTN4/NTM neural-associated stromal (donor-skewed)", "CNTN4/NTM stromal (donor-skewed)", ["CNTN4", "NTM"]),
        ("CD248/MFAP4 perivascular stromal", "CD248/MFAP4 perivascular", ["CD248", "MFAP4", "IGFBP6"]),
        ("TNC/VCAN fibrotic stromal", "TNC/VCAN fibrotic", ["TNC", "VCAN", "COL3A1"]),
    ],
    "Myeloid_DC": [
        ("MAMDC2/F13A1 resident macrophage", "MAMDC2/F13A1 resident", ["MAMDC2", "F13A1", "MRC1"]),
        ("NR4A-responsive macrophage", "NR4A-responsive", ["NR4A1", "NAMPT"]),
        ("TIMD4/MARCO resident macrophage", "TIMD4/MARCO resident", ["TIMD4", "MARCO"]),
        ("Lipid-associated macrophage", "Lipid-associated", ["TREM2", "APOC1", "LPL"]),
        ("FCN1/VCAN monocyte", "FCN1/VCAN monocyte", ["FCN1", "VCAN"]),
        ("PLAC8 monocyte", "PLAC8 monocyte", ["PLAC8", "FCGR3A"]),
        ("CD1C/FCER1A cDC2", "CD1C/FCER1A cDC2", ["CD1C", "FCER1A"]),
        ("CLEC9A/XCR1 cDC1", "CLEC9A/XCR1 cDC1", ["CLEC9A", "XCR1"]),
        ("LAMP3/CCR7 migratory DC", "LAMP3/CCR7 migratory DC", ["LAMP3", "CCR7"]),
        ("Cycling myeloid/DC", "Cycling myeloid/DC", ["MKI67", "TOP2A"]),
        ("IFI44L/MX1 interferon-responsive macrophage", "IFI44L/MX1 interferon-responsive", ["IFI44L", "MX1"]),
        ("OLR1/NLRP3 inflammatory macrophage", "OLR1/NLRP3 inflammatory", ["OLR1", "NLRP3"]),
        ("GPNMB/HLA-II activated macrophage", "GPNMB/HLA-II activated", ["GPNMB", "HLA-DRA"]),
        ("ACSL1/NAMPT activated resident macrophage", "ACSL1/NAMPT activated resident", ["ACSL1"]),
        ("S100A8/S100A9 inflammatory macrophage", "S100A8/S100A9 inflammatory", ["S100A8", "S100A9"]),
        ("CSF3R/FCGR3B neutrophil", "CSF3R/FCGR3B neutrophil", ["CSF3R", "FCGR3B"]),
        ("ERG/THSD7A vascular-associated macrophage", "ERG/THSD7A vascular-associated", ["ERG", "THSD7A"]),
    ],
}


def render_zscore_fig2_dotplots():
    s97_dir = os.path.join(ANALYSIS, "72_stage97_postintegration_state_marker_validation_v1")
    cfg = [
        ("Adipocyte", "Adipocyte cross-state marker expression", "fig2b_adipocyte_zscore_dotplot", (9.6, 4.35), 0.34),
        ("Stromal_ASC", "Stromal/ASC cross-state marker expression", "fig2d_stromal_zscore_dotplot", (11.2, 5.40), 0.27),
        ("Myeloid_DC", "Myeloid/DC cross-state marker expression", "fig2f_myeloid_zscore_dotplot", (11.2, 5.90), 0.25),
    ]
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list(
        "nc_zscore", ["#CBD5E1", "#E2E8F0", "#F8EBE6", "#D97757", "#991B1B"]
    )

    for lin, title, stem, fsize, bot_margin in cfg:
        c1 = pd.read_csv(os.path.join(s97_dir, lin, "stage97_CAP_state_expression_summary_v1.csv.gz"))
        c2 = pd.read_csv(os.path.join(s97_dir, lin, "stage97_GSE176171_state_expression_summary_v1.csv.gz"))
        specs = MARKERS_Z[lin]
        raw_states = [s[0] for s in specs]
        disp_states = [s[1] for s in specs]
        genes = []
        for _, _, gs in specs:
            for g in gs:
                if g not in genes:
                    genes.append(g)

        c1_sub = c1[c1["gene"].isin(genes)].copy()
        c2_sub = c2[c2["gene"].isin(genes)].copy()
        c1_states = set(c1["unified_state"].unique())
        c2_states = set(c2["unified_state"].unique())

        fig = plt.figure(figsize=fsize)
        gs = GridSpec(1, 2, figure=fig, wspace=0.04, left=0.25, right=0.98, top=0.87, bottom=bot_margin)
        ax1 = fig.add_subplot(gs[0, 0])
        ax2 = fig.add_subplot(gs[0, 1], sharey=ax1)

        last_sc = None
        for ax, sub_df, present_states, coh_title in [
            (ax1, c1_sub, c1_states, "Cohort 1"),
            (ax2, c2_sub, c2_states, "Cohort 2"),
        ]:
            piv_p = sub_df.pivot(index="unified_state", columns="gene", values="pct_target")
            piv_m = sub_df.pivot(index="unified_state", columns="gene", values="mean_logexpr_target")

            # Standardize each gene across observed states within the cohort.
            avail_rows = [r for r in raw_states if r in piv_m.index]
            m_avail = piv_m.loc[avail_rows]
            g_mean = m_avail.mean(axis=0)
            g_sd = m_avail.std(axis=0, ddof=1).replace(0, 1.0)
            piv_z = (piv_m - g_mean).div(g_sd, axis=1).clip(-1.5, 2.2)

            xs, ys, szs, cls = [], [], [], []
            for yi, r_st in enumerate(raw_states):
                if r_st not in present_states:
                    for xi in range(len(genes)):
                        ax.add_patch(Rectangle((xi - 0.46, yi - 0.44), 0.92, 0.88, facecolor="#ECEFF3", edgecolor="white", lw=0.4, zorder=1))
                else:
                    for xi, g in enumerate(genes):
                        if (r_st in piv_p.index) and (g in piv_p.columns) and pd.notna(piv_p.loc[r_st, g]):
                            pct = float(piv_p.loc[r_st, g]) * 100.0
                            zval = float(piv_z.loc[r_st, g])
                            if pct > 0.0:
                                xs.append(xi); ys.append(yi)
                                szs.append(max(2.2, (pct / 100.0) * 84.0))
                                cls.append(zval)
                        else:
                            ax.add_patch(Rectangle((xi - 0.46, yi - 0.44), 0.92, 0.88, facecolor="#ECEFF3", edgecolor="white", lw=0.4, zorder=1))

            ax.grid(True, color="#F1F5F9", lw=0.45, zorder=0)
            last_sc = ax.scatter(xs, ys, s=szs, c=cls, cmap=cmap, vmin=-1.5, vmax=2.2, alpha=0.97,
                                 edgecolors="#475569", linewidths=0.22, zorder=3)
            ax.set_xlim(-0.6, len(genes) - 0.4); ax.set_ylim(-0.6, len(raw_states) - 0.4)
            ax.set_xticks(np.arange(len(genes)))
            ax.set_xticklabels(genes, rotation=60, ha="right", fontsize=7.5, fontweight="bold", style="italic", color=INK)
            ax.set_title(coh_title, fontsize=9.6, fontweight="bold", color=INK, pad=6,
                         bbox=dict(boxstyle="square,pad=0.22", facecolor="#F1F5F9", edgecolor="#CBD5E1", lw=0.6))
            ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
            ax.tick_params(length=2.5, color="#64748B")

        ax1.set_yticks(np.arange(len(disp_states)))
        ax1.set_yticklabels(disp_states, fontsize=8.0, fontweight="bold", color=INK)
        ax1.invert_yaxis()
        plt.setp(ax2.get_yticklabels(), visible=False)
        ax2.spines["left"].set_visible(False); ax2.tick_params(axis="y", length=0)

        cax = fig.add_axes([0.33, 0.068, 0.17, 0.022])
        cb = fig.colorbar(last_sc, cax=cax, orientation="horizontal", ticks=[-1, 0, 1, 2])
        cb.ax.tick_params(labelsize=7.0, pad=1.5)
        fig.text(0.415, 0.098, "Scaled mean expression (Z-score)", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color=INK)

        lax = fig.add_axes([0.59, 0.050, 0.28, 0.062])
        lax.set_xlim(0, 1); lax.set_ylim(0, 1); lax.axis("off")
        lax.text(0.0, 0.72, "Expressed (%)", fontsize=7.8, fontweight="bold", color=INK)
        for idx_s, p_ex in enumerate([25, 50, 75]):
            lax.scatter([0.08 + idx_s * 0.30], [0.24], s=max(2.2, (p_ex / 100.0) * 84.0), color="#64748B", edgecolors="#334155", linewidths=0.3)
            lax.text(0.14 + idx_s * 0.30, 0.24, f"{p_ex}%", va="center", fontsize=7.4, color=INK)

        fig.text(0.25, 0.012, "All measured state–gene pairs shown (raw UMI > 0); colour is gene-wise Z-score of mean log1p(CP10K) within cohort; grey = state absent.",
                 fontsize=6.9, color="#475569")
        fig.text(0.25, 0.945, title, fontsize=10.4, fontweight="bold", color=INK)
        fig.savefig(os.path.join(OUT_DIR, f"{stem}.png"), dpi=450, facecolor="white")
        fig.savefig(os.path.join(OUT_DIR, f"{stem}.svg"), facecolor="white")
        plt.close(fig)
        print(f"Saved {stem}.png")


if __name__ == "__main__":
    render_zscore_fig2_dotplots()
