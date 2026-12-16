"""Calculate donor-level marker scores, paired changes and adjusted P values for 19 programs."""
import os
import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from anndata.io import read_elem
from PIL import Image, ImageDraw, ImageFont
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Rectangle

plt.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["svg.fonttype"] = "none"

ROOT = r"."
ANALYSIS = os.path.join(ROOT, "paired_sat_vat_independent_then_integrated_v1", "analysis")
STUDY_DIR = os.path.join(ROOT, "study")
H5AD_PATH = os.path.join(ROOT, "SCP3116", "global_miranda_only_scp_lite.h5ad")
SCRATCH = r"./scratch"
RES_V1 = os.path.join(STUDY_DIR, "results", "fig6_cross_cohort_v1")
RES_V2 = os.path.join(STUDY_DIR, "results", "fig6_cross_cohort_v2")
OUT_DIR = os.path.join(STUDY_DIR, "generated_panels", "programs")
os.makedirs(RES_V2, exist_ok=True)
os.makedirs(OUT_DIR, exist_ok=True)

UP_COL = "#286895"
DN_COL = "#BE4841"
NS_COL = "#94A3B8"
INK = "#0F172A"
MUTED = "#64748B"
GRID = "#E2E8F0"
TEAL = "#247F78"
CORAL = "#BE5644"
BLUE = "#3B6B8C"


def save_fig(fig, stem, dpi=420):
    png = os.path.join(OUT_DIR, f"{stem}.png")
    svg = os.path.join(OUT_DIR, f"{stem}.svg")
    fig.savefig(png, dpi=dpi, bbox_inches="tight", facecolor="white", pad_inches=0.06)
    fig.savefig(svg, bbox_inches="tight", facecolor="white", pad_inches=0.06)
    plt.close(fig)
    print(f"Saved: {png}")


def exact_p(d):
    d = np.asarray(d, dtype=float)
    d = d[np.abs(d) > 1e-12]
    if not len(d):
        return 1.0
    def sums(x):
        s = np.array([0.0])
        for t in x:
            s = np.r_[s + t, s - t]
        return s
    a = sums(d[: len(d) // 2])
    b = np.sort(sums(d[len(d) // 2 :]))
    cut = abs(d.sum()) - 1e-12
    return float(((len(b) - np.searchsorted(b, cut - a, side="left")).sum() + np.searchsorted(b, -cut - a, side="right").sum()) / (len(a) * len(b)))


def bh(p):
    p = np.asarray(p, dtype=float)
    i = np.argsort(p)
    n = len(p)
    q = np.minimum.accumulate((p[i] * n / np.arange(1, n + 1))[::-1])[::-1]
    ans = np.empty(n)
    ans[i] = np.minimum(q, 1.0)
    return ans


def fmt_fdr(q):
    if pd.isna(q):
        return "n/a"
    if q < 0.0001:
        return f"{q:.1e}"
    if q < 0.01:
        return f"{q:.4f}"
    return f"{q:.2f}"


# PART 1: Recompute unified 19-program statistics across SCP2849 & SCP3116
def recompute_19_programs():
    panel_df = pd.read_csv(os.path.join(ANALYSIS, "78_stage102_scp2849_longitudinal_v1", "stage102_program_panel_v1.csv"))
    lin_map = {"Adipocyte": "Adipocytes", "Stromal_ASC": "APC", "Myeloid_DC": "Myeloid"}

    canonical_19 = {}
    for sid, grp in panel_df.groupby("state_id", sort=False):
        if sid in ("legacy_neural_adhesion", "legacy_PPARGC1A_RORB", "legacy_PCK1_MOGAT1", "legacy_NR4A_NAMPT"):
            continue
        lin = grp["lineage"].iloc[0]
        canonical_19[sid] = {"lineage": lin_map[lin], "lineage_std": lin, "genes": grp["gene"].tolist()}

    # Use the replicated marker pairs for ASC.011 and ADP.005.
    canonical_19["ASC.011"]["genes"] = ["NTN1", "PIEZO2"]
    canonical_19["ADP.005"]["genes"] = ["SAA1", "SCD"]
    canonical_19["NRCAM_TBX15"] = {"lineage": "Adipocytes", "lineage_std": "Adipocyte", "genes": ["NRCAM", "TBX15"]}
    assert len(canonical_19) == 19

    # 1A. SCP3116 streaming computation + 32x 1,000-UMI hypergeometric downsampling
    rngs = {k: np.random.default_rng(202688 + idx) for idx, k in enumerate(canonical_19)}
    chunks = {k: [] for k in canonical_19}

    with h5py.File(H5AD_PATH, "r") as h:
        obs = read_elem(h["obs"])
        var = read_elem(h["raw/var"])
        raw = h["raw/X"]
        needed = sorted({g for v in canonical_19.values() for g in v["genes"]})
        gmap = {g: int(var.index.get_loc(g)) for g in needed}
        pcols = {k: np.array([gmap[g] for g in v["genes"]], dtype=np.int64) for k, v in canonical_19.items()}
        ptr = raw["indptr"][:]
        feat = np.diff(ptr)
        cond_ok = obs["condition"].isin(["Obese", "Weightloss"]).to_numpy()
        ct_arr = obs["cell_type_level1"].astype(str).to_numpy()

        for start in range(0, len(obs), 2048):
            stop = min(start + 2048, len(obs))
            if not cond_ok[start:stop].any():
                continue
            a, b = ptr[start], ptr[stop]
            m = sparse.csr_matrix((raw["data"][a:b].astype(np.int32), raw["indices"][a:b], ptr[start : stop + 1] - a), shape=(stop - start, len(var)))
            umi = np.asarray(m.sum(axis=1)).ravel()
            fsub = feat[start:stop]
            for lin_lbl in ("Adipocytes", "APC", "Myeloid"):
                ix = np.flatnonzero(cond_ok[start:stop] & (ct_arr[start:stop] == lin_lbl))
                ix = ix[(umi[ix] >= 500) & (fsub[ix] >= 200)]
                if not len(ix):
                    continue
                base_meta = obs.iloc[start + ix][["donor_id", "condition"]].copy()
                uix = umi[ix]
                valid_1k = uix >= 1000
                for key, pinfo in canonical_19.items():
                    if pinfo["lineage"] != lin_lbl:
                        continue
                    counts = m[ix, :][:, pcols[key]].toarray()
                    vals = np.log1p(counts * (1e4 / uix[:, None]))
                    f = base_meta.copy()
                    f["program"] = vals.mean(axis=1)
                    depth_score = np.full(len(ix), np.nan)
                    if valid_1k.any():
                        x = counts[valid_1k].astype(np.int64)
                        libs = uix[valid_1k].astype(np.int64)
                        sc = np.zeros(len(x))
                        for _ in range(32):
                            rem = libs.copy()
                            drw = np.full(len(x), 1000, dtype=np.int64)
                            for gc in x.T:
                                smp = rngs[key].hypergeometric(gc, rem - gc, drw)
                                sc += np.log1p(smp * 10.0)
                                rem -= gc
                                drw -= smp
                        depth_score[valid_1k] = sc / (32.0 * len(pinfo["genes"]))
                    f["depth_program"] = depth_score
                    chunks[key].append(f)

    donor_frames_31 = []
    rows_31 = []
    for key, pinfo in canonical_19.items():
        cells = pd.concat(chunks[key], ignore_index=True)
        grp = cells.groupby(["donor_id", "condition"], observed=True)
        donor = grp[["program", "depth_program"]].mean()
        donor["lineage_n"] = grp.size()
        donor["depth_n"] = grp["depth_program"].count()
        donor = donor.reset_index()
        donor["state_id"] = key
        donor["lineage"] = pinfo["lineage_std"]
        donor_frames_31.append(donor)

        elig = donor[donor["lineage_n"] >= 20]
        piv = elig.pivot(index="donor_id", columns="condition", values="program").reindex(columns=["Obese", "Weightloss"]).dropna()
        diff = piv["Weightloss"] - piv["Obese"]

        elig_d = donor[donor["depth_n"] >= 20]
        piv_d = elig_d.pivot(index="donor_id", columns="condition", values="depth_program").reindex(columns=["Obese", "Weightloss"]).dropna()
        diff_d = piv_d["Weightloss"] - piv_d["Obese"]

        rows_31.append({
            "state_id": key,
            "lineage": pinfo["lineage_std"],
            "genes": "/".join(pinfo["genes"]),
            "SCP3116_pairs": len(diff),
            "SCP3116_pre": float(piv["Obese"].mean()),
            "SCP3116_post": float(piv["Weightloss"].mean()),
            "SCP3116_delta": float(diff.mean()),
            "SCP3116_up": int((diff > 0).sum()),
            "SCP3116_down": int((diff < 0).sum()),
            "SCP3116_p": exact_p(diff.to_numpy()),
            "SCP3116_depth_p": exact_p(diff_d.to_numpy()),
        })

    df31_don = pd.concat(donor_frames_31, ignore_index=True)
    df31_don.to_csv(os.path.join(RES_V2, "scp3116_all19_programs_by_donor_v2.csv"), index=False)
    df31_res = pd.DataFrame(rows_31)
    df31_res["SCP3116_FDR19"] = bh(df31_res["SCP3116_p"].to_numpy())

    # 1B. SCP2849: combine Stage 102 donor_visit for 16 unchanged programs + R-exported exact counts for ASC.011, ADP.005 + Stage 82 NRCAM_TBX15
    s102_don = pd.read_csv(os.path.join(ANALYSIS, "78_stage102_scp2849_longitudinal_v1", "stage102_program_by_donor_visit_v1.csv"))
    r_new = pd.read_csv(os.path.join(SCRATCH, "scp2849_new_programs_donor_visit.csv"))
    # Also get 2-gene NRCAM_TBX15 in SCP2849 from followup_neural_SCP2849 or Stage 82
    s82_path = os.path.join(ANALYSIS, "82_scp2849_nrcam_tbx15_2gene_program_v1")
    nrcam28_files = []
    for root_d, _, files in os.walk(ANALYSIS):
        for f in files:
            if ("nrcam" in f.lower() or "neural_program" in f.lower() or "followup_neural" in f.lower()) and f.endswith(".csv"):
                nrcam28_files.append(os.path.join(root_d, f))

    # Build unified SCP2849 donor-visit table for all 19 programs
    don28_list = []
    for sid in canonical_19:
        if sid == "ASC.011":
            sub = r_new[r_new["program"] == "NTN1_PIEZO2"].copy()
            sub["state_id"] = "ASC.011"
            sub["lineage"] = "Stromal_ASC"
            sub = sub.rename(columns={"n": "lineage_n"})[["state_id", "donor", "visit", "value", "lineage", "lineage_n"]]
            don28_list.append(sub)
        elif sid == "ADP.005":
            sub = r_new[r_new["program"] == "SAA1_SCD"].copy()
            sub["state_id"] = "ADP.005"
            sub["lineage"] = "Adipocyte"
            sub = sub.rename(columns={"n": "lineage_n"})[["state_id", "donor", "visit", "value", "lineage", "lineage_n"]]
            don28_list.append(sub)
        elif sid == "NRCAM_TBX15":
            sub = r_new[r_new["program"] == "NRCAM_TBX15"].copy()
            sub["state_id"] = "NRCAM_TBX15"
            sub["lineage"] = "Adipocyte"
            sub = sub.rename(columns={"n": "lineage_n"})[["state_id", "donor", "visit", "value", "lineage", "lineage_n"]]
            don28_list.append(sub)
        else:
            sub = s102_don[s102_don["state_id"] == sid][["state_id", "donor", "visit", "value", "lineage", "lineage_n"]].copy()
            don28_list.append(sub)

    df28_don = pd.concat(don28_list, ignore_index=True)
    df28_don.to_csv(os.path.join(RES_V2, "scp2849_all19_programs_by_donor_visit_v2.csv"), index=False)

    # Adjust the 57 visit comparisons and the 19 primary contrasts separately.
    rows_28_all = []
    for sid in canonical_19:
        sub = df28_don[(df28_don["state_id"] == sid) & (df28_don["lineage_n"] >= 20)]
        piv = sub.pivot(index="donor", columns="visit", values="value")[["visit1", "visit2", "visit3"]].dropna()
        for c_name, v_a, v_b in [("V2_vs_V1", "visit1", "visit2"), ("V3_vs_V2", "visit2", "visit3"), ("V3_vs_V1", "visit1", "visit3")]:
            diff = piv[v_b] - piv[v_a]
            rows_28_all.append({
                "state_id": sid,
                "contrast": c_name,
                "pairs": len(diff),
                "mean_a": float(piv[v_a].mean()),
                "mean_b": float(piv[v_b].mean()),
                "delta": float(diff.mean()),
                "up": int((diff > 0).sum()),
                "down": int((diff < 0).sum()),
                "p": exact_p(diff.to_numpy()),
            })
    df28_all = pd.DataFrame(rows_28_all)
    df28_all["FDR57"] = bh(df28_all["p"].to_numpy())
    v3v1 = df28_all[df28_all["contrast"] == "V3_vs_V1"].copy().reset_index(drop=True)
    v3v1["SCP2849_FDR19"] = bh(v3v1["p"].to_numpy())
    v3v1 = v3v1.rename(columns={
        "pairs": "SCP2849_pairs", "mean_a": "SCP2849_V1", "mean_b": "SCP2849_V3",
        "delta": "SCP2849_delta", "up": "SCP2849_up", "down": "SCP2849_down",
        "p": "SCP2849_p", "FDR57": "SCP2849_FDR57"
    }).drop(columns=["contrast"])

    comp = pd.merge(df31_res, v3v1, on="state_id")
    comp.to_csv(os.path.join(RES_V2, "cross_cohort_19_programs_comparison_v2.csv"), index=False)
    print("=== Updated 19-Program Cross-Cohort Comparison (v2) ===")
    print(comp[["state_id", "genes", "SCP2849_delta", "SCP2849_up", "SCP2849_FDR19", "SCP2849_FDR57", "SCP3116_delta", "SCP3116_up", "SCP3116_FDR19", "SCP3116_depth_p"]].to_string(index=False))
    return comp, df28_don, df31_don


# PART 2: Unmasked Full-Expression Dotplots for Fig. 2b, 2d, 2f (Stage 97 Raw UMIs)
MARKERS_V8 = {
    "Adipocyte": [
        ("VAT-enriched adipocyte continuum", "VAT-enriched adipocyte", ["MARCO", "ISL1", "C7", "C6"]),
        ("OSMR/MT stress adipocyte", "OSMR/MT stress", ["LBP", "MT2A", "MT1E", "OSMR"]),
        ("NRCAM/TBX15 neural-adhesion adipocyte", "NRCAM/TBX15 neural-adhesion", ["ABLIM3", "GRIA4", "TBX15", "NRCAM"]),
        ("IGF1/PCK1 metabolic adipocyte", "SAA1/SCD metabolic", ["SAA1", "SCD", "ADIPOQ-AS1", "G0S2"]),
        ("DDB2/CDKN1A DNA-damage adipocyte", "DDB2/CDKN1A DNA-damage", ["PTCHD4", "ZMAT3", "CDKN1A", "DDB2"]),
        ("BTNL9/SLC27A2-EBF2/ALDH1A1 adipocyte", "BTNL9/SLC27A2-EBF2/ALDH1A1", ["ALDH1A1", "EBF2", "SLC27A2", "BTNL9"]),
        ("ATP1B3/CIDEA oxidative adipocyte", "ATP1B3/CIDEA oxidative", ["PGAP1", "CIDEA", "ATP1B3"]),
        ("ACOT11-enriched adipocyte (provisional)", "ACOT11-enriched (provisional)", ["COL15A1", "ELN", "ACOT11"]),
    ],
    "Stromal_ASC": [
        ("TNC/VCAN fibrotic stromal", "TNC/VCAN fibrotic", ["COL3A1", "VCAN", "TNC"]),
        ("SFRP2/RORA-C7/LSAMP ECM stromal", "SFRP2/RORA-C7/LSAMP ECM", ["LSAMP", "RORA", "SFRP2"]),
        ("PLXNA4/VEGFC guidance-associated stromal", "PLXNA4/VEGFC guidance", ["VEGFC", "PLXNA4"]),
        ("NTN1/ITGA11 ECM ASC", "NTN1/PIEZO2 ECM", ["NTN1", "PIEZO2", "ALPK2"]),
        ("KIF21A/SOX6-CLDN1/IGFBP2 progenitor ASC", "KIF21A/SOX6-CLDN1/IGFBP2", ["IGFBP2", "CLDN1", "SOX6", "KIF21A"]),
        ("Immediate-early activated ASC", "Immediate-early activated", ["EGR1", "JUN", "FOS"]),
        ("HAS1/UGDH activated ASC (donor-skewed)", "HAS1/UGDH activated (donor-skewed)", ["UGDH", "HAS1"]),
        ("FMO2 adipogenic ASC", "FMO2 adipogenic", ["LIFR", "FMO1", "FMO2"]),
        ("EPHA3/NRP1 guidance-associated ASC", "EPHA3/NRP1 guidance", ["PTCH2", "NRP1", "EPHA3"]),
        ("CXCL14/SEMA3A adipogenic ASC", "CXCL14/SEMA3A adipogenic", ["CD36", "SEMA3A", "CXCL14"]),
        ("CNTN4/NTM neural-associated stromal (donor-skewed)", "CNTN4/NTM stromal (donor-skewed)", ["NTM", "CNTN4"]),
        ("CD248/MFAP4 perivascular stromal", "CD248/MFAP4 perivascular", ["IGFBP6", "MFAP4", "CD248"]),
        ("BMPER/IGF1-enriched stromal state", "BMPER/IGF1-enriched stromal", ["COL15A1", "IGF1", "BMPER"]),
        ("ADAMTS16/MFAP5 ASC", "ADAMTS16/MFAP5", ["PTH2R", "MFAP5", "ADAMTS16"]),
    ],
    "Myeloid_DC": [
        ("TIMD4/MARCO resident macrophage", "TIMD4/MARCO resident", ["MARCO", "TIMD4"]),
        ("S100A8/S100A9 inflammatory macrophage", "S100A8/S100A9 inflammatory", ["S100A9", "S100A8"]),
        ("PLAC8 monocyte", "PLAC8 monocyte", ["FCGR3A", "PLAC8"]),
        ("OLR1/NLRP3 inflammatory macrophage", "OLR1/NLRP3 inflammatory", ["NLRP3", "OLR1"]),
        ("NR4A-responsive macrophage", "NR4A-responsive", ["NAMPT", "NR4A1"]),
        ("MAMDC2/F13A1 resident macrophage", "MAMDC2/F13A1 resident", ["MRC1", "F13A1", "MAMDC2"]),
        ("Lipid-associated macrophage", "Lipid-associated", ["LPL", "TREM2", "APOC1"]),
        ("LAMP3/CCR7 migratory DC", "LAMP3/CCR7 migratory DC", ["CCR7", "LAMP3"]),
        ("IFI44L/MX1 interferon-responsive macrophage", "IFI44L/MX1 interferon-responsive", ["MX1", "IFI44L"]),
        ("GPNMB/HLA-II activated macrophage", "GPNMB/HLA-II activated", ["HLA-DRA", "GPNMB"]),
        ("FCN1/VCAN monocyte", "FCN1/VCAN monocyte", ["VCAN", "FCN1"]),
        ("ERG/THSD7A vascular-associated macrophage", "ERG/THSD7A vascular-associated", ["THSD7A", "ERG"]),
        ("Cycling myeloid/DC", "Cycling myeloid/DC", ["TOP2A", "MKI67"]),
        ("CSF3R/FCGR3B neutrophil", "CSF3R/FCGR3B neutrophil", ["FCGR3B", "CSF3R"]),
        ("CLEC9A/XCR1 cDC1", "CLEC9A/XCR1 cDC1", ["XCR1", "CLEC9A"]),
        ("CD1C/FCER1A cDC2", "CD1C/FCER1A cDC2", ["FCER1A", "CD1C"]),
        ("ACSL1/NAMPT activated resident macrophage", "ACSL1/NAMPT activated resident", ["ACSL1"]),
    ],
}


def make_unmasked_fig2_dotplots():
    s97_dir = os.path.join(ANALYSIS, "72_stage97_postintegration_state_marker_validation_v1")
    cfg = [
        ("Adipocyte", "Adipocyte full cross-state marker expression", "fig2b_adipocyte_unmasked_dotplot", (9.6, 3.8), 2.6),
        ("Stromal_ASC", "Stromal/ASC full cross-state marker expression", "fig2d_stromal_unmasked_dotplot", (11.2, 4.9), 4.0),
        ("Myeloid_DC", "Myeloid/DC full cross-state marker expression", "fig2f_myeloid_unmasked_dotplot", (11.2, 5.4), 4.0),
    ]
    for lin, title, stem, fsize, vmax in cfg:
        c1 = pd.read_csv(os.path.join(s97_dir, lin, "stage97_CAP_state_expression_summary_v1.csv.gz"))
        c2 = pd.read_csv(os.path.join(s97_dir, lin, "stage97_GSE176171_state_expression_summary_v1.csv.gz"))

        specs = MARKERS_V8[lin]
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
        gs = GridSpec(1, 2, figure=fig, wspace=0.04)
        ax1 = fig.add_subplot(gs[0, 0])
        ax2 = fig.add_subplot(gs[0, 1], sharey=ax1)

        cmap = matplotlib.colors.LinearSegmentedColormap.from_list("raw_red", ["#ECECEC", "#D98A82", "#9E2A2B"])
        last_sc = None
        for ax, sub_df, present_states, coh_title in [
            (ax1, c1_sub, c1_states, "Cohort 1"),
            (ax2, c2_sub, c2_states, "Cohort 2"),
        ]:
            piv_p = sub_df.pivot(index="unified_state", columns="gene", values="pct_target")
            piv_m = sub_df.pivot(index="unified_state", columns="gene", values="mean_logexpr_target")

            # Grey tiles denote states absent from this cohort.
            xs, ys, szs, cls = [], [], [], []
            for yi, r_st in enumerate(raw_states):
                if r_st not in present_states:
                    for xi in range(len(genes)):
                        ax.add_patch(Rectangle((xi - 0.46, yi - 0.44), 0.92, 0.88, facecolor="#E2E5E9", edgecolor="white", lw=0.4, zorder=1))
                else:
                    for xi, g in enumerate(genes):
                        if (r_st in piv_p.index) and (g in piv_p.columns) and pd.notna(piv_p.loc[r_st, g]):
                            pct = float(piv_p.loc[r_st, g]) * 100.0
                            val = min(vmax, float(piv_m.loc[r_st, g]))
                            if pct > 0.0:
                                xs.append(xi)
                                ys.append(yi)
                                szs.append(max(2.0, (pct / 100.0) * 82.0))
                                cls.append(val)
                        else:
                            ax.add_patch(Rectangle((xi - 0.46, yi - 0.44), 0.92, 0.88, facecolor="#E2E5E9", edgecolor="white", lw=0.4, zorder=1))

            last_sc = ax.scatter(xs, ys, s=szs, c=cls, cmap=cmap, vmin=0.0, vmax=vmax, alpha=0.96, edgecolors="none", zorder=3)
            ax.set_xlim(-0.6, len(genes) - 0.4)
            ax.set_ylim(-0.6, len(raw_states) - 0.4)
            ax.set_xticks(np.arange(len(genes)))
            ax.set_xticklabels(genes, rotation=60, ha="right", fontsize=7.6, fontweight="bold", color=INK)
            ax.set_title(coh_title, fontsize=9.8, fontweight="bold", color=INK, pad=6,
                         bbox=dict(boxstyle="square,pad=0.25", facecolor="#F1F5F9", edgecolor="#CBD5E1", lw=0.6))
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            ax.tick_params(length=2.5, color="#64748B")

        ax1.set_yticks(np.arange(len(disp_states)))
        ax1.set_yticklabels(disp_states, fontsize=8.0, fontweight="bold", color=INK)
        ax1.invert_yaxis()
        plt.setp(ax2.get_yticklabels(), visible=False)
        ax2.spines["left"].set_visible(False)
        ax2.tick_params(axis="y", length=0)

        # Shared colorbar & dot-size legend + grey explanation at bottom
        cax = fig.add_axes([0.38, -0.08, 0.14, 0.028])
        cb = fig.colorbar(last_sc, cax=cax, orientation="horizontal")
        cb.set_label("Mean log1p(CP10K)", fontsize=7.8, fontweight="bold")
        cb.ax.tick_params(labelsize=7.2)

        lax = fig.add_axes([0.56, -0.10, 0.28, 0.06])
        lax.axis("off")
        lax.text(0.0, 0.78, "Expressed (%)", fontsize=7.8, fontweight="bold", color=INK)
        for idx_s, p_ex in enumerate([25, 50, 75]):
            lax.scatter([0.08 + idx_s * 0.28], [0.28], s=max(2.0, (p_ex / 100.0) * 82.0), color="#475569")
            lax.text(0.13 + idx_s * 0.28, 0.28, f"{p_ex}%", va="center", fontsize=7.4, color=INK)

        fig.text(0.14, -0.11, "All measured state–gene pairs shown (raw UMI > 0); grey boxes indicate states absent in that cohort.",
                 fontsize=7.2, color="#475569")
        fig.suptitle(title, x=0.14, y=1.02, ha="left", fontsize=10.6, fontweight="bold", color=INK)
        save_fig(fig, stem, dpi=450)


# PART 3: Regenerate Fig. 3b-e, Fig. 6d-e, Fig. 7a-f, Supp. Fig. 9b,f,g, 10, 11b, 12c-h
def make_fig3_bcde_v8():
    dict_df = pd.read_csv(os.path.join(ANALYSIS, r"76_stage100_adipose_reference_v1\stage100_state_dictionary_v1.csv"))
    sub = dict_df.dropna(subset=["CAP_median_VAT_minus_SAT_fraction", "GSE176171_median_VAT_minus_SAT_fraction"]).copy()

    fig, ax = plt.subplots(figsize=(6.5, 4.9))
    ax.axhline(0, color=MUTED, lw=1.0, ls="--", zorder=1)
    ax.axvline(0, color=MUTED, lw=1.0, ls="--", zorder=1)
    lin_colors = {"Adipocyte": "#D97706", "Stromal_ASC": "#2563EB", "Myeloid_DC": "#059669"}
    for lin, grp in sub.groupby("lineage"):
        ax.scatter(
            grp["CAP_median_VAT_minus_SAT_fraction"] * 100,
            grp["GSE176171_median_VAT_minus_SAT_fraction"] * 100,
            s=62, color=lin_colors.get(lin, BLUE), alpha=0.88, edgecolors="white", linewidth=0.8,
            label=lin.replace("_", "/"), zorder=3
        )

    highlights = {
        "ADP.006": ("NRCAM/TBX15", (14, 14)),
        "ASC.011": ("NTN1/PIEZO2", (-82, 16)),
        "ASC.005": ("CXCL14/SEMA3A", (-88, -18)),
        "ADP.005": ("SAA1/SCD", (14, -8)),
        "ADP.003": ("BTNL9/EBF2", (-102, 0)),
        "ADP.002": ("ATP1B3/CIDEA", (16, 1)),
        "MYE.012": ("MAMDC2/F13A1", (-128, -2)),
        "MYE.017": ("TIMD4/MARCO", (-102, -8)),
        "MYE.011": ("LAM", (12, -16)),
    }
    for sid, (lbl, offset) in highlights.items():
        row = sub[sub["state_id"] == sid]
        if len(row) == 1:
            x = float(row["CAP_median_VAT_minus_SAT_fraction"].iloc[0]) * 100
            y = float(row["GSE176171_median_VAT_minus_SAT_fraction"].iloc[0]) * 100
            is_focal = sid in {"ASC.011", "ADP.006", "ADP.005"}
            if is_focal:
                ax.scatter([x], [y], s=120, facecolors="none", edgecolors="#DC2626", linewidth=1.8, zorder=4)
            ax.annotate(lbl, (x, y), xytext=offset, textcoords="offset points",
                        fontsize=8.0, fontweight="bold" if is_focal else "normal",
                        color="#B91C1C" if is_focal else INK,
                        arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.65))

    ax.text(-102, -62, "SAT-enriched\nin both cohorts", fontsize=8.4, color=TEAL, fontweight="bold")
    ax.text(18, 49, "VAT-enriched\nin both cohorts", fontsize=8.4, color=CORAL, fontweight="bold")
    ax.set_xlim(-108, 60); ax.set_ylim(-106, 62)
    ax.set_xlabel("Cohort 1 paired median (VAT - SAT, % of lineage)", fontsize=9.5, fontweight="bold", color=INK)
    ax.set_ylabel("Cohort 2 paired median (VAT - SAT, % of lineage)", fontsize=9.5, fontweight="bold", color=INK)
    ax.set_title("Cross-cohort paired depot shift concordance", fontsize=10.4, fontweight="bold", color=INK, pad=8)
    ax.grid(True, color=GRID, lw=0.6, zorder=0)
    ax.legend(frameon=True, facecolor="white", edgecolor=GRID, fontsize=8.2, loc="upper left")
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    save_fig(fig, "fig3b_cross_cohort_depot_concordance_v8")

    # Fig 3c-e triptych from stage100_paired_depot_fractions_descriptive_v1.csv
    p_df = pd.read_csv(os.path.join(ANALYSIS, r"76_stage100_adipose_reference_v1\stage100_paired_depot_fractions_descriptive_v1.csv"))
    fig, axes = plt.subplots(1, 3, figsize=(10.2, 3.35))
    specs = [
        ("ASC.011", "NTN1/PIEZO2 ECM ASC", "SAT > VAT: 7/7 / 10/10"),
        ("ADP.006", "NRCAM/TBX15 neural-adhesion", "SAT > VAT: 7/7 / 10/10"),
        ("ADP.005", "SAA1/SCD metabolic adipocyte", "VAT > SAT: 7/7 / 8/10"),
    ]
    c_cols = {"CAP": "#255F85", "GSE176171": "#8C518B"}
    c_ls = {"CAP": "-", "GSE176171": "--"}
    for idx_ax, (ax, (sid, ttl, badge)) in enumerate(zip(axes, specs)):
        sub_p = p_df[p_df["state_id"] == sid]
        for coh in ["CAP", "GSE176171"]:
            g = sub_p[sub_p["cohort"] == coh]
            for _, r in g.iterrows():
                ax.plot([0, 1], [r["SAT_fraction"] * 100, r["VAT_fraction"] * 100], "o-",
                        color=c_cols[coh], alpha=0.38, lw=0.85, markersize=3.2)
            ax.plot([0, 1], [g["SAT_fraction"].mean() * 100, g["VAT_fraction"].mean() * 100],
                    linestyle=c_ls[coh], color=c_cols[coh], lw=2.3,
                    label="Cohort 1" if coh == "CAP" else "Cohort 2")
        ax.set_xticks([0, 1], ["SAT", "VAT"], fontsize=9.2, fontweight="bold")
        if idx_ax == 0:
            ax.set_ylabel("Fraction of lineage nuclei (%)", fontsize=9.0, fontweight="bold")
        ax.set_title(ttl, fontsize=9.6, fontweight="bold", color=INK, pad=8)
        ax.text(0.97, 0.96, badge, transform=ax.transAxes, ha="right", va="top", fontsize=7.8, fontweight="bold",
                bbox=dict(facecolor="white", edgecolor="#CBD5E1", pad=2.2))
        ax.margins(x=0.18, y=0.14)
        ax.set_ylim(bottom=-1.5)
        ax.grid(axis="y", color=GRID, lw=0.6)
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    axes[1].legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=2, frameon=False, fontsize=8.8)
    fig.subplots_adjust(wspace=0.24, bottom=0.20)
    save_fig(fig, "fig3cde_paired_focal_triptych_v8")


def make_fig6_fig7_supp12_v8(comp_prog, df28_don, df31_don):
    # 1. Fig 6d-e: Shared accepted composition with updated names
    comp_state = pd.read_csv(os.path.join(RES_V1, "cross_cohort_state_composition_comparison_v1.csv")).set_index("state_id")
    ordered_states = [
        ("MYE.012", "MAMDC2/F13A1 resident Mac"),
        ("MYE.013", "NR4A-responsive macrophage"),
        ("MYE.011", "Lipid-associated macrophage"),
        ("ASC.011", "NTN1/PIEZO2 ECM ASC"),
        ("ASC.005", "CXCL14/SEMA3A adipogenic ASC"),
        ("ADP.005", "SAA1/SCD metabolic adipocyte"),
        ("ADP.003", "BTNL9/SLC27A2 adipocyte"),
        ("ADP.002", "ATP1B3/CIDEA oxidative adipocyte"),
        ("ADP.006", "NRCAM/TBX15 neural-adhesion"),
    ]
    fig = plt.figure(figsize=(10.2, 3.85))
    gs = GridSpec(1, 2, figure=fig, wspace=0.28)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1], sharey=ax1)
    y_pos = np.arange(len(ordered_states))

    for ax, d_col, q_col, title in [
        (ax1, "SCP2849_acc20_delta_pp", "SCP2849_acc20_FDR", "SCP2849  |  V3 vs V1 (n = 14)"),
        (ax2, "SCP3116_acc20_delta_pp", "SCP3116_acc20_FDR", "SCP3116  |  Post vs pre-WL (n = 14–20)"),
    ]:
        ax.axvline(0, color="#475569", lw=1.0, zorder=1)
        ax.grid(axis="x", color=GRID, lw=0.65, zorder=0)
        ax.axhline(2.5, color="#CBD5E1", lw=0.85, ls="--", zorder=1)
        ax.axhline(4.5, color="#CBD5E1", lw=0.85, ls="--", zorder=1)
        for y, (sid, _) in enumerate(ordered_states):
            row = comp_state.loc[sid]
            val = float(row[d_col]); q = float(row[q_col])
            sig = (not np.isnan(q)) and (q < 0.05)
            col = (UP_COL if val > 0 else DN_COL) if sig else NS_COL
            ax.hlines(y, 0, val, color=col, linewidth=2.4 if sig else 1.5, alpha=1.0 if sig else 0.75, zorder=3)
            ax.scatter([val], [y], s=52 if sig else 36, facecolors=col if sig else "white", edgecolors=col, linewidths=1.6, zorder=4)
            ax.text(1.025, y, fmt_fdr(q), transform=ax.get_yaxis_transform(), va="center", ha="left", fontsize=8.4,
                    fontweight="bold" if sig else "normal", color=INK if sig else "#64748B")
        ax.text(1.025, 1.03, "FDR", transform=ax.transAxes, fontsize=8.5, fontweight="bold", color=INK)
        ax.set_xlim(-52, 52); ax.set_xticks([-45, -30, -15, 0, 15, 30, 45])
        ax.tick_params(axis="x", labelsize=8.5)
        ax.set_xlabel("Mean paired shift within mapped nuclei (pp)", fontsize=8.8, fontweight="bold", color=INK)
        ax.set_title(title, loc="left", fontsize=10.2, fontweight="bold", color=INK, pad=10)
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

    ax1.set_yticks(y_pos)
    ax1.set_yticklabels([lbl for _, lbl in ordered_states], fontsize=8.9, fontweight="bold", color=INK)
    ax1.set_ylim(-0.55, len(ordered_states) - 0.45); ax1.invert_yaxis()
    plt.setp(ax2.get_yticklabels(), visible=False)
    ax2.scatter([], [], s=48, facecolors=UP_COL, edgecolors=UP_COL, label="Significant increase (FDR < 0.05)")
    ax2.scatter([], [], s=48, facecolors=DN_COL, edgecolors=DN_COL, label="Significant decrease (FDR < 0.05)")
    ax2.scatter([], [], s=36, facecolors="white", edgecolors=NS_COL, linewidths=1.6, label="Not significant (FDR >= 0.05)")
    ax2.legend(loc="lower right", bbox_to_anchor=(1.15, -0.30), ncol=3, fontsize=7.8, frameon=False)
    fig.subplots_adjust(left=0.25, right=0.92, top=0.88, bottom=0.20)
    save_fig(fig, "fig6de_shared_accepted_composition_v8")

    # Compare paired program scores across cohorts.
    p_comp = comp_prog.set_index("state_id")

    def render_dual_card(sid, suptitle, stem, fsize=(5.2, 2.85)):
        st = p_comp.loc[sid]
        sub28 = df28_don[(df28_don["state_id"] == sid) & (df28_don["lineage_n"] >= 20)]
        piv28 = sub28.pivot(index="donor", columns="visit", values="value")[["visit1", "visit2", "visit3"]].dropna()
        sub31 = df31_don[(df31_don["state_id"] == sid) & (df31_don["lineage_n"] >= 20)]
        piv31 = sub31.pivot(index="donor_id", columns="condition", values="program")[["Obese", "Weightloss"]].dropna()

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=fsize, gridspec_kw={"width_ratios": [1.15, 1.0]})
        c28 = (UP_COL if st["SCP2849_delta"] > 0 else DN_COL) if st["SCP2849_FDR19"] < 0.05 else "#64748B"
        for vals in piv28.to_numpy():
            ax1.plot([0, 1, 2], vals, "o-", color="#8298A4", alpha=0.46, markersize=2.7, lw=0.75)
        ax1.plot([0, 1, 2], piv28.mean(), "-D", color=c28, lw=2.1, markersize=4.8)
        ax1.set_xticks([0, 1, 2], ["V1\nBase", "V2\nSurg", "V3\n~2yr"], fontsize=7.6, fontweight="bold")
        ax1.set_ylabel("Program score (log1p CP10K)", fontsize=7.8, fontweight="bold")
        ax1.set_title(f"SCP2849 (n = {len(piv28)})\nV3 vs V1 FDR = {fmt_fdr(st['SCP2849_FDR19'])}", fontsize=8.0, fontweight="bold", pad=4)
        ax1.margins(x=0.16, y=0.20); ax1.grid(axis="y", color="#E5EBEF", lw=0.65)
        ax1.spines["top"].set_visible(False); ax1.spines["right"].set_visible(False)
        ax1.tick_params(axis="y", labelsize=7.6)

        c31 = (UP_COL if st["SCP3116_delta"] > 0 else DN_COL) if st["SCP3116_FDR19"] < 0.05 else "#64748B"
        for vals in piv31.to_numpy():
            ax2.plot([0, 1], vals, "o-", color="#8298A4", alpha=0.46, markersize=2.7, lw=0.75)
        ax2.plot([0, 1], piv31.mean(), "-D", color=c31, lw=2.1, markersize=4.8)
        ax2.set_xticks([0, 1], ["Pre-\nWL", "Post-\nWL"], fontsize=7.6, fontweight="bold")
        n_dir = int(st["SCP3116_down"]) if st["SCP3116_delta"] < 0 else int(st["SCP3116_up"])
        dir_w = "down" if st["SCP3116_delta"] < 0 else "up"
        ax2.set_title(f"SCP3116 ({n_dir}/{len(piv31)} {dir_w})\nFDR = {fmt_fdr(st['SCP3116_FDR19'])}", fontsize=8.0, fontweight="bold", pad=4)
        ax2.margins(x=0.22, y=0.20); ax2.grid(axis="y", color="#E5EBEF", lw=0.65)
        ax2.spines["top"].set_visible(False); ax2.spines["right"].set_visible(False)
        ax2.tick_params(axis="y", labelsize=7.6)

        fig.suptitle(suptitle, fontsize=9.0, fontweight="bold", color=INK, y=1.02)
        fig.tight_layout(w_pad=0.8)
        save_fig(fig, stem)

    render_dual_card("MYE.013", "NR4A-responsive macrophage program (NR4A1 / NAMPT)", "fig7a_nr4a_dual_v8")
    render_dual_card("ADP.004", "DNA-damage/stress adipocyte program (DDB2 / CDKN1A / ZMAT3)", "fig7b_ddb2_dual_v8")

    # Single-cohort SCP3116 cards for Fig 7c-e AND SCP2849 cards for Supp 12f-h
    for sid, ttl, stem31, stem28 in [
        ("ASC.011", "NTN1/PIEZO2 ECM ASC\n(NTN1 / PIEZO2)", "fig7c_scp3116_ntn1_piezo2", "supp12f_scp2849_ntn1_piezo2"),
        ("NRCAM_TBX15", "Neural-adhesion adipocyte\n(NRCAM / TBX15)", "fig7d_scp3116_nrcam_tbx15", "supp12g_scp2849_nrcam_tbx15"),
        ("ADP.005", "SAA1/SCD metabolic adipocyte\n(SAA1 / SCD)", "fig7e_scp3116_saa1_scd", "supp12h_scp2849_saa1_scd"),
    ]:
        st = p_comp.loc[sid]
        # SCP3116
        sub31 = df31_don[(df31_don["state_id"] == sid) & (df31_don["lineage_n"] >= 20)]
        piv31 = sub31.pivot(index="donor_id", columns="condition", values="program")[["Obese", "Weightloss"]].dropna()
        fig, ax = plt.subplots(figsize=(3.35, 2.95))
        for vals in piv31.to_numpy():
            ax.plot([0, 1], vals, "o-", color="#8298A4", alpha=0.50, markersize=3.2, lw=0.8)
        col31 = (UP_COL if st["SCP3116_delta"] > 0 else DN_COL) if st["SCP3116_FDR19"] < 0.05 else "#475569"
        ax.plot([0, 1], piv31.mean(), "-D", color=col31, lw=2.2, markersize=5.4)
        ax.set_xticks([0, 1], ["Before\nweight loss", "After\nweight loss"], fontsize=8.3, fontweight="bold")
        ax.set_ylabel("Program score (log1p CP10K)", fontsize=8.3, fontweight="bold")
        ax.set_title(ttl, fontsize=9.2, fontweight="bold", color=INK, pad=7)
        ax.text(0.97, 0.97, f"n = {len(piv31)}; FDR = {fmt_fdr(st['SCP3116_FDR19'])}",
                transform=ax.transAxes, ha="right", va="top", fontsize=8.1, fontweight="bold",
                bbox={"facecolor": "white", "edgecolor": "#D3DDE2", "pad": 2.2})
        ax.margins(x=0.20, y=0.22); ax.grid(axis="y", color="#E5EBEF", lw=0.68)
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
        fig.tight_layout()
        save_fig(fig, stem31)

        # SCP2849
        sub28 = df28_don[(df28_don["state_id"] == sid) & (df28_don["lineage_n"] >= 20)]
        piv28 = sub28.pivot(index="donor", columns="visit", values="value")[["visit1", "visit2", "visit3"]].dropna()
        fig, ax = plt.subplots(figsize=(3.1, 2.95))
        for vals in piv28.to_numpy():
            ax.plot([0, 1, 2], vals, "o-", color="#8298A4", alpha=0.50, markersize=3.0, lw=0.8)
        col28 = (UP_COL if st["SCP2849_delta"] > 0 else DN_COL) if st["SCP2849_FDR19"] < 0.05 else "#334155"
        ax.plot([0, 1, 2], piv28.mean(), "-D", color=col28, lw=2.2, markersize=5.2)
        ax.set_xticks([0, 1, 2], ["V1\nBaseline", "V2\nAt surgery", "V3\n~2 years"], fontsize=8.0, fontweight="bold")
        ax.set_ylabel("Program score (log1p CP10K)", fontsize=8.2, fontweight="bold")
        ax.set_title(ttl, fontsize=9.0, fontweight="bold", color=INK, pad=7)
        ax.text(0.97, 0.97, f"n = {len(piv28)}; FDR = {fmt_fdr(st['SCP2849_FDR19'])}",
                transform=ax.transAxes, ha="right", va="top", fontsize=7.9, fontweight="bold",
                bbox={"facecolor": "white", "edgecolor": "#D3DDE2", "pad": 2.2})
        ax.margins(x=0.16, y=0.22); ax.grid(axis="y", color="#E5EBEF", lw=0.68)
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
        fig.tight_layout()
        save_fig(fig, stem28)

    # 3. Fig 7f: Dual-cohort 11-program comparison barplot (19-program BH FDR)
    prog_order = [
        ("MYE.013", "NR4A-responsive Mac (NR4A1/NAMPT)"),
        ("MYE.012", "MAMDC2/F13A1 Mac (MAMDC2/F13A1/MRC1)"),
        ("MYE.011", "Lipid-associated Mac (APOC1/TREM2/LPL)"),
        ("MYE.017", "TIMD4/MARCO Mac (TIMD4/MARCO)"),
        ("ASC.011", "NTN1/PIEZO2 ASC (NTN1/PIEZO2)"),
        ("ASC.005", "CXCL14/SEMA3A ASC (CXCL14/SEMA3A/CD36)"),
        ("ASC.006", "EPHA3/NRP1 ASC (EPHA3/NRP1/PTCH2)"),
        ("ADP.004", "Stress adipocyte (DDB2/CDKN1A/ZMAT3)"),
        ("NRCAM_TBX15", "Neural-adhesion (NRCAM/TBX15)"),
        ("ADP.005", "SAA1/SCD adipocyte (SAA1/SCD)"),
        ("ADP.002", "Oxidative adipocyte (ATP1B3/CIDEA/PGAP1)"),
    ]
    fig = plt.figure(figsize=(9.8, 4.35))
    gs = GridSpec(1, 2, figure=fig, wspace=0.28)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1], sharey=ax1)
    y_pos = np.arange(len(prog_order))

    for ax, d_col, q_col, xlim, title in [
        (ax1, "SCP2849_delta", "SCP2849_FDR19", (-0.52, 0.62), "SCP2849  |  V3 - V1 (n = 14)"),
        (ax2, "SCP3116_delta", "SCP3116_FDR19", (-1.08, 0.52), "SCP3116  |  Post - Pre WL (n = 20–25)"),
    ]:
        ax.axvline(0, color="#475569", lw=0.95)
        ax.axhline(3.5, color="#CBD5E1", lw=0.8, ls="--")
        ax.axhline(6.5, color="#CBD5E1", lw=0.8, ls="--")
        ax.grid(axis="x", color=GRID, lw=0.6)
        for y, (sid, _) in enumerate(prog_order):
            r = p_comp.loc[sid]
            v = float(r[d_col]); q = float(r[q_col])
            sig = q < 0.05
            col = (UP_COL if v > 0 else DN_COL) if sig else "#CBD5E1"
            ax.barh(y, v, height=0.62, color=col,
                    edgecolor=UP_COL if (not sig and v > 0) else (DN_COL if not sig else "none"),
                    linewidth=0.0 if sig else 0.7, alpha=0.95 if sig else 0.65)
            ax.text(1.02, y, fmt_fdr(q), transform=ax.get_yaxis_transform(), va="center", fontsize=8.0,
                    fontweight="bold" if sig else "normal", color=INK if sig else "#64748B")
        ax.text(1.02, 1.02, "FDR", transform=ax.transAxes, fontsize=8.2, fontweight="bold", color=INK)
        ax.set_xlim(*xlim)
        ax.set_xlabel("Mean paired program shift (log1p CP10K)", fontsize=8.4, fontweight="bold")
        ax.set_title(title, loc="left", fontsize=9.6, fontweight="bold", pad=8)
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
        ax.tick_params(axis="x", labelsize=8.0)

    ax1.set_yticks(y_pos)
    ax1.set_yticklabels([lbl for _, lbl in prog_order], fontsize=8.2, fontweight="bold", color=INK)
    ax1.invert_yaxis()
    plt.setp(ax2.get_yticklabels(), visible=False)
    fig.subplots_adjust(left=0.31, right=0.92, top=0.90, bottom=0.14)
    save_fig(fig, "fig7f_dual_cohort_programs_v8")


# PART 4: Regenerate Supp. Fig. 9b,f,g, Supp. Fig. 10, Supp. Fig. 11b, Supp. Fig. 12c,d,e with updated names
def make_supp_renamed_panels_v8():
    # 1. Supp. Fig. 10 (Deep-neck SAT)
    df10 = pd.read_csv(os.path.join(ANALYSIS, r"77_stage101_neck_sat_mapping_v1\stage101_count_layer_concordance_v1.csv"))
    df10["clean_lbl"] = (
        df10["state_label"]
        .str.replace("IGF1/PCK1 metabolic adipocyte", "SAA1/SCD metabolic adipocyte", regex=False)
        .str.replace("NTN1/ITGA11 ECM ASC", "NTN1/PIEZO2 ECM ASC", regex=False)
    )
    df10 = df10.sort_values("raw_umi_n_ge060", ascending=True)
    fig, ax = plt.subplots(figsize=(8.8, 4.9))
    y = np.arange(len(df10))
    ax.barh(y - 0.18, df10["raw_umi_n_ge060"], height=0.34, color=BLUE, label="Raw integer UMI (dual-ref >= 0.60)")
    ax.barh(y + 0.18, df10["decontx_n_ge060"], height=0.34, color=TEAL, label="DecontX-adjusted (dual-ref >= 0.60)")
    for i, (_, r) in enumerate(df10.iterrows()):
        if r["same_nuclei_and_marker_support"]:
            ax.text(max(r["raw_umi_n_ge060"], r["decontx_n_ge060"]) + 10, i, "Multi-sample marker verified",
                    va="center", fontsize=7.4, color="#047857", fontweight="bold")
    ax.set_yticks(y); ax.set_yticklabels(df10["clean_lbl"], fontsize=8.0, fontweight="bold", color=INK)
    ax.set_xlim(0, 560)
    ax.set_xlabel("Dual-reference consensus nuclei count (GSE184687 deep-neck SAT, 16,024 nuclei)", fontsize=8.6, fontweight="bold")
    ax.set_title("Deep-neck subcutaneous adipose tissue mapping across raw UMI and DecontX layers", fontsize=9.6, fontweight="bold")
    ax.grid(axis="x", color=GRID, lw=0.6)
    ax.legend(loc="lower right", fontsize=7.8, frameon=True, facecolor="white", edgecolor=GRID)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    fig.tight_layout()
    save_fig(fig, "supp10_neck_sat_v8")

    # 2. Supp. Fig. 11b (4-cohort SVF recall heatmap)
    res_scrna = os.path.join(STUDY_DIR, "results", "scrna_4cohorts_stage100_v1")
    rec = pd.read_csv(os.path.join(res_scrna, "scrna4_level2_state_recall_by_cohort_v1.csv"))
    state_order = [
        ("ASC.011", "NTN1/PIEZO2 ECM ASC"),
        ("ASC.006", "EPHA3/NRP1 guidance ASC"),
        ("ASC.005", "CXCL14/SEMA3A adipogenic ASC"),
        ("ASC.010", "KIF21A/CLDN1 progenitor ASC"),
        ("ASC.001", "ADAMTS16/MFAP5 ASC"),
        ("ASC.007", "FMO2 adipogenic ASC"),
        ("ASC.013", "SFRP2/RORA ECM stromal"),
        ("MYE.011", "Lipid-associated macrophage"),
        ("MYE.012", "MAMDC2/F13A1 resident Mac"),
        ("MYE.017", "TIMD4/MARCO resident Mac"),
        ("MYE.013", "NR4A-responsive macrophage"),
        ("MYE.002", "CD1C/FCER1A cDC2"),
        ("MYE.007", "FCN1/VCAN monocyte"),
        ("MYE.015", "PLAC8 monocyte"),
    ]
    cohorts = ["GSE129363", "GSE155960", "GSE156110", "GSE163830"]
    coh_lbls = [
        "GSE129363\n(Paired SAT/VAT SVF)",
        "GSE155960\n(CD45- / CD45+ SVF)",
        "GSE156110\n(FACS Immune SVF)",
        "GSE163830\n(Omental SVF)",
    ]
    p_col = "within_lineage_pct" if "within_lineage_pct" in rec.columns else [c for c in rec.columns if "pct" in c][0]
    n_col = "consensus_n" if "consensus_n" in rec.columns else [c for c in rec.columns if "n" in c and c != "lineage_n"][0]
    s_col = "state_id" if "state_id" in rec.columns else rec.columns[1]
    c_col = "cohort" if "cohort" in rec.columns else rec.columns[0]

    piv_p = rec.pivot(index=s_col, columns=c_col, values=p_col).reindex(index=[s for s, _ in state_order], columns=cohorts).fillna(0.0)
    piv_n = rec.pivot(index=s_col, columns=c_col, values=n_col).reindex(index=[s for s, _ in state_order], columns=cohorts).fillna(0)

    disp = piv_p.copy().clip(upper=35.0)
    fig, ax = plt.subplots(figsize=(7.6, 4.35))
    im = ax.imshow(disp.to_numpy(), cmap="YlGnBu", vmin=0.0, vmax=35.0, aspect="auto")
    ax.axhline(6.5, color="#0F172A", lw=1.0)
    for i, (sid, _) in enumerate(state_order):
        for j, coh in enumerate(cohorts):
            if coh == "GSE156110" and sid.startswith("ASC"):
                ax.text(j, i, "FACS-depleted", ha="center", va="center", fontsize=6.8, style="italic", color="#94A3B8")
            else:
                cnt = int(piv_n.iloc[i, j])
                pct = float(piv_p.iloc[i, j])
                txt = "0" if cnt == 0 else f"{pct:.1f}% ({cnt:,})"
                ax.text(j, i, txt, ha="center", va="center", fontsize=7.0,
                        fontweight="bold" if cnt > 0 else "normal",
                        color="white" if pct > 18.0 else ("#94A3B8" if cnt == 0 else INK))
    ax.set_xticks(range(4)); ax.set_xticklabels(coh_lbls, fontsize=7.8, fontweight="bold")
    ax.set_yticks(range(len(state_order))); ax.set_yticklabels([lbl for _, lbl in state_order], fontsize=7.8, fontweight="bold")
    ax.set_title("Within-lineage dual-reference state recall (Cohort 1 & Cohort 2 consensus >= 0.60)", fontsize=9.2, fontweight="bold", pad=7)
    cb = fig.colorbar(im, ax=ax, fraction=0.028, pad=0.02)
    cb.set_label("Within-lineage % (capped at 35%)", fontsize=7.4)
    cb.ax.tick_params(labelsize=7.0)
    fig.tight_layout()
    save_fig(fig, "supp11b_svf_state_recall_v8")

    # 3. Supp. Fig. 9b, 9f, 9g (18 core states bidirectional F1 + Seurat confusion matrices)
    s100_dir = os.path.join(ANALYSIS, "76_stage100_adipose_reference_v1")
    st_res = pd.read_csv(os.path.join(s100_dir, "stage100_transfer_per_state_v1.csv"))
    conf = pd.read_csv(os.path.join(s100_dir, "stage100_transfer_confusion_v1.csv"))
    short_map = {
        "ATP1B3/CIDEA oxidative adipocyte": "ATP1B3/CIDEA oxidative",
        "BTNL9/SLC27A2-EBF2/ALDH1A1 adipocyte": "BTNL9/SLC27A2-EBF2/ALDH1A1",
        "DDB2/CDKN1A DNA-damage adipocyte": "DDB2/CDKN1A DNA-damage",
        "IGF1/PCK1 metabolic adipocyte": "SAA1/SCD metabolic",
        "ADAMTS16/MFAP5 ASC": "ADAMTS16/MFAP5",
        "CXCL14/SEMA3A adipogenic ASC": "CXCL14/SEMA3A adipogenic",
        "EPHA3/NRP1 guidance-associated ASC": "EPHA3/NRP1 guidance",
        "FMO2 adipogenic ASC": "FMO2 adipogenic",
        "KIF21A/SOX6-CLDN1/IGFBP2 progenitor ASC": "KIF21A/SOX6-CLDN1/IGFBP2",
        "NTN1/ITGA11 ECM ASC": "NTN1/PIEZO2 ECM",
        "SFRP2/RORA-C7/LSAMP ECM stromal": "SFRP2/RORA-C7/LSAMP ECM",
        "CD1C/FCER1A cDC2": "CD1C/FCER1A cDC2",
        "FCN1/VCAN monocyte": "FCN1/VCAN monocyte",
        "Lipid-associated macrophage": "Lipid-associated macrophage",
        "MAMDC2/F13A1 resident macrophage": "MAMDC2/F13A1 resident",
        "NR4A-responsive macrophage": "NR4A-responsive macrophage",
        "PLAC8 monocyte": "PLAC8 monocyte",
        "TIMD4/MARCO resident macrophage": "TIMD4/MARCO resident",
        "Outside core set": "Outside core set",
    }
    seurat = st_res[(st_res["model"] == "Seurat") & (st_res["mode"] == "forced_label")].copy()
    rk = seurat.pivot(index=["lineage", "state_id", "state_label"], columns="train_cohort", values="f1").reset_index()
    rk["min_f1"] = rk[["CAP", "GSE176171"]].min(axis=1)
    rk["lo"] = rk["lineage"].map({"Adipocyte": 0, "Stromal_ASC": 1, "Myeloid_DC": 2})
    rk = rk.sort_values(["lo", "min_f1", "state_id"], ascending=[True, False, True]).reset_index(drop=True)

    fig, ax = plt.subplots(figsize=(6.2, 6.4))
    yp = np.arange(len(rk))
    ax.hlines(yp, rk["CAP"], rk["GSE176171"], color="#B6BDC2", lw=1.5, zorder=1)
    ax.scatter(rk["CAP"], yp, marker="o", s=55, color="#347B9D", zorder=3, label="Cohort 1 to Cohort 2")
    ax.scatter(rk["GSE176171"], yp, marker="s", s=48, color="#9A6793", zorder=3, label="Cohort 2 to Cohort 1")
    ax.set_yticks(yp); ax.set_yticklabels([short_map.get(s, s) for s in rk["state_label"]], fontsize=8.0, fontweight="bold")
    ax.set_xlim(-0.03, 1.03); ax.set_ylim(len(rk) - 0.5, -0.5)
    ax.set_xlabel("State-level F1", fontsize=9.0, fontweight="bold")
    ax.set_title("Transfer of all 18 core cell states", fontsize=10.0, fontweight="bold", pad=22)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=2, frameon=False, fontsize=8.0)
    ax.grid(axis="x", color=GRID, lw=0.6)
    blks = rk["lineage"].to_numpy()
    for i in range(1, len(rk)):
        if blks[i] != blks[i - 1]:
            ax.axhline(i - 0.5, color="#CBD5E1", lw=0.8)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False); ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    fig.tight_layout()
    save_fig(fig, "supp9b_all18_core_f1_v8")

    # Supp 9f & 9g confusion matrices (Adipocyte & Stromal_ASC)
    for lin, stem_c in [("Adipocyte", "supp9f_adipocyte_confusion_v8"), ("Stromal_ASC", "supp9g_stromal_confusion_v8")]:
        c_sub = conf[(conf["model"] == "Seurat") & (conf["mode"] == "forced_label") & (conf["lineage"] == lin)].copy()
        true_col = "true_label" if "true_label" in c_sub.columns else [c for c in c_sub.columns if "true" in c][0]
        pred_col = "pred_label" if "pred_label" in c_sub.columns else [c for c in c_sub.columns if "pred" in c][0]
        val_col = "row_fraction" if "row_fraction" in c_sub.columns else ("fraction" if "fraction" in c_sub.columns else "n")

        fig, axes = plt.subplots(1, 2, figsize=(6.8, 3.3))
        for ax, tr_coh, d_ttl in zip(axes, ["CAP", "GSE176171"], ["Cohort 1 -> Cohort 2", "Cohort 2 -> Cohort 1"]):
            d = c_sub[c_sub["train_cohort"] == tr_coh].copy()
            piv = d.pivot(index=true_col, columns=pred_col, values=val_col).fillna(0.0)
            if val_col == "n":
                piv = piv.div(piv.sum(axis=1).replace(0, 1), axis=0)
            r_order = [r for r in piv.index if "Outside" not in str(r)] + [r for r in piv.index if "Outside" in str(r)]
            c_order = [c for c in r_order if c in piv.columns]
            piv = piv.reindex(index=r_order, columns=c_order).fillna(0.0)
            im = ax.imshow(piv.to_numpy(), cmap="Blues", vmin=0.0, vmax=1.0)
            for ri in range(len(r_order)):
                for ci in range(len(c_order)):
                    v = float(piv.iloc[ri, ci])
                    ax.text(ci, ri, f"{v:.2f}", ha="center", va="center", fontsize=6.0,
                            color="white" if v > 0.52 else INK, fontweight="bold")
            ax.set_xticks(range(len(c_order)))
            ax.set_xticklabels([short_map.get(x, x) for x in c_order], rotation=50, ha="right", fontsize=6.2, fontweight="bold")
            ax.set_yticks(range(len(r_order)))
            if tr_coh == "CAP":
                ax.set_yticklabels([short_map.get(x, x) for x in r_order], fontsize=6.3, fontweight="bold")
            else:
                ax.set_yticklabels([])
            ax.set_title(d_ttl, fontsize=7.8, fontweight="bold")
            ax.set_xlabel("Predicted state", fontsize=7.0, fontweight="bold")
        axes[0].set_ylabel("Independent annotation", fontsize=7.0, fontweight="bold")
        fig.suptitle(f"{lin.replace('_', '/')} state classification", fontsize=8.6, fontweight="bold", y=1.02)
        fig.tight_layout()
        save_fig(fig, stem_c)

    # 4. Supp. Fig. 12c, 12d, 12e (all-lineage denominator focal states & SCP2849 NTN1/PIEZO2 ASC trajectory)
    comp_st = pd.read_csv(os.path.join(RES_V1, "cross_cohort_state_composition_comparison_v1.csv")).set_index("state_id")
    foc3 = [("ASC.011", "NTN1/PIEZO2 ASC"), ("ADP.006", "NRCAM/TBX15\nneural-adhesion"), ("ADP.005", "SAA1/SCD\nmetabolic adipocyte")]
    for d_col, q_col, ttl, cov_sensitive_adp, stem12 in [
        ("SCP2849_lin_delta_pp", "SCP2849_lin_FDR", "SCP2849  |  V3 vs V1", True, "supp12c_scp2849_focal_all_denom_v8"),
        ("SCP3116_lin_delta_pp", "SCP3116_lin_FDR", "SCP3116  |  After vs before", True, "supp12d_scp3116_focal_all_denom_v8"),
    ]:
        fig, ax = plt.subplots(figsize=(4.4, 2.35))
        ax.axvline(0, color="#475569", lw=1.0)
        for yi, (sid, lbl) in enumerate(foc3):
            r = comp_st.loc[sid]
            v = float(r[d_col]); q = float(r[q_col])
            is_adp = sid.startswith("ADP")
            col = "#64748B" if (cov_sensitive_adp and is_adp and ((ttl.startswith("SCP3116")) or (sid == "ADP.006"))) else (UP_COL if v > 0 else DN_COL)
            ax.hlines(yi, 0, v, color=col, lw=2.0)
            ax.scatter([v], [yi], s=42, color=col, zorder=3)
            ax.text(1.03, yi, fmt_fdr(q), transform=ax.get_yaxis_transform(), va="center", fontsize=8.4)
        ax.text(1.03, 1.04, "FDR", transform=ax.transAxes, fontsize=8.4, fontweight="bold")
        ax.set_yticks(range(3)); ax.set_yticklabels([x[1] for x in foc3], fontsize=8.4, fontweight="bold")
        ax.invert_yaxis(); ax.set_xlim(-38, 38); ax.set_xticks([-30, -15, 0, 15, 30])
        ax.set_xlabel("Mean paired change in labeled fraction (pp)", fontsize=8.4)
        ax.set_title(ttl, loc="left", fontsize=9.8, fontweight="bold")
        ax.grid(axis="x", color=GRID, lw=0.6)
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
        fig.subplots_adjust(left=0.33, right=0.86, top=0.84, bottom=0.22)
        save_fig(fig, stem12)

    # Supp 12e: SCP2849 NTN1/PIEZO2 ASC 3-visit fraction trajectory
    ntn_don = pd.read_csv(os.path.join(ANALYSIS, "78_stage102_scp2849_longitudinal_v1", "five_unified_panels_v1", "SCP2849_NTN1_ITGA11_ASC_v1_donor_values.csv"))
    piv_n = ntn_don.set_index("donor")[["visit1", "visit2", "visit3"]].dropna()
    if piv_n.max().max() <= 1.01:
        piv_n = piv_n * 100.0
    fig, ax = plt.subplots(figsize=(3.1, 2.95))
    for vals in piv_n.to_numpy():
        ax.plot([0, 1, 2], vals, "o-", color="#8298A4", alpha=0.50, markersize=3.0, lw=0.8)
    ax.plot([0, 1, 2], piv_n.mean(), "-D", color="#1E3A5F", lw=2.2, markersize=5.2)
    ax.set_xticks([0, 1, 2], ["V1\nBaseline", "V2\nAt surgery", "V3\n~2 years"], fontsize=8.0, fontweight="bold")
    ax.set_ylabel("Called fraction of lineage nuclei (%)", fontsize=8.0, fontweight="bold")
    ax.set_title("NTN1/PIEZO2 ECM ASC", fontsize=9.0, fontweight="bold", color=INK, pad=7)
    ax.text(0.97, 0.97, "V3 vs V1: FDR = 0.0033", transform=ax.transAxes, ha="right", va="top", fontsize=7.8, fontweight="bold",
            bbox={"facecolor": "white", "edgecolor": "#D3DDE2", "pad": 2.2})
    ax.margins(x=0.16, y=0.20); ax.grid(axis="y", color="#E5EBEF", lw=0.68)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    fig.tight_layout()
    save_fig(fig, "supp12e_scp2849_ntn1_piezo2_frac_v8")


if __name__ == "__main__":
    comp_prog, df28_don, df31_don = recompute_19_programs()
    make_unmasked_fig2_dotplots()
    make_fig3_bcde_v8()
    make_fig6_fig7_supp12_v8(comp_prog, df28_don, df31_don)
    make_supp_renamed_panels_v8()
    print("Program scores and panels saved.")
