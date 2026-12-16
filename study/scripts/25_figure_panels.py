"""Plot atlas annotations, donor composition and longitudinal changes for Figures 1-3, 6, 7 and S12."""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.patches import Rectangle

plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["svg.fonttype"] = "path"
plt.rcParams["pdf.fonttype"] = 42

ROOT = r"."
ANALYSIS = os.path.join(ROOT, "paired_sat_vat_independent_then_integrated_v1", "analysis")
STUDY_DIR = os.path.join(ROOT, "study")
OUT_DIR = os.path.join(STUDY_DIR, "main", "panels")
os.makedirs(OUT_DIR, exist_ok=True)

INK = "#0F172A"
UP_COL = "#286895"
DN_COL = "#BE4841"

BROAD_ORDER_11 = [
    "Adipocyte",
    "Stromal/ASC",
    "Myeloid/DC",
    "Endothelial",
    "Lymphatic endothelial",
    "Mesothelial",
    "Mesothelial/stromal",
    "Pericyte/SMC",
    "Lymphoid",
    "Mast",
    "Neural-like",
]
BROAD_COLORS_11 = [
    "#E69F45", "#31A696", "#4C78A8", "#76B7D2", "#C6A34A",
    "#CC6E91", "#A96D88", "#9C755F", "#8064A2", "#E15759", "#7A9E63"
]


def save_both(fig, stem, dpi=450, pad=0.05):
    png = os.path.join(OUT_DIR, f"{stem}.png")
    svg = os.path.join(OUT_DIR, f"{stem}.svg")
    fig.savefig(png, dpi=dpi, bbox_inches="tight", facecolor="white", pad_inches=pad)
    fig.savefig(svg, dpi=dpi, bbox_inches="tight", facecolor="white", pad_inches=pad)
    plt.close(fig)
    print("Saved:", png)


def fmt_fdr(q):
    if pd.isna(q):
        return "n/a"
    if q < 0.0001:
        return f"{q:.1e}"
    if q < 0.01:
        return f"{q:.4f}"
    return f"{q:.2f}"


# Broad-class markers in Figure 1D legend order.
def build_fig1e():
    csv_path = os.path.join(ANALYSIS, "67_clean_all_cell_harmony_atlas_v1", "stage87_all_cell_broad_marker_dotplot_source_v2.csv")
    df = pd.read_csv(csv_path)

    # (Mesothelial block covers both Mesothelial and Mesothelial/stromal)
    blocks = [
        ("Adipocyte", ["ADIPOQ", "PLIN1", "LPL", "LEP"]),
        ("Stromal/ASC", ["COL1A1", "DCN", "PDGFRA", "COL3A1"]),
        ("Myeloid/DC", ["PTPRC", "LST1", "TYROBP", "FCER1G"]),
        ("Endothelial", ["PECAM1", "VWF", "EMCN", "KDR"]),
        ("Lymphatic EC", ["FLT4", "CCL21", "PDPN", "LYVE1"]),
        ("Mesothelial", ["MSLN", "KRT19", "KRT8", "WT1", "UPK3B"]),
        ("Pericyte/SMC", ["RGS5", "CSPG4", "ACTA2", "MCAM"]),
        ("Lymphoid", ["CD3D", "CD247", "NKG7", "MS4A1"]),
        ("Mast", ["TPSAB1", "KIT", "CPA3", "HDC"]),
        ("Neural-like", ["S100B", "SOX10", "PLP1", "MPZ"]),
    ]

    piv_pct = df.pivot(index="broad_cell_type", columns="gene", values="pct_expr").reindex(index=BROAD_ORDER_11)
    piv_scl = df.pivot(index="broad_cell_type", columns="gene", values="scaled_expression").reindex(index=BROAD_ORDER_11)

    fig = plt.figure(figsize=(13.2, 4.95))
    # Use proportional widths per block with clean white gaps
    total_genes = sum(len(gs) for _, gs in blocks)
    left0, right0, bottom0, top0 = 0.125, 0.885, 0.18, 0.88
    gap = 0.0055
    usable_w = (right0 - left0) - gap * (len(blocks) - 1)

    cmap = matplotlib.colors.LinearSegmentedColormap.from_list(
        "warm_dot", ["#FDE6C4", "#F4A559", "#D15B26", "#7F1D1D"]
    )
    vmin, vmax = -1.2, 2.5

    cur_x = left0
    last_sc = None
    for bi, (btitle, genes) in enumerate(blocks):
        bw = usable_w * (len(genes) / total_genes)
        ax = fig.add_axes([cur_x, bottom0, bw, top0 - bottom0])
        cur_x += bw + gap

        ax.set_axisbelow(True)
        ax.grid(True, color="#F1F5F9", lw=0.7)
        xs, ys, szs, cls = [], [], [], []
        for yi, ct in enumerate(BROAD_ORDER_11):
            for xi, g in enumerate(genes):
                pct = float(piv_pct.loc[ct, g])
                scl = float(np.clip(piv_scl.loc[ct, g], vmin, vmax))
                xs.append(xi)
                ys.append(yi)
                szs.append(max(4.0, (pct / 100.0) * 145.0))
                cls.append(scl)

        last_sc = ax.scatter(xs, ys, s=szs, c=cls, cmap=cmap, vmin=vmin, vmax=vmax, edgecolors="none", zorder=3)
        ax.set_xlim(-0.55, len(genes) - 0.45)
        ax.set_ylim(len(BROAD_ORDER_11) - 0.45, -0.55)
        ax.set_xticks(np.arange(len(genes)))
        ax.set_xticklabels(genes, rotation=45, ha="right", rotation_mode="anchor", fontsize=8.4, fontweight="bold", color=INK)
        ax.tick_params(axis="x", length=2.5, pad=2, color="#94A3B8")
        if bi == 0:
            ax.set_yticks(np.arange(len(BROAD_ORDER_11)))
            ax.set_yticklabels(BROAD_ORDER_11, fontsize=9.0, fontweight="bold", color=INK)
            ax.tick_params(axis="y", length=0, pad=5)
        else:
            ax.set_yticks(np.arange(len(BROAD_ORDER_11)))
            ax.set_yticklabels([])
            ax.tick_params(axis="y", length=0)

        for sp in ax.spines.values():
            sp.set_edgecolor("#E2E8F0")
            sp.set_linewidth(0.8)

        # Header strip above block
        hdr = fig.add_axes([cur_x - bw - gap, top0 + 0.012, bw, 0.058])
        hdr.add_patch(Rectangle((0, 0), 1, 1, facecolor="#E8EEF3", edgecolor="#CBD5E1", lw=0.7))
        hdr.text(0.5, 0.48, btitle, ha="center", va="center", fontsize=8.5, fontweight="bold", color=INK)
        hdr.axis("off")

    # Colorbar & size legend on the right
    cax = fig.add_axes([0.902, 0.56, 0.015, 0.25])
    cb = fig.colorbar(last_sc, cax=cax)
    cb.ax.tick_params(labelsize=8.0, length=2)
    cb.set_ticks([-1, 0, 1, 2])
    cb.outline.set_linewidth(0.6)
    fig.text(0.900, 0.835, "Scaled expression", fontsize=8.5, fontweight="bold", color=INK)

    lax = fig.add_axes([0.898, 0.19, 0.095, 0.32])
    lax.set_xlim(0, 1); lax.set_ylim(0, 1)
    lax.axis("off")
    lax.text(0.0, 0.94, "Nuclei expressed", fontsize=8.5, fontweight="bold", color=INK)
    for idx_p, pval in enumerate([10, 25, 50, 75]):
        yy = 0.73 - idx_p * 0.21
        lax.scatter([0.16], [yy], s=max(4.0, (pval / 100.0) * 145.0), color="#1E293B", edgecolors="none")
        lax.text(0.38, yy, f"{pval}%", va="center", ha="left", fontsize=8.2, color=INK)

    save_both(fig, "fig1e_broad_dotplot_aligned", dpi=450, pad=0.06)


# 2. Fig. 2A-C: High-contrast spatially separated UMAPs + numbered badges & legends
# Use contrasting colors for neighboring clusters.
PALETTE_20 = [
    "#D53E4F",  # 1 Vivid crimson-red
    "#1F78B4",  # 2 Deep cerulean blue
    "#33A02C",  # 3 Emerald green
    "#FF7F00",  # 4 Vivid orange
    "#6A3D9A",  # 5 Royal purple
    "#00A5A8",  # 6 Bright teal-cyan
    "#E7298A",  # 7 Vivid magenta
    "#B15928",  # 8 Rich sienna-brown
    "#A6CEE3",  # 9 Sky blue (accented) -> replace light pastels with medium-high chroma:
]

HIGH_CONTRAST_18 = [
    "#D9383A",  # Crimson red
    "#1D6FA5",  # Cobalt blue
    "#2A9D5C",  # Forest emerald
    "#E67E22",  # Tangerine orange
    "#7B4EA3",  # Deep violet
    "#009FB7",  # Turquoise cyan
    "#D81B60",  # Raspberry magenta
    "#8D5524",  # Warm chestnut
    "#66A61E",  # Lime-olive green
    "#3B4CC0",  # Royal indigo
    "#C7980A",  # Golden ochre
    "#006D5B",  # Dark pine teal
    "#B8336A",  # Plum rose
    "#E05A47",  # Coral vermilion
    "#4B6478",  # Slate steel
    "#9E6B00",  # Bronze amber
    "#5E35B1",  # Amethyst
    "#118AB2",  # Ocean blue
]


def assign_spatially_contrasting_colors(centroids_xy, base_colors):
    """Greedy max-separation assignment in RGB/perceptual space weighted by 1/UMAP_distance
    to distinguish neighboring UMAP clusters."""
    def hex_to_lab_approx(h):
        h = h.lstrip("#")
        r, g, b = int(h[0:2], 16) / 255.0, int(h[2:4], 16) / 255.0, int(h[4:6], 16) / 255.0
        # Perceptually weighted sRGB metric (redmean approximation)
        return np.array([r, g, b])

    def_rgb = np.array([hex_to_lab_approx(c) for c in base_colors])
    def col_dist(c1, c2):
        rm = 0.5 * (c1[0] + c2[0])
        dr, dg, db = c1 - c2
        return np.sqrt((2 + rm) * dr * dr + 4 * dg * dg + (3 - rm) * db * db)

    k = len(centroids_xy)
    avail = list(range(min(len(base_colors), max(k, len(base_colors)))))
    assigned = [0]
    avail.remove(0)
    for idx in range(1, k):
        xy = centroids_xy[idx]
        best_c = None
        best_score = -1e9
        for cand in avail:
            # Weight color similarity by inverse distance.
            penalties = []
            for prev_i, prev_c in enumerate(assigned):
                udist = np.linalg.norm(xy - centroids_xy[prev_i]) + 0.65
                cd = col_dist(def_rgb[cand], def_rgb[prev_c])
                penalties.append(cd * (udist ** 0.45) if udist > 2.2 else cd / (udist ** 0.65))
            # Maximize separation from the three nearest neighbors.
            dists_u = [np.linalg.norm(xy - centroids_xy[p]) for p in range(idx)]
            nearest = np.argsort(dists_u)[:4]
            min_near = min(col_dist(def_rgb[cand], def_rgb[assigned[p]]) / ((dists_u[p] + 0.8) ** 0.35) for p in nearest)
            if min_near > best_score:
                best_score = min_near
                best_c = cand
        assigned.append(best_c)
        avail.remove(best_c)
    return [base_colors[c] for c in assigned]


def repel_labels(pts, min_dist=0.85, n_iter=120):
    pts = np.array(pts, dtype=float)
    orig = pts.copy()
    for _ in range(n_iter):
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                d = pts[i] - pts[j]
                norm = np.linalg.norm(d)
                if norm < 1e-6:
                    d = np.array([0.05, 0.05]); norm = np.linalg.norm(d)
                if norm < min_dist:
                    push = 0.5 * (min_dist - norm) * (d / norm)
                    pts[i] += push
                    pts[j] -= push
        pts += 0.04 * (orig - pts)
    return pts


def build_fig2_umaps():
    rename_map = {
        "IGF1/PCK1 metabolic adipocyte": "SAA1/SCD metabolic adipocyte",
        "NTN1/ITGA11 ECM ASC": "NTN1/PIEZO2 ECM ASC",
    }
    configs = [
        ("Adipocyte", "Adipocyte states in the integrated space (69,890 nuclei)", "fig2a_adipocyte_umap_vivid", 1.8, 1),
        ("Stromal_ASC", "Stromal/ASC states in the integrated space (67,112 nuclei)", "fig2b_stromal_umap_vivid", 1.7, 1),
        ("Myeloid_DC", "Myeloid/DC states in the integrated space (67,248 nuclei)", "fig2c_myeloid_umap_vivid", 1.7, 1),
    ]

    for lin, title, stem, pt_size, ncol_leg in configs:
        p = os.path.join(ANALYSIS, "68_final_lineage_harmony_integration_v1", lin, f"stage90_{lin}_unified_state_umap_source_v1.csv.gz")
        df = pd.read_csv(p, usecols=["UMAP_1", "UMAP_2", "unified_state"])
        df["state"] = df["unified_state"].replace(rename_map)

        # Sort states by abundance.
        counts = df["state"].value_counts()
        states = list(counts.index)

        centroids = np.array([
            [df.loc[df["state"] == s, "UMAP_1"].median(), df.loc[df["state"] == s, "UMAP_2"].median()]
            for s in states
        ])
        colors = assign_spatially_contrasting_colors(centroids, HIGH_CONTRAST_18)
        col_map = dict(zip(states, colors))

        # Wide horizontal panel: left square UMAP (48%), right spacious legend (52%)
        fig_h = 2.45 if len(states) <= 8 else (2.75 if len(states) <= 14 else 3.05)
        fig = plt.figure(figsize=(8.6, fig_h))
        ax = fig.add_axes([0.055, 0.13, 0.39, 0.75])
        lax = fig.add_axes([0.465, 0.04, 0.525, 0.88])
        lax.axis("off")

        # Plot smaller states last to reduce occlusion.
        rng = np.random.default_rng(20261215)
        df_large = df[df["state"].isin(states[:4])].sample(frac=1.0, random_state=42)
        df_rest = df[~df["state"].isin(states[:4])].sample(frac=1.0, random_state=43)
        for sub, sz_mult, alp in [(df_large, 1.0, 0.78), (df_rest, 1.18, 0.88)]:
            if len(sub):
                ax.scatter(
                    sub["UMAP_1"].to_numpy(), sub["UMAP_2"].to_numpy(),
                    c=sub["state"].map(col_map).to_numpy(),
                    s=pt_size * sz_mult, alpha=alp, linewidths=0, rasterized=True
                )

        # Repelled numbered badges at cluster centroids
        xspan = df["UMAP_1"].quantile(0.999) - df["UMAP_1"].quantile(0.001)
        yspan = df["UMAP_2"].quantile(0.999) - df["UMAP_2"].quantile(0.001)
        min_d = 0.085 * max(xspan, yspan)
        badge_xy = repel_labels(centroids, min_dist=min_d)
        for idx_s, ((bx, by), (cx, cy), s) in enumerate(zip(badge_xy, centroids, states), start=1):
            if np.hypot(bx - cx, by - cy) > min_d * 0.45:
                ax.plot([cx, bx], [cy, by], color="#334155", lw=0.65, alpha=0.75, zorder=8)
            txt = ax.text(
                bx, by, str(idx_s), ha="center", va="center",
                fontsize=7.3, fontweight="bold", color=INK, zorder=10,
                bbox=dict(boxstyle="circle,pad=0.17", facecolor="white", edgecolor=col_map[s], lw=1.35, alpha=0.93)
            )

        ax.set_title(title, loc="left", fontsize=9.8, fontweight="bold", color=INK, pad=6)
        ax.set_xlabel("UMAP 1", fontsize=8.4, fontweight="bold", color=INK, labelpad=2)
        ax.set_ylabel("UMAP 2", fontsize=8.4, fontweight="bold", color=INK, labelpad=2)
        ax.set_xticks([]); ax.set_yticks([])
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
        ax.spines["left"].set_linewidth(0.9); ax.spines["bottom"].set_linewidth(0.9)
        ax.margins(x=0.05, y=0.06)

        n_st = len(states)
        fs_leg = 8.8 if n_st <= 8 else (7.9 if n_st <= 14 else 7.4)
        ys_leg = np.linspace(0.94, 0.04, n_st)
        for idx_s, (yy, s) in enumerate(zip(ys_leg, states), start=1):
            c = col_map[s]
            lax.scatter([0.035], [yy], s=82 if n_st <= 8 else 64, color=c, edgecolors="white", linewidths=0.5, zorder=3, clip_on=False)
            lax.text(0.035, yy - 0.003, str(idx_s), ha="center", va="center", fontsize=6.4 if n_st > 14 else 6.8,
                     fontweight="bold", color="white", zorder=4,
                     path_effects=[pe.withStroke(linewidth=0.8, foreground="#111827")])
            lax.text(0.082, yy, f"{s}", ha="left", va="center", fontsize=fs_leg, fontweight="bold", color=INK)

        lax.set_xlim(0, 1); lax.set_ylim(0, 1)
        save_both(fig, stem, dpi=500, pad=0.04)


# Paired donor composition.
def build_fig3a():
    cap_csv = os.path.join(ROOT, "figures", "composition", "build", "CAP_counts.csv")
    gse_csv = os.path.join(ROOT, "figures", "composition", "build", "GSE176171_counts.csv")
    cross_csv = os.path.join(ANALYSIS, "19_paired_depot_composition_v1", "source_data", "donor_pair_id_crosswalk.csv")
    if not os.path.exists(cross_csv):
        import glob
        cross_csv = glob.glob(os.path.join(ANALYSIS, "19*", "source*", "*crosswalk*csv"))[0]
    cross = pd.read_csv(cross_csv, dtype=str)
    ids = dict(zip(cross["original_donor_id"], cross["pair_id_display"]))

    fig = plt.figure(figsize=(6.35, 4.35))
    for i, (key, csv_f) in enumerate([("CAP", cap_csv), ("GSE176171", gse_csv)]):
        ax = fig.add_axes([0.115, 0.565 - i * 0.495, 0.615, 0.345])
        v = pd.read_csv(csv_f)
        dcol, depcol = v.columns[0], v.columns[1]
        v[dcol] = v[dcol].astype(str)
        v = v.set_index([dcol, depcol])[BROAD_ORDER_11]
        donors = list(dict.fromkeys(v.index.get_level_values(0)))
        f = v.div(v.sum(axis=1), axis=0)
        x = np.array([2.85 * j + k for j in range(len(donors)) for k in (0.0, 1.12)])
        b = np.zeros(len(x))
        for name, col in zip(BROAD_ORDER_11, BROAD_COLORS_11):
            ax.bar(x, f[name].to_numpy(), bottom=b, width=0.98, color=col, label=name)
            b += f[name].to_numpy()
        assert np.allclose(b, 1.0)
        for j, donor in enumerate(donors):
            ax.text(2.85 * j + 0.56, 1.035, ids[str(donor)], ha="center", va="bottom", fontsize=9.2, fontweight="bold", color=INK)
        ax.set_xticks(x)
        ax.set_xticklabels(["S", "V"] * len(donors), fontsize=8.2, fontweight="bold", color="#334155")
        ax.set_yticks(np.arange(0, 1.01, 0.25))
        ax.set_yticklabels([f"{int(p*100)}%" for p in np.arange(0, 1.01, 0.25)], fontsize=8.8, fontweight="bold", color=INK)
        ax.set(xlim=(-0.68, x[-1] + 0.68), ylim=(0, 1.0))
        ax.set_ylabel("Nuclei (%)", fontsize=9.5, fontweight="bold", color=INK, labelpad=3)
        ax.set_title(f"Cohort {i+1} (S, SAT; V, VAT)", loc="left", pad=15, fontsize=10.2, fontweight="bold", color=INK)
        ax.tick_params(axis="x", length=0, pad=2)
        ax.tick_params(axis="y", length=2.5, pad=2)
        ax.spines[["right", "top"]].set_visible(False)
        if i == 0:
            leg = ax.legend(
                bbox_to_anchor=(1.015, -0.36), loc="lower left", frameon=False,
                title="Broad cell type", fontsize=8.7,
                handlelength=1.0, handletextpad=0.38, labelspacing=0.42
            )
            leg.get_title().set_fontsize(9.2)
            leg.get_title().set_fontweight("bold")

    save_both(fig, "fig3a_paired_broad_composition_largefont", dpi=450, pad=0.04)


# 4. Fig. 6H-K: SCP2849 trajectories with mean +/- SEM error bars
def build_fig6hk():
    import glob
    t_path = glob.glob(os.path.join(ANALYSIS, "81_weight*", "SCP2849_all_states_paired_tests_v1.csv"))[0]
    tests = pd.read_csv(t_path)
    tests = tests[(tests["threshold"] == 0.6) & (tests["contrast"] == "v3_v1")].set_index("state_id")

    fig, axs = plt.subplots(1, 4, figsize=(15.4, 3.8))
    fig.subplots_adjust(left=0.047, right=0.985, bottom=0.21, top=0.75, wspace=0.24)
    titles = [
        "MAMDC2/F13A1\nmacrophage",
        "Lipid-associated\nmacrophage",
        "NTN1/PIEZO2\nECM ASC",
        "NRCAM/TBX15\nneural-adhesion adipocyte",
    ]
    for i, (ax, key) in enumerate(zip(axs, ["MYE.012", "MYE.011", "ASC.011", "ADP.006"])):
        stage_glob = "80_scp*" if i == 3 else "78_stage102*"
        c_path = glob.glob(os.path.join(ANALYSIS, stage_glob, "stage102_composition_by_donor_visit_v1.csv"))[0]
        d = pd.read_csv(c_path)
        d = d[(d["threshold"] == 0.6) & (d["state_id"] == key)]
        y = d.pivot(index="donor", columns="visit", values="fraction")[["visit1", "visit2", "visit3"]].dropna() * 100.0
        assert len(y) == 14
        mu = y.mean(axis=0).to_numpy()
        sem = y.sem(axis=0, ddof=1).to_numpy()
        test = tests.loc[key]
        assert np.allclose(mu[[0, 2]], 100.0 * np.array([test["mean_from"], test["mean_to"]]))

        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#e0e9f1", lw=0.8)
        ax.plot(y.to_numpy().T, color="#91aabb", alpha=0.52, lw=0.85, zorder=2)
        ax.errorbar(
            [0, 1, 2], mu, yerr=sem, fmt="-D", color="#193f61",
            lw=2.4, ms=5.8, capsize=4.2, capthick=1.6, elinewidth=1.6, zorder=5
        )
        step = [20, 10, 5, 20][i]
        top = np.ceil(y.to_numpy().max() / step) * step
        ax.set_yticks(np.arange(0, top + 1, step))
        ax.set_ylim(-top * 0.035, top * 1.15)
        ax.set_xticks([0, 1, 2], ["V1\nBaseline", "V2\nAt surgery", "V3\n~2 years"], fontsize=10.5)
        ax.tick_params(axis="y", labelsize=10.5)
        ax.set_xlim(-0.27, 2.27)
        ax.set_title(titles[i], fontsize=12.8, fontweight="bold", pad=10, color=INK)
        ax.text(0.5, 0.985, f"V3 vs V1: FDR = {test['FDR_joint']:.5f}", transform=ax.transAxes, ha="center", va="top", fontsize=9.8, color=INK)
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    axs[0].set_ylabel("Called fraction of lineage nuclei (%)", fontsize=11.0, fontweight="bold", color=INK)
    save_both(fig, "fig6hk_trajectories_sem", dpi=420, pad=0.04)


# 5. Fig. 7A,B & Fig. S12A-C: Program trajectories with mean +/- SEM error bars
def build_fig7ab_and_s12abc():
    res_v2 = os.path.join(STUDY_DIR, "results", "fig6_cross_cohort_v2")
    comp_prog = pd.read_csv(os.path.join(res_v2, "cross_cohort_19_programs_comparison_v2.csv")).set_index("state_id")
    df28_don = pd.read_csv(os.path.join(res_v2, "scp2849_all19_programs_by_donor_visit_v2.csv"))
    df31_don = pd.read_csv(os.path.join(res_v2, "scp3116_all19_programs_by_donor_v2.csv"))

    def render_dual_sem(sid, suptitle, stem, fsize=(5.2, 2.85)):
        st = comp_prog.loc[sid]
        sub28 = df28_don[(df28_don["state_id"] == sid) & (df28_don["lineage_n"] >= 20)]
        piv28 = sub28.pivot(index="donor", columns="visit", values="value")[["visit1", "visit2", "visit3"]].dropna()
        sub31 = df31_don[(df31_don["state_id"] == sid) & (df31_don["lineage_n"] >= 20)]
        piv31 = sub31.pivot(index="donor_id", columns="condition", values="program")[["Obese", "Weightloss"]].dropna()

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=fsize, gridspec_kw={"width_ratios": [1.15, 1.0]})
        c28 = (UP_COL if st["SCP2849_delta"] > 0 else DN_COL) if st["SCP2849_FDR19"] < 0.05 else "#64748B"
        for vals in piv28.to_numpy():
            ax1.plot([0, 1, 2], vals, "o-", color="#8298A4", alpha=0.42, markersize=2.5, lw=0.72, zorder=2)
        ax1.errorbar(
            [0, 1, 2], piv28.mean(axis=0).to_numpy(), yerr=piv28.sem(axis=0, ddof=1).to_numpy(),
            fmt="-D", color=c28, lw=2.1, markersize=4.8, capsize=3.6, capthick=1.35, elinewidth=1.35, zorder=5
        )
        ax1.set_xticks([0, 1, 2], ["V1\nBase", "V2\nSurg", "V3\n~2yr"], fontsize=7.8, fontweight="bold")
        ax1.set_ylabel("Program score (log1p CP10K)", fontsize=8.0, fontweight="bold")
        ax1.set_title(f"SCP2849 (n = {len(piv28)})\nV3 vs V1 FDR = {fmt_fdr(st['SCP2849_FDR19'])}", fontsize=8.1, fontweight="bold", pad=4)
        ax1.margins(x=0.17, y=0.18); ax1.grid(axis="y", color="#E5EBEF", lw=0.65)
        ax1.spines["top"].set_visible(False); ax1.spines["right"].set_visible(False)
        ax1.tick_params(axis="y", labelsize=7.7)

        c31 = (UP_COL if st["SCP3116_delta"] > 0 else DN_COL) if st["SCP3116_FDR19"] < 0.05 else "#64748B"
        for vals in piv31.to_numpy():
            ax2.plot([0, 1], vals, "o-", color="#8298A4", alpha=0.42, markersize=2.5, lw=0.72, zorder=2)
        ax2.errorbar(
            [0, 1], piv31.mean(axis=0).to_numpy(), yerr=piv31.sem(axis=0, ddof=1).to_numpy(),
            fmt="-D", color=c31, lw=2.1, markersize=4.8, capsize=3.6, capthick=1.35, elinewidth=1.35, zorder=5
        )
        ax2.set_xticks([0, 1], ["Pre-\nWL", "Post-\nWL"], fontsize=7.8, fontweight="bold")
        n_dir = int(st["SCP3116_down"]) if st["SCP3116_delta"] < 0 else int(st["SCP3116_up"])
        dir_w = "down" if st["SCP3116_delta"] < 0 else "up"
        ax2.set_title(f"SCP3116 ({n_dir}/{len(piv31)} {dir_w})\nFDR = {fmt_fdr(st['SCP3116_FDR19'])}", fontsize=8.1, fontweight="bold", pad=4)
        ax2.margins(x=0.22, y=0.18); ax2.grid(axis="y", color="#E5EBEF", lw=0.65)
        ax2.spines["top"].set_visible(False); ax2.spines["right"].set_visible(False)
        ax2.tick_params(axis="y", labelsize=7.7)

        fig.suptitle(suptitle, fontsize=9.1, fontweight="bold", color=INK, y=1.02)
        fig.tight_layout(w_pad=0.8)
        save_both(fig, stem, dpi=450, pad=0.05)

    render_dual_sem("MYE.013", "NR4A-responsive macrophage program (NR4A1 / NAMPT)", "fig7a_nr4a_sem")
    render_dual_sem("ADP.004", "DNA-damage/stress adipocyte program (DDB2 / CDKN1A / ZMAT3)", "fig7b_ddb2_sem")

    # SCP2849 trajectories (mean and SEM).
    for sid, ttl, stem in [
        ("ASC.011", "NTN1/PIEZO2 ECM ASC\n(NTN1 / PIEZO2)", "supp_s12a_scp2849_ntn1_sem"),
        ("NRCAM_TBX15", "Neural-adhesion adipocyte\n(NRCAM / TBX15)", "supp_s12b_scp2849_nrcam_sem"),
        ("ADP.005", "SAA1/SCD metabolic adipocyte\n(SAA1 / SCD)", "supp_s12c_scp2849_saa1_sem"),
    ]:
        st = comp_prog.loc[sid]
        sub28 = df28_don[(df28_don["state_id"] == sid) & (df28_don["lineage_n"] >= 20)]
        piv28 = sub28.pivot(index="donor", columns="visit", values="value")[["visit1", "visit2", "visit3"]].dropna()
        c28 = (UP_COL if st["SCP2849_delta"] > 0 else DN_COL) if st["SCP2849_FDR19"] < 0.05 else "#475569"
        fig, ax = plt.subplots(figsize=(3.1, 2.85))
        for vals in piv28.to_numpy():
            ax.plot([0, 1, 2], vals, "o-", color="#8298A4", alpha=0.45, markersize=2.6, lw=0.75, zorder=2)
        ax.errorbar(
            [0, 1, 2], piv28.mean(axis=0).to_numpy(), yerr=piv28.sem(axis=0, ddof=1).to_numpy(),
            fmt="-D", color=c28, lw=2.2, markersize=5.0, capsize=3.8, capthick=1.4, elinewidth=1.4, zorder=5
        )
        ax.set_xticks([0, 1, 2], ["V1\nBaseline", "V2\nAt surgery", "V3\n~2 years"], fontsize=7.6, fontweight="bold")
        ax.set_ylabel("Program score (log1p CP10K)", fontsize=8.0, fontweight="bold")
        ax.set_title(ttl, fontsize=8.6, fontweight="bold", pad=6, color=INK)
        ax.text(0.97, 0.96, f"n = {len(piv28)}; FDR = {fmt_fdr(st['SCP2849_FDR19'])}",
                transform=ax.transAxes, ha="right", va="top", fontsize=7.6, fontweight="bold",
                bbox=dict(facecolor="white", edgecolor="#CBD5E1", pad=2.0, alpha=0.9))
        ax.margins(x=0.16, y=0.18); ax.grid(axis="y", color="#E5EBEF", lw=0.65)
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
        ax.tick_params(axis="y", labelsize=7.6)
        fig.tight_layout()
        save_both(fig, stem, dpi=450, pad=0.05)


if __name__ == "__main__":
    build_fig1e()
    build_fig2_umaps()
    build_fig3a()
    build_fig6hk()
    build_fig7ab_and_s12abc()
    print("Figure panels saved.")
