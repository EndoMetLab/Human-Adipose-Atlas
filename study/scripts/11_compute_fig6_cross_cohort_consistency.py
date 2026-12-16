"""Paired composition analyses by cohort and denominator."""
import os
import numpy as np
import pandas as pd
ROOT = r"."
ANALYSIS = os.path.join(ROOT, "paired_sat_vat_independent_then_integrated_v1", "analysis")
H5AD_PATH = os.path.join(ROOT, "SCP3116", "global_miranda_only_scp_lite.h5ad")
OUT_DIR = os.path.join(ROOT, "study", "results", "fig6_cross_cohort_v1")
os.makedirs(OUT_DIR, exist_ok=True)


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
    return float(
        ((len(b) - np.searchsorted(b, cut - a, side="left")).sum() + np.searchsorted(b, -cut - a, side="right").sum())
        / (len(a) * len(b))
    )


def bh(p):
    p = np.asarray(p, dtype=float)
    i = np.argsort(p)
    n = len(p)
    q = np.minimum.accumulate((p[i] * n / np.arange(1, n + 1))[::-1])[::-1]
    ans = np.empty(n)
    ans[i] = np.minimum(q, 1.0)
    return ans


# PART 1: Accepted-nucleus conditional composition (accepted_n >= 20) in both cohorts
def compute_conditional_composition():
    # 1A. SCP3116 already audited in 84_scp3116_full_lineage_mapping_v1
    s3116_tests = pd.read_csv(os.path.join(ANALYSIS, "84_scp3116_full_lineage_mapping_v1", "paired_state_tests_all_lineages_v1.csv"))
    s3116_acc = s3116_tests[(s3116_tests["threshold"] == 0.6) & (s3116_tests["denominator"] == "accepted_n")].copy()
    s3116_lin = s3116_tests[(s3116_tests["threshold"] == 0.6) & (s3116_tests["denominator"] == "lineage_n")].copy()

    # 1B. SCP2849: combine Stage 102 (Stromal_ASC, Myeloid_DC) + Stage 80 expanded 5-state Adipocyte
    c_base = pd.read_csv(os.path.join(ANALYSIS, "78_stage102_scp2849_longitudinal_v1", "stage102_composition_by_donor_visit_v1.csv"))
    c_adp = pd.read_csv(os.path.join(ANALYSIS, "80_scp2849_expanded_neural_mapping_v1", "stage102_composition_by_donor_visit_v1.csv"))
    c2849 = pd.concat([
        c_base[(c_base["threshold"] == 0.6) & (c_base["lineage"] != "Adipocyte") & (c_base["state_id"] != "Unassigned")],
        c_adp[(c_adp["threshold"] == 0.6) & (c_adp["lineage"] == "Adipocyte") & (c_adp["state_id"] != "Unassigned")],
    ], ignore_index=True)

    assert c2849["state_id"].nunique() == 19, f"Expected 19 states, got {c2849['state_id'].nunique()}"

    rows_2849 = []
    for min_acc, tag in [(20, "accepted_ge20"), (1, "accepted_ge1")]:
        sub_rows = []
        for (lin, sid), g in c2849.groupby(["lineage", "state_id"]):
            d = g[g["accepted060"] >= min_acc].copy()
            d["acc_frac"] = d["state_n"] / d["accepted060"]
            piv = d.pivot(index="donor", columns="visit", values="acc_frac").reindex(columns=["visit1", "visit3"]).dropna()
            ev = d.pivot(index="donor", columns="visit", values="state_n").reindex(index=piv.index, columns=["visit1", "visit3"]).sum(axis=1)
            diff = (piv["visit3"] - piv["visit1"]).to_numpy()
            eligible = len(diff) >= 6 and (ev > 0).sum() >= 4 and ev.sum() >= 10
            sub_rows.append({
                "cohort": "SCP2849",
                "rule": tag,
                "lineage": lin,
                "state_id": sid,
                "n_pairs": len(diff),
                "signal_pairs": int((ev > 0).sum()),
                "events": int(ev.sum()),
                "mean_before": float(piv["visit1"].mean()) if len(diff) else np.nan,
                "mean_after": float(piv["visit3"].mean()) if len(diff) else np.nan,
                "mean_delta": float(diff.mean()) if len(diff) else np.nan,
                "n_up": int((diff > 1e-12).sum()),
                "n_down": int((diff < -1e-12).sum()),
                "p": exact_p(diff) if eligible else np.nan,
            })
        df_sub = pd.DataFrame(sub_rows)
        df_sub["FDR"] = np.nan
        mask = df_sub["p"].notna()
        df_sub.loc[mask, "FDR"] = bh(df_sub.loc[mask, "p"].to_numpy())
        rows_2849.append(df_sub)

    s2849_acc_all = pd.concat(rows_2849, ignore_index=True)
    s2849_acc_all.to_csv(os.path.join(OUT_DIR, "scp2849_accepted_denominator_tests_v1.csv"), index=False)

    # Merge side-by-side comparison table across both cohorts (accepted_ge20 primary + accepted_ge1 sensitivity)
    s28_20 = s2849_acc_all[s2849_acc_all["rule"] == "accepted_ge20"].set_index("state_id")
    s28_01 = s2849_acc_all[s2849_acc_all["rule"] == "accepted_ge1"].set_index("state_id")
    s31_20 = s3116_acc.set_index("state_id")
    s28_lin = pd.read_csv(os.path.join(ANALYSIS, "81_weightloss_current_state_shifts_v1", "SCP2849_all_states_paired_tests_v1.csv"))
    s28_lin = s28_lin[(s28_lin["contrast"] == "v3_v1") & (s28_lin["threshold"] == 0.6)].set_index("state_id")
    s31_lin = s3116_lin.set_index("state_id")

    comp = pd.DataFrame({
        "state_id": s31_20.index,
        "lineage": s31_20["lineage"],
        "unified_state": s31_20["unified_state"],
        "SCP2849_acc20_pairs": s28_20.reindex(s31_20.index)["n_pairs"],
        "SCP2849_acc20_delta_pp": s28_20.reindex(s31_20.index)["mean_delta"] * 100.0,
        "SCP2849_acc20_p": s28_20.reindex(s31_20.index)["p"],
        "SCP2849_acc20_FDR": s28_20.reindex(s31_20.index)["FDR"],
        "SCP2849_acc1_pairs": s28_01.reindex(s31_20.index)["n_pairs"],
        "SCP2849_acc1_delta_pp": s28_01.reindex(s31_20.index)["mean_delta"] * 100.0,
        "SCP2849_acc1_FDR": s28_01.reindex(s31_20.index)["FDR"],
        "SCP3116_acc20_pairs": s31_20["n_pairs"],
        "SCP3116_acc20_delta_pp": s31_20["mean_delta"] * 100.0,
        "SCP3116_acc20_p": s31_20["p"],
        "SCP3116_acc20_FDR": s31_20["FDR"],
        "SCP2849_lin_delta_pp": s28_lin.reindex(s31_20.index)["mean_delta"] * 100.0,
        "SCP2849_lin_FDR": s28_lin.reindex(s31_20.index)["FDR_joint"],
        "SCP3116_lin_delta_pp": s31_lin["mean_delta"] * 100.0,
        "SCP3116_lin_FDR": s31_lin["FDR"],
    })
    comp.to_csv(os.path.join(OUT_DIR, "cross_cohort_state_composition_comparison_v1.csv"), index=False)
    print("=== Cross-cohort Accepted-Nucleus Composition (accepted >= 20) ===")
    print(comp[[
        "state_id", "SCP2849_acc20_pairs", "SCP2849_acc20_delta_pp", "SCP2849_acc20_FDR",
        "SCP3116_acc20_pairs", "SCP3116_acc20_delta_pp", "SCP3116_acc20_FDR"
    ]].to_string(index=False))



if __name__ == "__main__":
    compute_conditional_composition()
