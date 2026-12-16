"""Reconcile mapped calls and test the two prespecified Stage 103 endpoints."""

from pathlib import Path

import numpy as np
import pandas as pd

out = Path(__file__).resolve().parents[2] / "analysis/79_stage103_scp3116_paired_validation_v1"
state = "ASC.011"
visits = ["Obese", "Weightloss"]
genes = ["GRIA4", "NRCAM", "ABLIM3"]


def exact_pair_p(d):
    def sums(x):
        s = np.array([0.0])
        for z in x:
            s = np.concatenate((s + z, s - z))
        return s

    d = np.asarray(d)
    d = d[np.abs(d) > 1e-12]
    cutoff = abs(d.sum()) - 1e-12
    if cutoff <= 0:
        return 1.0
    i = len(d) // 2
    left, right = sums(d[:i]), np.sort(sums(d[i:]))
    above = len(right) - np.searchsorted(right, cutoff - left, side="left")
    below = np.searchsorted(right, -cutoff - left, side="right")
    return (above.sum() + below.sum()) / (len(left) * len(right))


def paired(frame, value, name, threshold=None, denominator=None, require_state_events=False):
    eligible = frame.loc[frame["denominator_n"] >= 20]
    x = eligible.pivot(index="donor_id", columns="condition", values=value).reindex(columns=visits).dropna()
    y = x["Weightloss"] - x["Obese"]
    events = (
        eligible.pivot(index="donor_id", columns="condition", values="state_n")
        .reindex(index=x.index, columns=visits).sum(axis=1)
        if require_state_events else None
    )
    testable = len(y) >= 6 and (events is None or ((events > 0).sum() >= 4 and events.sum() >= 10))
    report = dict(
        endpoint=name, threshold=threshold, denominator=denominator, n_pairs=len(y),
        mean_before=x["Obese"].mean(), mean_after=x["Weightloss"].mean(), mean_delta=y.mean(),
        median_delta=y.median(), increase_n=int((y > 1e-12).sum()), decrease_n=int((y < -1e-12).sum()),
        tied_n=int((y.abs() <= 1e-12).sum()), testable=testable,
        state_events=int(events.sum()) if events is not None else None, p=exact_pair_p(y) if testable else np.nan,
    )
    changes = x.assign(delta=y, endpoint=name,
                       threshold=np.nan if threshold is None else threshold,
                       denominator=denominator).reset_index()
    return report, changes


def adjust_bh(p):
    i = np.argsort(p)
    q = np.minimum.accumulate((p[i] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    ans = q.copy()
    ans[i] = np.minimum(q, 1.0)
    return ans


asc = pd.read_csv(out / "stage103_asc011_by_donor_v1.csv")
calls = pd.read_csv(out / "stage103_asc_dual_reference_calls_v1.csv.gz")
meta = pd.read_csv(out / "stage103_asc_query_metadata_v1.csv")
assert calls["cell_id"].is_unique and set(calls["cell_id"]) == set(meta["cell_id"])
assert len(calls.merge(meta, on=["cell_id", "donor_id", "condition"], validate="one_to_one")) == len(meta)
assert asc["donor_id"].nunique() == 25 and len(asc) == 100
assert set(asc["condition"]) == set(visits)

reports, changes = [], []


def add(*args, **kwargs):
    result, d = paired(*args, **kwargs)
    reports.append(result)
    changes.append(d)


for c, col in [(0.60, "call060"), (0.80, "call080")]:
    keep = calls["state_CAP"].eq(calls["state_GSE176171"]) & calls["score_CAP"].ge(c) & calls["score_GSE176171"].ge(c)
    assert calls[col].eq(calls["state_CAP"].where(keep, "Unassigned")).all()
    ix = ["donor_id", "condition"]
    s = asc.loc[asc["threshold"] == c].set_index(ix).sort_index()
    recount = calls.assign(accepted_n=calls[col].ne("Unassigned"), state_n=calls[col].eq(state)).groupby(ix).agg(
        lineage_n=("cell_id", "size"), accepted_n=("accepted_n", "sum"), state_n=("state_n", "sum")
    ).sort_index()
    pd.testing.assert_frame_equal(s[recount.columns], recount)
    x = s.reset_index()
    for den in ("lineage_n", "accepted_n"):
        x["denominator_n"] = x[den]
        x["value"] = x["state_n"] / x[den].replace(0, np.nan)
        add(x, "value", state, c, den, True)
    x["denominator_n"] = x["lineage_n"]
    x["value"] = x["accepted_n"] / x["lineage_n"]
    add(x, "value", "ASC_mapping_coverage", c, "lineage_n")

program = pd.read_csv(out / "stage103_neural_program_by_donor_v1.csv")
for den, p in program.groupby("denominator"):
    x = p.assign(denominator_n=p["lineage_n"])
    add(x, "panel", "Neural_adhesion_panel", denominator=den)
    if den == "all_adipocyte_lineage":
        add(p.assign(denominator_n=p["depth1000_n"]), "panel_depth1000",
            "Neural_adhesion_depth1000_panel", denominator=den)
        for g in genes:
            add(x, g, g, denominator=den)
            add(x, f"{g}_detected", f"{g}_detected", denominator=den)

report = pd.DataFrame(reports)
report["primary"] = (
    report["endpoint"].eq(state) & report["threshold"].eq(0.60) & report["denominator"].eq("lineage_n")
) | (
    report["endpoint"].eq("Neural_adhesion_panel") & report["denominator"].eq("all_adipocyte_lineage")
)
report["primary_FDR"] = np.nan
tested = report["primary"] & report["testable"]
if tested.any():
    report.loc[tested, "primary_FDR"] = adjust_bh(report.loc[tested, "p"].to_numpy())
report["gene_panel_diagnostic_FDR"] = np.nan
tested = report["endpoint"].isin(genes) & report["testable"]
if tested.any():
    report.loc[tested, "gene_panel_diagnostic_FDR"] = adjust_bh(report.loc[tested, "p"].to_numpy())
report.to_csv(out / "stage103_paired_tests_v1.csv", index=False)
pd.concat([d for d in changes if not d.empty], ignore_index=True).to_csv(
    out / "stage103_paired_donor_deltas_v1.csv", index=False
)
print(report[["endpoint", "threshold", "denominator", "n_pairs", "mean_before", "mean_after", "mean_delta",
              "increase_n", "decrease_n", "p", "primary_FDR"]].to_string(index=False))
