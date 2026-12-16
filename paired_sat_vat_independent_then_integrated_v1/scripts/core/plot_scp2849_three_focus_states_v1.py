"""Stage 102 donor-paired longitudinal panels, using published result tables."""
from pathlib import Path
import hashlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parents[2]
src=root/"analysis/78_stage102_scp2849_longitudinal_v1"
out=src/"focus_three_states_v1"
out.mkdir(exist_ok=True)
program=pd.read_csv(src/"stage102_program_by_donor_visit_v1.csv")
composition=pd.read_csv(src/"stage102_composition_by_donor_visit_v1.csv")
program_tests=pd.read_csv(src/"stage102_paired_program_tests_v1.csv")
state_tests=pd.read_csv(src/"stage102_paired_state_tests_v1.csv")
visits=["visit1","visit2","visit3"]
panels=[
 ("NTN1_ITGA11_ASC","NTN1/ITGA11 ECM ASC", "State fraction (% of Stromal/ASC nuclei)",
  composition[(composition.state_id=="ASC.011") & (composition.threshold==.6)].copy(),"fraction",100,
  state_tests[(state_tests.state_id=="ASC.011") & (state_tests.threshold==.6)]),
 ("Neural_adhesion_program","Neural-adhesion marker program","Mean log1p(CP10K)\nacross adipocyte nuclei",
  program[program.state_id=="legacy_neural_adhesion"].copy(),"value",1,
  program_tests[program_tests.state_id=="legacy_neural_adhesion"]),
 ("IGF1_PCK1_program","IGF1/PCK1 marker program","Mean log1p(CP10K)\nacross adipocyte nuclei",
  program[program.state_id=="ADP.005"].copy(),"value",1,
  program_tests[program_tests.state_id=="ADP.005"])
]
plt.rcParams.update({"font.family":"Arial","svg.fonttype":"none","axes.spines.top":False,
 "axes.spines.right":False,"font.size":10})
for name,title,ylabel,frame,value,scale,tests in panels:
    assert not frame.duplicated(["donor","visit"]).any()
    pivot=frame.pivot(index="donor",columns="visit",values=value).reindex(columns=visits).dropna()*scale
    assert len(pivot)==14 and tests.loc[tests.contrast=="v3_v1","n_pairs"].item()==14
    fdr=tests.loc[tests.contrast=="v3_v1","FDR"].item()
    fig,ax=plt.subplots(figsize=(4.25,3.65))
    x=np.arange(3)
    for row in pivot.to_numpy(): ax.plot(x,row,color="#AEBBC9",lw=.9,alpha=.65,zorder=1)
    means=pivot.mean(); sem=pivot.sem()
    ax.errorbar(x,means,yerr=sem,color="#2873A5",marker="o",markersize=5,lw=2,capsize=3,zorder=3)
    ax.set_xticks(x,["V1\nBaseline","V2\nSurgery","V3\n~2-year follow-up"],fontweight="bold")
    ax.set_ylabel(ylabel,fontweight="bold")
    ax.set_title(title,fontweight="bold",pad=12)
    ax.text(.5,.98,f"V3 vs V1: FDR = {fdr:.3g}",transform=ax.transAxes,
            ha="center",va="top",fontsize=9,
            bbox=dict(facecolor="white",edgecolor="#CFD8E0",boxstyle="round,pad=.25"))
    ax.grid(axis="y",color="#E5EBEF",lw=.7)
    ax.set_axisbelow(True)
    if name=="NTN1_ITGA11_ASC": ax.set_ylim(bottom=0)
    fig.tight_layout()
    stem=out/("SCP2849_"+name+"_v1")
    fig.savefig(str(stem)+".png",dpi=450,bbox_inches="tight",facecolor="white")
    fig.savefig(str(stem)+".svg",bbox_inches="tight",facecolor="white")
    plt.close(fig)
    pivot.to_csv(str(stem)+"_donor_values.csv")
files=["stage102_program_by_donor_visit_v1.csv","stage102_composition_by_donor_visit_v1.csv",
       "stage102_paired_program_tests_v1.csv","stage102_paired_state_tests_v1.csv"]
(out/"reproducibility.txt").write_text(
 "Replot Stage 102: 14 complete matched donors; grey donor lines; blue mean +/- SEM. FDR from original paired tests.\n"
 "NTN1: state fraction, double reference threshold 0.6; denominator all QC stromal lineage nuclei.\n"
 "Neural program: GRIA4/NRCAM/ABLIM3, not a mapped state fraction. IGF1/PCK1 program: IGF1/PCK1/G0S2/SAA1.\n"
 "Programs mean log1p(CP10K) across all adipocyte nuclei, then genes per donor; not direct cell fractions.\n"
 "V2 follows lifestyle weight loss and is sampled at surgery; V3 approximately two years after surgery.\n"+
 "\n".join(f"{f} SHA256 {hashlib.sha256((src/f).read_bytes()).hexdigest()}" for f in files),encoding="utf-8")
