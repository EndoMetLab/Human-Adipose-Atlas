"""Uniform Stage 102 longitudinal panels; preserve distinct denominators."""
from pathlib import Path
source=Path(__file__).with_name("plot_scp2849_three_focus_states_v1.py")
code=source.read_text(encoding="utf-8")
code=code.replace('out=src/"focus_three_states_v1"','out=src/"five_unified_panels_v1"')
anchor='plt.rcParams.update({"font.family":"Arial"'
extra='''panels.extend([
 ("Lipid_associated_macrophage","Lipid-associated macrophage","State fraction (% of Myeloid/DC nuclei)",
  composition[(composition.state_id=="MYE.011") & (composition.threshold==.6)].copy(),"fraction",100,
  state_tests[(state_tests.state_id=="MYE.011") & (state_tests.threshold==.6)]),
 ("MAMDC2_F13A1_macrophage","MAMDC2/F13A1 macrophage","State fraction (% of Myeloid/DC nuclei)",
  composition[(composition.state_id=="MYE.012") & (composition.threshold==.6)].copy(),"fraction",100,
  state_tests[(state_tests.state_id=="MYE.012") & (state_tests.threshold==.6)])
])
'''
assert anchor in code
code=code.replace(anchor,extra+anchor)
code=code.replace('if name=="NTN1_ITGA11_ASC": ax.set_ylim(bottom=0)',
                  'if name in ("NTN1_ITGA11_ASC","Lipid_associated_macrophage","MAMDC2_F13A1_macrophage"): ax.set_ylim(bottom=0)')
code=code.replace('NTN1: state fraction, double reference threshold 0.6; denominator all QC stromal lineage nuclei.',
                  'ASC and macrophage state fractions: double reference threshold 0.6; denominator all QC nuclei in respective lineage.')
exec(compile(code,str(source),"exec"),{"__name__":"plot_unified","__file__":str(source)})
