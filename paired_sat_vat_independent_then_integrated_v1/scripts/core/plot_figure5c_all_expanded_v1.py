"""Update Figure 5c with all three expanded adipocyte mapping models."""
from pathlib import Path
import hashlib
source=Path(__file__).with_name("plot_figure5c_expanded_v1.py")
code=source.read_text(encoding="utf-8")
code=code.replace('expanded=folder/"stage100_transfer_summary_v1.csv"',
                  'expanded=folder/"three_method_evaluation_v1/stage100_transfer_summary_v1.csv"')
code=code.replace('(new.model=="Seurat") & (new.lineage=="Adipocyte")','(new.lineage=="Adipocyte")')
code=code.replace('assert len(new)==2','assert len(new)==6')
code=code.replace('revised=model=="Seurat" and lin=="Adipocyte"','revised=lin=="Adipocyte"')
code=code.replace('for j in (0,3):\n ax.add_patch(plt.Rectangle((j-.48,-.48),.96,.96,fill=False,edgecolor="#DF781C",lw=2))',
                  'for j in (0,3):\n ax.add_patch(plt.Rectangle((j-.48,-.48),.96,2.96,fill=False,edgecolor="#DF781C",lw=2))')
code=code.replace('figure5c_macro_f1_expanded_adipocyte_v1','figure5c_macro_f1_three_methods_expanded_v1')
code=code.replace('[display[v]+(" *" if v=="Adipocyte" else "") for _ in cohorts for v in lineages]',
                  '[display[v] for _ in cohorts for v in lineages]')
code=code.replace('for j in (0,3):\n ax.add_patch(plt.Rectangle((j-.48,-.48),.96,2.96,fill=False,edgecolor="#DF781C",lw=2))',
                  '')
code=code.replace('Outlined cells: expanded adipocyte reference (5 states); all other cells: original reference.',
                  'Adipocyte: expanded reference; Stromal/ASC and Myeloid/DC: original references.')
code=code.replace("Outlined Seurat adipocyte cells use five-state expanded reference",
                  "Outlined adipocyte columns use five-state expanded reference for all three methods")
exec(compile(code,str(source),"exec"),{"__name__":"figure_replot","__file__":str(source)})
