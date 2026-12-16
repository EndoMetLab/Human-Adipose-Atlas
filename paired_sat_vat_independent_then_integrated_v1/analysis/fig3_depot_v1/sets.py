from pathlib import Path
src=Path('../82_stage106_ko_pathways_v1')
wanted=['GOBP_ADAPTIVE_THERMOGENESIS','HALLMARK_OXIDATIVE_PHOSPHORYLATION','HALLMARK_ADIPOGENESIS','HALLMARK_FATTY_ACID_METABOLISM','GOBP_INSULIN_RECEPTOR_SIGNALING_PATHWAY','REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION','REACTOME_INTEGRIN_CELL_SURFACE_INTERACTIONS','HALLMARK_INFLAMMATORY_RESPONSE']
sets={}
for p in sorted(src.glob('*.gmt')):
    for row in p.read_text(encoding='utf-8').splitlines():
        k,url,*genes=row.split('\t')
        if k in wanted or k.startswith('HALLMARK_'):
            sets[k]=row
assert len(sets)==54
Path('programs.gmt').write_text('\n'.join(sets[k] for k in wanted)+'\n')
Path('enrichment.gmt').write_text('\n'.join(sets.values())+'\n')
for k in wanted: print(k,len(sets[k].split('\t'))-2)
