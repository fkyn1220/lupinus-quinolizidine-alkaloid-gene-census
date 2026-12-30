#!/usr/bin/env python3
"""Final integration: v3 16 units + teacher4 re-judged under v3 conditions = core 400 + outgroup 100."""
import csv, os
from collections import Counter, defaultdict
BASE='/home/hatch/workspace/legume-quinolizidine'
GENE_ORDER=['LDC','CAO','MLPL2','MLPL6','AT','CYP76E36','MLPL4','MLPL5','HYD','MLPL1','MLPL3','MLPL7','IRED3','IRED1','IRED2','CYP71D189','SDR1','CYP71A168','HLT1','HLT2']
TEACHER4={'MLPL1','HYD','IRED3','MLPL7'}

def load(fn): return list(csv.DictReader(open(f'{BASE}/{fn}'),delimiter='\t'))
v3core=load('main/v3/cell_ledger_400_v3.tsv')
v3out=load('main/v3/outgroup_cells_100_v3.tsv')
t4=load('main/final/work/teacher4_v3cond_cells_100.tsv')
t4map={(r['species'],r['gene']):r for r in t4}

def merge(rows):
    out=[]
    for r in rows:
        if r['gene'] in TEACHER4:
            t=t4map[(r['species'],r['gene'])]
            nr=dict(r)
            for k in ('state','reason','identity','qcov','contig','start','end','strand','frameshift','stop','prot_len',
                      'ortholog_locus_count','paralog_total_loci','locus_count_note','note'):
                nr[k]=t[k]
            nr['note']=(nr['note']+'; ' if nr['note'] else '')+'teacher confirmed (Science Table S1/Data S1); judged under v3 conditions'
            out.append(nr)
        else:
            out.append(dict(r))
    return out

core=merge(v3core); outg=merge(v3out)
assert len(core)==400 and len(outg)==100, (len(core),len(outg))
assert all(r['state'] in 'ABCDU' for r in core+outg)
fields=list(core[0].keys())
os.makedirs(f'{BASE}/main/final',exist_ok=True)
for fn,rows in [('cell_ledger_400_final.tsv',core),('outgroup_cells_100_final.tsv',outg)]:
    with open(f'{BASE}/main/final/{fn}','w',newline='') as fh:
        w=csv.DictWriter(fh,fieldnames=fields,delimiter='\t'); w.writeheader(); w.writerows(rows)

# matrix: rows species (Layer1 old, Layer1 new, Layer2, outgroup), cols genes, cell state(locus)
def sp_order(rows):
    seen=[]
    for r in rows:
        if r['species'] not in seen: seen.append(r['species'])
    return seen
def rank(sp,rows):
    r=next(x for x in rows if x['species']==sp)
    if r['layer']=='Layer1_Lupinus': return (0 if r['lupinus_region']=='old_world' else 1, sp)
    if r['layer']=='Layer2_genistoid': return (2,sp)
    return (3,sp)
allrows=core+outg
species=sorted(sp_order(allrows),key=lambda s:rank(s,allrows))
cellmap={(r['species'],r['gene']):r for r in allrows}
with open(f'{BASE}/main/final/species_gene_matrix_final.tsv','w',newline='') as fh:
    w=csv.writer(fh,delimiter='\t')
    w.writerow(['species','layer','lupinus_region','tribe','assembly_level']+GENE_ORDER)
    for sp in species:
        r0=next(x for x in allrows if x['species']==sp)
        row=[sp,r0['layer'],r0['lupinus_region'],r0['tribe'],r0['assembly_level']]
        for g in GENE_ORDER:
            c=cellmap[(sp,g)]
            loc=c['ortholog_locus_count'] if c['ortholog_locus_count']!='' else '-'
            row.append(f"{c['state']}({loc})")
        w.writerow(row)

# breakdowns
def cnt(rows): 
    c=Counter(r['state'] for r in rows); return {s:c.get(s,0) for s in 'ABCDU'}
summary={}
summary['core400']=cnt(core)
summary['outgroup100']=cnt(outg)
summary['layer1_180']=cnt([r for r in core if r['layer']=='Layer1_Lupinus'])
summary['layer1_old_120']=cnt([r for r in core if r['lupinus_region']=='old_world'])
summary['layer1_new_60']=cnt([r for r in core if r['lupinus_region']=='new_world'])
summary['layer2_220']=cnt([r for r in core if r['layer']=='Layer2_genistoid'])
for g in GENE_ORDER:
    summary[f'gene_{g}']=cnt([r for r in core if r['gene']==g])
# QA type (phenotype.tsv, species_measured only for named types; others unclassified)
phen={}
for r in load('phenotype.tsv'):
    phen[r['species']]=(r['qa_type'],r['evidence_level'])
type_groups=defaultdict(list)
for r in core:
    qt,ev=phen.get(r['species'],('not_in_phenotype_table',''))
    if qt=='cytisine_alpha_pyridone' and ev=='species_measured': grp='cytisine_measured'
    elif qt=='matrine' and ev=='species_measured': grp='matrine_measured'
    elif r['layer']=='Layer1_Lupinus': grp='lupinus_lupanine_sparteine_range'
    else: grp='other_or_unmeasured'
    type_groups[grp].append(r)
for grp,rows in type_groups.items():
    sps=sorted({r['species'] for r in rows})
    summary[f'type_{grp} ({len(sps)}sp: {", ".join(sps)})']=cnt(rows)
# per species
for sp in species:
    summary[f'species_{sp}']=cnt([r for r in allrows if r['species']==sp])
with open(f'{BASE}/main/final/breakdown_summary.tsv','w',newline='') as fh:
    w=csv.writer(fh,delimiter='\t'); w.writerow(['group','n','A','B','C','D','U'])
    for k,v in summary.items():
        w.writerow([k,sum(v.values()),v['A'],v['B'],v['C'],v['D'],v['U']])
for k,v in summary.items(): print(k,sum(v.values()),v)
# B/C/D/U detail lists
for st in 'BCDU':
    rows=[r for r in core if r['state']==st]
    print(st,len(rows),[(r['species'],r['gene']) for r in rows])
