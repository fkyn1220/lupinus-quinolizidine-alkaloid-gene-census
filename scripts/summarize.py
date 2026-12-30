#!/usr/bin/env python3
"""Build matrix + summaries from cells_raw.tsv / loci_raw.tsv."""
import csv, os
from collections import Counter, defaultdict
BASE='/home/hatch/workspace/legume-quinolizidine'
GENES=['LDC','CAO','MLPL2','MLPL6','AT','CYP76E36','MLPL4','MLPL5','HYD','MLPL1','MLPL3','MLPL7','IRED3','IRED1','IRED2','CYP71D189','SDR1','CYP71A168','HLT1','HLT2']
cells=list(csv.DictReader(open(f'{BASE}/main/work/cells_raw.tsv'),delimiter='\t'))
loci=list(csv.DictReader(open(f'{BASE}/main/work/loci_raw.tsv'),delimiter='\t'))
core=[c for c in cells if c['scope']=='core_genistoid']
out=[c for c in cells if c['scope']!='core_genistoid']
species=[]
for c in cells:
    if c['species'] not in species: species.append(c['species'])
# matrix
with open(f'{BASE}/main/species_gene_matrix.tsv','w',newline='') as fh:
    w=csv.writer(fh,delimiter='\t')
    w.writerow(['species','scope','tribe','assembly_level']+GENES)
    meta={}
    for c in cells: meta[c['species']]=(c['scope'],c['tribe'],c['assembly_level'])
    cellmap={(c['species'],c['gene']):(c['state']+('('+c['ortholog_locus_count']+')' if c.get('ortholog_locus_count') not in ('',None) else '')) for c in cells}
    for sp in species:
        w.writerow([sp]+list(meta[sp])+[cellmap[(sp,g)] for g in GENES])
print('CORE 400:',Counter(c['state'] for c in core))
print('CORE judged 320:',Counter(c['state'] for c in core if c['gene'] not in ('HYD','MLPL1','MLPL7','IRED3')))
print('OUTGROUP 100:',Counter(c['state'] for c in out))
print('\nper gene (core 20):')
for g in GENES:
    print(g,dict(Counter(c['state'] for c in core if c['gene']==g)))
print('\nper species (core, judged 16):')
for sp in species:
    cc=[c for c in core if c['species']==sp and c['gene'] not in ('HYD','MLPL1','MLPL7','IRED3')]
    if cc: print(sp,dict(Counter(c['state'] for c in cc)))
print('\nper tribe (core judged):')
for t in sorted(set(c['tribe'] for c in core)):
    cc=[c for c in core if c['tribe']==t and c['gene'] not in ('HYD','MLPL1','MLPL7','IRED3')]
    print(t,len(cc),dict(Counter(c['state'] for c in cc)))
print('\nC cells:')
for c in cells:
    if c['state']=='C': print(c)
print('\nD cells core:')
for c in core:
    if c['state']=='D': print(c['species'],c['gene'],c['note'])
print('\nB cells core:')
for c in core:
    if c['state']=='B': print(c['species'],c['gene'],'id',c['identity'],'qcov',c['qcov'],'fs',c['frameshift'],'st',c['stop'])
# copy number MLPL/IRED distinct loci id>=0.5 qcov>=0.7
print('\ncopy number (distinct loci, identity>=0.50, qcov>=0.70, outs=0.5 search):')
for fam,prefixes in [('MLPL',['MLPL2','MLPL6','MLPL345']),('IRED',['IRED12'])]:
    for sp in species:
        cand=[r for r in loci if r['species']==sp and any(r['query'].startswith(p) for p in prefixes)
              and float(r['identity'])>=0.50 and float(r['qcov'])>=0.70]
        distinct={(r['contig'],int(r['start'])//2000) for r in cand}
        print(fam,sp,len(distinct))
