#!/usr/bin/env python3
"""Synteny record: co-location of assigned teacher loci (<=300kb, <=1Mb) per species.
Reference (L. angustifolius teacher): MLPL345 trio tandem; IRED1/2 105kb apart;
HLT1/2 tandem; IRED/HLT same LG04 region (~0.4-0.5Mb); CAO/SDR1/IRED3 within 2Mb on LG15
(IRED3 unresolved, excluded). Neighbor-gene synteny not available for unannotated
16/20 core species, so teacher-locus co-location is the recorded proxy."""
import csv, itertools
BASE='/home/hatch/workspace/legume-quinolizidine'
cells=list(csv.DictReader(open(f'{BASE}/main/work/cells_raw.tsv'),delimiter='\t'))
placed=[c for c in cells if c['contig']]
species=[]
for c in cells:
    if c['species'] not in species: species.append(c['species'])
rows=[]
for sp in species:
    cc=[c for c in placed if c['species']==sp]
    for a,b in itertools.combinations(cc,2):
        if a['contig']==b['contig']:
            d=abs(int(a['start'])-int(b['start']))
            if d<=1000000:
                rows.append(dict(species=sp,gene_a=a['gene'],gene_b=b['gene'],contig=a['contig'],
                                 distance_bp=d,within_300kb='yes' if d<=300000 else 'no'))
with open(f'{BASE}/main/synteny_colocation.tsv','w',newline='') as fh:
    w=csv.DictWriter(fh,fieldnames=['species','gene_a','gene_b','contig','distance_bp','within_300kb'],delimiter='\t')
    w.writeheader(); w.writerows(rows)
from collections import Counter
print('pairs <=1Mb:',len(rows))
print(Counter((r['gene_a'],r['gene_b']) for r in rows if r['within_300kb']=='yes'))
for r in rows:
    if r['within_300kb']=='yes': print(r)
