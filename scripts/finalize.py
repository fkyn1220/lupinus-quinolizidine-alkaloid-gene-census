#!/usr/bin/env python3
import csv, os, shutil
BASE='/home/hatch/workspace/legume-quinolizidine'
L1={'Lupinus angustifolius','Lupinus albus','Lupinus luteus','Lupinus cosentinii','Lupinus digitatus','Lupinus hispanicus','Lupinus mutabilis','Lupinus mexicanus','Lupinus microcarpus var. densiflorus'}
OLD={'Lupinus angustifolius','Lupinus albus','Lupinus luteus','Lupinus cosentinii','Lupinus digitatus','Lupinus hispanicus'}
cells=list(csv.DictReader(open(f'{BASE}/main/work/cells_raw.tsv'),delimiter='\t'))
for c in cells:
    c['layer']='Layer1_Lupinus' if c['species'] in L1 else ('Layer2_genistoid' if c['scope']=='core_genistoid' else 'Outgroup')
    c['lupinus_region']='OldWorld' if c['species'] in OLD else ('NewWorld' if c['species'] in L1 else '')
fields=['layer','lupinus_region']+[f for f in cells[0].keys() if f not in ('layer','lupinus_region')]
core=[c for c in cells if c['scope']=='core_genistoid']
out=[c for c in cells if c['scope']!='core_genistoid']
for name,rows in [('cell_ledger_400.tsv',core),('outgroup_cells_100.tsv',out)]:
    with open(f'{BASE}/main/{name}','w',newline='') as fh:
        w=csv.DictWriter(fh,fieldnames=fields,delimiter='\t'); w.writeheader(); w.writerows(rows)
# full-length record
with open(f'{BASE}/main/full_length_record.tsv','w',newline='') as fh:
    w=csv.writer(fh,delimiter='\t')
    w.writerow(['species','layer','gene','state','contig','start','end','strand','identity','qcov','prot_len','frameshift','stop','full_length_model','reason_if_not_full'])
    for c in cells:
        if not c['contig']: continue
        full='yes' if c['state']=='A' else 'no'
        reasons=[]
        if c['state']!='A':
            if c['frameshift'] not in ('0',''): reasons.append(f"frameshift={c['frameshift']}")
            if c['stop'] not in ('0',''): reasons.append(f"inframe_stop={c['stop']}")
            if c['qcov'] and float(c['qcov'])<0.90: reasons.append(f"qcov={c['qcov']}<0.90")
            if not reasons: reasons.append('N-terminal/length model incomplete (start/length criteria)')
        w.writerow([c['species'],c['layer'],c['gene'],c['state'],c['contig'],c['start'],c['end'],c['strand'],
                    c['identity'],c['qcov'],c['prot_len'],c['frameshift'],c['stop'],full,';'.join(reasons)])
# candidate loci without protein + models fasta
loci=list(csv.DictReader(open(f'{BASE}/main/work/loci_raw.tsv'),delimiter='\t'))
with open(f'{BASE}/main/candidate_loci.tsv','w',newline='') as fh:
    w=csv.DictWriter(fh,fieldnames=[f for f in loci[0].keys() if f!='protein'],delimiter='\t',extrasaction='ignore')
    w.writeheader(); w.writerows(loci)
with open(f'{BASE}/main/candidate_models.faa','w') as fh:
    for r in loci:
        if r['protein']:
            fh.write(f">{r['species'].replace(' ','_')}|{r['query']}|{r['contig']}_{r['start']}|id{r['identity']}\n{r['protein']}\n")
# trees copy
os.makedirs(f'{BASE}/main/trees',exist_ok=True)
for f in os.listdir(f'{BASE}/main/work/trees'):
    shutil.copy(f'{BASE}/main/work/trees/{f}',f'{BASE}/main/trees/{f}')
print('core',len(core),'outgroup',len(out),'loci',len(loci))
