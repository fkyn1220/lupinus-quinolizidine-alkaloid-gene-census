#!/usr/bin/env python3
"""Parse miniprot PAF+trans outputs into hit table."""
import csv, os, re, sys
BASE='/home/hatch/workspace/legume-quinolizidine/main/work'

def parse_species(key):
    paf=f'{BASE}/miniprot/{key}.paf'
    trans=f'{BASE}/miniprot/{key}.trans.faa'
    # trans file: PAF lines each followed by ##STA\tprotein
    proteins={}
    if os.path.exists(trans):
        lines=open(trans).read().splitlines()
        for i,l in enumerate(lines):
            if l.startswith('##STA\t') and i>0:
                prev=lines[i-1].split('\t')
                if len(prev)>=9:
                    proteins[(prev[0],prev[5],prev[7],prev[8])]=l.split('\t',1)[1]
    hits=[]
    if not os.path.exists(paf):
        return hits
    for line in open(paf):
        f=line.rstrip('\n').split('\t')
        if len(f)<12: continue
        q=f[0]; gene=q.split('|')[0]
        tags={}
        for t in f[12:]:
            m=re.match(r'(\w+):[iZf]:(.*)',t)
            if m: tags[m.group(1)]=m.group(2)
        qlen=int(f[1]); qs=int(f[2]); qe=int(f[3])
        matches=int(f[9]); alnlen=int(f[10])
        prot=proteins.get((f[0],f[5],f[7],f[8]),'')
        hits.append(dict(species_key=key,query=gene,query_full=q,qlen=qlen,qstart=qs,qend=qe,
            qcov=round((qe-qs)/qlen,3),strand=f[4],contig=f[5],contig_len=int(f[6]),
            start=int(f[7]),end=int(f[8]),identity=round(matches/alnlen,3) if alnlen else 0,
            score=int(tags.get('AS',0)),frameshift=int(tags.get('fs',0)),stop=int(tags.get('st',0)),
            da=int(tags.get('da',0)),do=int(tags.get('do',0)),
            prot_len=len(prot),prot_start=prot[:1],protein=prot))
    return hits

if __name__=='__main__':
    keys=sys.argv[1:]
    allhits=[]
    for k in keys: allhits+=parse_species(k)
    out=f'{BASE}/hits_all.tsv'
    fields=[c for c in allhits[0].keys() if c!='protein'] if allhits else []
    with open(out,'w',newline='') as fh:
        w=csv.DictWriter(fh,fieldnames=fields,delimiter='\t',extrasaction='ignore')
        w.writeheader(); w.writerows(allhits)
    print(len(allhits),'hits ->',out)
