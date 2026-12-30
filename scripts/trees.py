#!/usr/bin/env python3
"""Family trees from candidate loci (identity>=0.45, qcov>=0.70), deduped per species-locus.
MAFFT --auto + FastTree (SH-like support). Teacher sequences included as reference."""
import csv, os, subprocess, sys
BASE='/home/hatch/workspace/legume-quinolizidine'
FAMILIES={
 'MLPL':['MLPL2','MLPL6','MLPL345_trio_unit1','MLPL345_trio_unit2','MLPL345_trio_unit3'],
 'IRED':['IRED12_pair_unit1','IRED12_pair_unit2'],
 'CYP':['CYP76E36','CYP71D189','CYP71A168'],
 'CAO':['CAO'],
 'BAHD':['AT','HLT12_pair_unit1','HLT12_pair_unit2'],
 'SDR':['SDR1'],
 'LDC':['LDC'],
}
def main():
    rows=list(csv.DictReader(open(f'{BASE}/main/work/loci_raw.tsv'),delimiter='\t'))
    teachers={}
    name=None;buf=[]
    for line in open(f'{BASE}/main/work/teacher16.faa'):
        if line.startswith('>'):
            if name: teachers[name]=''.join(buf)
            name=line[1:].split('|')[0];buf=[]
        else: buf.append(line.strip())
    if name: teachers[name]=''.join(buf)
    os.makedirs(f'{BASE}/main/work/trees',exist_ok=True)
    summary=[]
    for fam,queries in FAMILIES.items():
        seqs={}
        for q in queries:
            if q in teachers: seqs[f'TEACHER_{q}']=teachers[q]
        cand=[r for r in rows if r['query'] in queries and float(r['identity'])>=0.45 and float(r['qcov'])>=0.70 and r['protein']]
        # dedupe species+locus keep highest identity
        best={}
        for r in cand:
            k=(r['species'],r['contig'],int(r['start'])//2000)
            if k not in best or float(r['identity'])>float(best[k]['identity']): best[k]=r
        for r in sorted(best.values(),key=lambda r:(r['species'],r['contig'],int(r['start']))):
            label=f"{r['species'].replace(' ','_')}|{r['query']}|{r['contig']}_{r['start']}|id{r['identity']}"
            seqs[label]=r['protein'].replace('*','X')
        faa=f'{BASE}/main/work/trees/{fam}.faa'
        with open(faa,'w') as fh:
            for n,s in seqs.items(): fh.write(f'>{n}\n{s}\n')
        aln=f'{BASE}/main/work/trees/{fam}.aln.faa'
        env=dict(os.environ,MAFFT_BINARIES='/tmp/mafft-linux64/mafftdir/libexec')
        with open(aln,'w') as out:
            subprocess.run(['/tmp/mafft-linux64/mafftdir/bin/mafft','--auto','--thread','2',faa],
                           stdout=out,stderr=subprocess.DEVNULL,env=env,check=True)
        nwk=f'{BASE}/main/work/trees/{fam}.nwk'
        with open(aln) as inp, open(nwk,'w') as out:
            subprocess.run([f'{BASE}/main/work/bin/FastTree','-quiet',aln],stdout=out,stderr=subprocess.DEVNULL,check=True)
        summary.append((fam,len(seqs),len(best)))
        print(fam,'seqs',len(seqs),'candidate loci',len(best))
    with open(f'{BASE}/main/work/trees/tree_summary.tsv','w',newline='') as fh:
        w=csv.writer(fh,delimiter='\t'); w.writerow(['family','n_sequences_incl_teacher','n_candidate_loci']); w.writerows(summary)
if __name__=='__main__':
    main()
