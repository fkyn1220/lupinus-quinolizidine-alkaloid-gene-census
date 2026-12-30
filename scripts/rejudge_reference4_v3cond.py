#!/usr/bin/env python3
"""Re-judge teacher4 genes (MLPL1/HYD/IRED3/MLPL7) under v3 conditions, core 20 + outgroup 5.
v3 conditions: whole-genome miniprot -M 3 -p 0.5 -N 200 --outn=200 --outs=0.15 --outc=0.1 --trans;
locus-region (+/-300kb around best locus) miniprot -M 0 -p 0.3 -N 200 --outn=200 --outs=0.15 --outc=0.1;
upstream-ATG extension <=15aa for B failing only start-M. Same A/B/C/D/U thresholds as classify4/v3.
Sophora whole-genome: reuse teacher4 output (4-split, --outn=100) due to OOM; region search added.
MLPL7: extra-copy definition as in teacher4."""
import csv, gzip, os, re, subprocess
from collections import Counter
BASE='/home/hatch/workspace/legume-quinolizidine'
MP=f'{BASE}/main/work/bin/miniprot'
OUT=f'{BASE}/main/final/work/miniprot'
FRAGMENTED={'Retama dasycarpa','Retama sphaerocarpa'}
GENES=['MLPL1','HYD','IRED3','MLPL7']

def run_whole(key):
    trans=f'{OUT}/{key}.trans.faa'
    if os.path.exists(trans) and os.path.getsize(trans)>0: return
    if key=='Sophora_flavescens':
        # reuse teacher4 4-split output
        import shutil
        shutil.copy(f'{BASE}/main/teacher4/work/miniprot/{key}.trans.faa',trans)
        shutil.copy(f'{BASE}/main/teacher4/work/miniprot/{key}.paf',f'{OUT}/{key}.paf')
        print('REUSE Sophora teacher4 whole-genome (outn=100, 4-split)'); return
    gz=f'{BASE}/main/work/genomes/{key}.fna.gz'
    print('RUN',key,flush=True)
    r=subprocess.run([MP,'-t2','-M','3','-p','0.5','-N','200','--outn=200','--outs=0.15','--outc=0.1','--trans',gz,f'{BASE}/main/final/work/query.faa'],
                     capture_output=True,text=True)
    if r.returncode!=0:
        print('FAIL',key,r.stderr[-500:]); raise SystemExit(1)
    open(trans,'w').write(r.stdout)
    open(f'{OUT}/{key}.paf','w').write('\n'.join(l for l in r.stdout.splitlines() if not l.startswith('##STA'))+'\n')

def parse_trans(text,contig_override=None,offset=0):
    proteins={}; lines=text.splitlines()
    for i,l in enumerate(lines):
        if l.startswith('##STA\t') and i>0:
            p=lines[i-1].split('\t'); proteins[(p[0],p[5],p[7],p[8])]=l.split('\t',1)[1]
    hits=[]
    for line in lines:
        if line.startswith('#') or not line.strip(): continue
        f=line.split('\t')
        if len(f)<12: continue
        tags={}
        for t in f[12:]:
            m=re.match(r'(\w+):[iZf]:(.*)',t)
            if m: tags[m.group(1)]=m.group(2)
        qlen=int(f[1]); prot=proteins.get((f[0],f[5],f[7],f[8]),'').rstrip('*')
        hits.append(dict(query=f[0].split('|')[0],qlen=qlen,qcov=round((int(f[3])-int(f[2]))/qlen,3),
            strand=f[4],contig=contig_override or f[5],contig_len=int(f[6])+(offset if contig_override else 0),
            start=int(f[7])+offset,end=int(f[8])+offset,
            identity=round(int(f[9])/int(f[10]),3) if int(f[10]) else 0,score=int(tags.get('AS',0)),
            frameshift=int(tags.get('fs',0)),stop=int(tags.get('st',0)),
            prot_len=len(prot),prot_start=prot[:1],protein=prot,source='whole'))
    return hits

def lid(h): return (h['contig'],h['start']//2000)
def cand(hits,g):
    out=[h for h in hits if h['query']==g and h['identity']>=0.35 and h['qcov']>=0.30]
    best={}
    for h in out:
        k=lid(h)
        if k not in best or h['score']>best[k]['score']: best[k]=h
    return sorted(best.values(),key=lambda h:(-h['identity'],-h['score']))
def counts(hits,g):
    c=cand(hits,g)
    if not c: return 0,0
    best=max(h['identity'] for h in c)
    ortho={lid(h) for h in c if h['identity']>=0.50 and h['qcov']>=0.70 and h['identity']>=best-0.20}
    return len(ortho),len({lid(h) for h in c})

# genome contig extraction (cache per species, only needed contigs)
def contig_seqs(key,wanted):
    seqs={}; cur=None; buf=[]
    with gzip.open(f'{BASE}/main/work/genomes/{key}.fna.gz','rt') as fh:
        for line in fh:
            if line.startswith('>'):
                if cur in wanted: seqs[cur]=''.join(buf).upper()
                cur=line[1:].split()[0]; buf=[]
                if len(seqs)==len(wanted): break
            elif cur in wanted: buf.append(line.strip())
    if cur in wanted and cur not in seqs: seqs[cur]=''.join(buf).upper()
    return seqs

comp=str.maketrans('ACGTNacgtn','TGCANtgcan')
def rc(s): return s.translate(comp)[::-1].upper()
teachers={}
name=None
for line in open(f'{BASE}/main/final/work/query.faa'):
    if line.startswith('>'): name=line[1:].split('|')[0]; teachers[name]=''
    elif name: teachers[name]+=line.strip()
os.makedirs(f'{BASE}/main/final/work/teachers',exist_ok=True)
for g,s in teachers.items():
    open(f'{BASE}/main/final/work/teachers/{g}.faa','w').write(f'>{g}\n{s}\n')

def upstream_atg(key,seq,h,gene):
    lo=max(0,h['start']-50000); hi=min(len(seq),h['end']+50000)
    region=seq[lo:hi]
    rf=f'{BASE}/main/final/work/regions/{key}_{gene}_{h["contig"]}_{h["start"]}.fa'
    os.makedirs(os.path.dirname(rf),exist_ok=True)
    open(rf,'w').write(f'>{h["contig"]}\n{region}\n')
    g=subprocess.run([MP,'-t2','-M','0','-p','0.3','--outn=3','--outs=0.5','--gff',rf,f'{BASE}/main/final/work/teachers/{gene}.faa'],
                     capture_output=True,text=True).stdout
    cds=[];state=0
    for line in g.splitlines():
        if line.startswith('##PAF'):
            if state==1: break
            state=1; continue
        if state==1 and '\tCDS\t' in line:
            f=line.split('\t'); cds.append((int(f[3])-1,int(f[4]),f[6]))
    if not cds: return None,'no_CDS_in_region_gff'
    if cds[0][2]=='+':
        start=min(c[0] for c in cds); pos=start-3
        while pos>=max(0,start-900):
            cod=region[pos:pos+3]
            if cod in ('TAA','TAG','TGA'): break
            if cod=='ATG':
                ext=(start-pos)//3
                return (ext if ext<=15 else None),f'upstream_ATG_ext_{ext}aa'
            pos-=3
        return None,f'no_upstream_ATG_first_codon_{region[start:start+3]}'
    else:
        end=max(c[1] for c in cds); pos=end
        while pos<min(len(region),end+900):
            cod=rc(region[pos:pos+3])
            if cod in ('TAA','TAG','TGA'): break
            if cod=='ATG':
                ext=(pos+3-end)//3
                return (ext if ext<=15 else None),f'upstream_ATG_ext_{ext}aa'
            pos+=3
        return None,f'no_upstream_ATG_first_codon_{rc(region[end-3:end])}'

# synteny support from v3 ledgers (core+outgroup)
syn={}
for fn in ('main/v3/cell_ledger_400_v3.tsv','main/v3/outgroup_cells_100_v3.tsv'):
    for r in csv.DictReader(open(f'{BASE}/{fn}'),delimiter='\t'):
        if r['contig'] and r['state'] in 'ABC':
            syn.setdefault(r['species'],[]).append((r['contig'],int(r['start'])))
def syn_ok(sp,h):
    return any(c==h['contig'] and 2000<abs(s-h['start'])<=300000 for c,s in syn.get(sp,[]))

def state_of(sp,h):
    disrupted=h['frameshift']>0 or h['stop']>0
    edge=min(h['start'],h['contig_len']-h['end'])
    if disrupted and h['identity']>=0.70 and h['qcov']>=0.70 and sp['assembly_level'] in ('Chromosome','Complete Genome') and edge>10000 and syn_ok(sp['species'],h):
        return 'C'
    if not disrupted and h['qcov']>=0.90 and h['prot_start']=='M' and h['identity']>=0.45 and 0.85<=h['prot_len']/h['qlen']<=1.15:
        return 'A'
    return 'B'

manifest=list(csv.DictReader(open(f'{BASE}/main/work/species_manifest.tsv'),delimiter='\t'))
cells=[]; loci=[]
for sp in manifest:
    key=sp['species'].replace(' ','_').replace('.','')
    run_whole(key)
    hits=parse_trans(open(f'{OUT}/{key}.trans.faa').read())
    # region search: anchor = best locus per gene (MLPL7 anchor = MLPL3 best)
    anchors={}
    for g in GENES+['MLPL3']:
        c=cand(hits,g)
        if c: anchors[g]=c[0]
    wanted={anchors[g]['contig'] for g in anchors}
    seqs=contig_seqs(key,wanted) if wanted else {}
    region_hits=[]
    for g in GENES:
        a=anchors.get(g) or (anchors.get('MLPL3') if g=='MLPL7' else None)
        if not a or a['contig'] not in seqs: continue
        seq=seqs[a['contig']]
        lo=max(0,a['start']-300000); hi=min(len(seq),a['end']+300000)
        rf=f'{BASE}/main/final/work/regions/{key}_{g}_pm300kb.fa'
        os.makedirs(os.path.dirname(rf),exist_ok=True)
        open(rf,'w').write(f'>{a["contig"]}\n{seq[lo:hi]}\n')
        r=subprocess.run([MP,'-t2','-M','0','-p','0.3','-N','200','--outn=200','--outs=0.15','--outc=0.1','--trans',rf,
                          f'{BASE}/main/final/work/query.faa'],capture_output=True,text=True)
        for h in parse_trans(r.stdout,contig_override=a['contig'],offset=lo):
            h['contig_len']=len(seq); h['source']='region_relaxed'
            region_hits.append(h)
    allhits=hits+region_hits
    quality_ok=sp['assembly_level']!='Contig' and sp['species'] not in FRAGMENTED
    for g in GENES:
        c=cand(allhits,g); oc,pc=counts(allhits,g); note=''
        h=c[0] if c else None
        if g=='MLPL7':
            by={}
            for gg in ('MLPL7','MLPL3','MLPL5'):
                for hh in cand(allhits,gg): by.setdefault(lid(hh),{})[gg]=hh
            extra=[]
            for k,d in by.items():
                if 'MLPL7' in d and d['MLPL7']['identity']>d.get('MLPL3',{'identity':0})['identity'] and d['MLPL7']['identity']>d.get('MLPL5',{'identity':0})['identity']:
                    extra.append(d['MLPL7'])
            extra.sort(key=lambda x:(-x['identity'],-x['score']))
            oc=len({lid(x) for x in extra if x['identity']>=0.50 and x['qcov']>=0.70})
            pc=len(by)
            if extra:
                h=extra[0]; note='MLPL7-like extra copy: locus identity to MLPL7 exceeds MLPL3/MLPL5 at same locus'
            else:
                h=None; note='no MLPL7-like extra copy distinct from MLPL3/5 loci (MLPL3/5/7 loci detected: %d); not proof of absence'%len(by)
        if h is not None:
            st=state_of(sp,h)
            # upstream ATG rescue: B failing only start-M
            if st=='B' and h['frameshift']==0 and h['stop']==0 and h['qcov']>=0.90 and h['identity']>=0.45 and h['prot_start']!='M':
                seq=seqs.get(h['contig']) or contig_seqs(key,{h['contig']}).get(h['contig'],'')
                if seq:
                    ext,info=upstream_atg(key,seq,h,g)
                    if ext is not None and 0.85<=(h['prot_len']+ext)/h['qlen']<=1.15:
                        st='A'; note=(note+'; ' if note else '')+info+'; full-length by upstream ATG extension (v3 condition)'
                    else:
                        note=(note+'; ' if note else '')+info
            if h.get('source')=='region_relaxed':
                note=(note+'; ' if note else '')+'best locus from region relaxed search (+/-300kb, -p 0.3)'
            cells.append(dict(species=sp['species'],tribe=sp['tribe'],scope=sp['scope'],assembly=sp['accession'],assembly_level=sp['assembly_level'],
                gene=g,state=st,reason={'A':'full_length_candidate','B':'partial_or_disrupted_candidate','C':'locus_disruption_synteny_supported'}[st],
                identity=h['identity'],qcov=h['qcov'],contig=h['contig'],start=h['start'],end=h['end'],strand=h['strand'],
                frameshift=h['frameshift'],stop=h['stop'],prot_len=h['prot_len'],
                ortholog_locus_count=max(1,oc) if g!='MLPL7' else oc,paralog_total_loci=pc,
                locus_count_note='MLPL7: extra-copy loci (id7>id3,id5); paralog=MLPL345/7 loci total' if g=='MLPL7' else 'identity>=0.50,qcov>=0.70,within 0.20 of best',
                note=note))
        else:
            st='D' if quality_ok else 'U'
            cells.append(dict(species=sp['species'],tribe=sp['tribe'],scope=sp['scope'],assembly=sp['accession'],assembly_level=sp['assembly_level'],
                gene=g,state=st,reason='not_detected_sufficient_quality' if st=='D' else 'assembly_quality_insufficient_for_D',
                identity='',qcov='',contig='',start='',end='',strand='',frameshift='',stop='',prot_len='',
                ortholog_locus_count=0 if st=='D' else '',paralog_total_loci=pc if st=='D' else '',
                locus_count_note='0 detected under v3 conditions (not proof of absence)' if st=='D' else 'not countable: assembly quality',
                note=note or 'no candidate identity>=0.35 qcov>=0.30 under v3 conditions'))
        for hh in c:
            loci.append(dict(species=sp['species'],scope=sp['scope'],query=g,identity=hh['identity'],qcov=hh['qcov'],contig=hh['contig'],
                start=hh['start'],end=hh['end'],strand=hh['strand'],frameshift=hh['frameshift'],stop=hh['stop'],
                prot_len=hh['prot_len'],source=hh['source'],protein=hh['protein']))
    print(sp['species'],Counter(c['state'] for c in cells if c['species']==sp['species']),flush=True)

with open(f'{BASE}/main/final/work/teacher4_v3cond_cells_100.tsv','w',newline='') as fh:
    w=csv.DictWriter(fh,fieldnames=list(cells[0].keys()),delimiter='\t'); w.writeheader(); w.writerows(cells)
with open(f'{BASE}/main/final/work/candidate_loci_teacher4_v3cond.tsv','w',newline='') as fh:
    w=csv.DictWriter(fh,fieldnames=[k for k in loci[0] if k!='protein'],delimiter='\t',extrasaction='ignore'); w.writeheader(); w.writerows(loci)
with open(f'{BASE}/main/final/work/candidate_models_teacher4_v3cond.faa','w') as fh:
    for r in loci: fh.write(f">{r['species'].replace(' ','_')}|{r['query']}|{r['contig']}:{r['start']}-{r['end']}({r['strand']})|id={r['identity']}|qcov={r['qcov']}\n{r['protein']}\n")
print('core',Counter(c['state'] for c in cells if c['scope']=='core_genistoid'))
print('outgroup',Counter(c['state'] for c in cells if c['scope']=='outgroup'))
for g in GENES: print(g,'core',Counter(c['state'] for c in cells if c['gene']==g and c['scope']=='core_genistoid'),
                           'out',Counter(c['state'] for c in cells if c['gene']==g and c['scope']=='outgroup'))
