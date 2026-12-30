#!/usr/bin/env python3
"""Classify 400 core cells (+100 outgroup) A/B/C/D/U from miniprot hits.
Operationalization of P0 protocol (02_judgment_protocol.md), fixed before seeing full results:
- candidate locus: identity>=0.35 and qcov>=0.30
- ortholog locus choice: highest identity (not bits alone); ties by score
- A: qcov>=0.90, fs=0, st=0, protein starts M, length ratio 0.85-1.15, identity>=0.45
- C: fs>0 or st>0, identity>=0.70, qcov>=0.70, chromosome-level assembly,
     locus >10kb from contig ends, AND synteny support (another teacher locus
     within 300kb on same contig, or tandem-unit context). Else disrupted -> B.
- B: candidate exists but A/C conditions not met
- D: no candidate, positive control (LDC or >=8 other genes candidate) detected,
     assembly not contig-level and not fragmented Retama spp.
- U: otherwise; teacher-unresolved genes always U.
Pair/trio genes: distinct loci assigned greedily by identity; unmatched gene
  -> D/U (copy not detected as separate locus), noted as copy-number observation.
"""
import csv, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from parse_paf import parse_species

BASE='/home/hatch/workspace/legume-quinolizidine'
GENES=['LDC','CAO','MLPL2','MLPL6','AT','CYP76E36','MLPL4','MLPL5','HYD','MLPL1','MLPL3','MLPL7','IRED3','IRED1','IRED2','CYP71D189','SDR1','CYP71A168','HLT1','HLT2']
UNRESOLVED={'HYD','MLPL1','MLPL7','IRED3'}
QUERY={'MLPL3':'MLPL345_trio_unit','MLPL4':'MLPL345_trio_unit','MLPL5':'MLPL345_trio_unit',
       'IRED1':'IRED12_pair_unit','IRED2':'IRED12_pair_unit','HLT1':'HLT12_pair_unit','HLT2':'HLT12_pair_unit'}
GROUPS=[(['MLPL3','MLPL4','MLPL5'],'MLPL345_trio_unit'),(['IRED1','IRED2'],'IRED12_pair_unit'),(['HLT1','HLT2'],'HLT12_pair_unit')]
FRAGMENTED={'Retama dasycarpa','Retama sphaerocarpa'}

def key_of(species): return species.replace(' ','_').replace('.','')

def locus_id(h): return (h['contig'],h['start']//2000)  # merge same locus hits

def candidates(hits, queries):
    out=[]
    for h in hits:
        if any(h['query'].startswith(q) for q in queries) and h['identity']>=0.35 and h['qcov']>=0.30:
            out.append(h)
    # dedupe same locus+query keep best score
    best={}
    for h in out:
        k=(h['query'],locus_id(h))
        if k not in best or h['score']>best[k]['score']: best[k]=h
    return sorted(best.values(), key=lambda h:(-h['identity'],-h['score']))

def synteny_support(h, all_loci):
    for o in all_loci:
        if o is h: continue
        if o['contig']==h['contig'] and abs(o['start']-h['start'])<=300000 and locus_id(o)!=locus_id(h):
            return True
    return False

def locus_counts(hits, queries, grouped=False):
    """(ortholog_grade_loci, paralog_total_loci) distinct loci.
    Ortholog-grade: identity>=0.50, qcov>=0.70, identity within 0.20 of best hit.
    Paralog total: identity>=0.35, qcov>=0.30. Distinct loci merged within 2kb bins."""
    cand=candidates(hits,queries)
    if not cand: return 0,0
    best=max(h['identity'] for h in cand)
    if grouped:
        ortho={locus_id(h) for h in cand if h['identity']>=0.50 and h['qcov']>=0.50}
    else:
        ortho={locus_id(h) for h in cand if h['identity']>=0.50 and h['qcov']>=0.70 and h['identity']>=best-0.20}
    total={locus_id(h) for h in cand}
    return len(ortho),len(total)

def state_of(h, species_row, all_loci):
    if h is None: return None
    disrupted = h['frameshift']>0 or h['stop']>0
    edge = min(h['start'], h['contig_len']-h['end'])
    if disrupted and h['identity']>=0.70 and h['qcov']>=0.70 and species_row['assembly_level'] in ('Chromosome','Complete Genome') and edge>10000 and synteny_support(h, all_loci):
        return 'C'
    if (not disrupted and h['qcov']>=0.90 and h['prot_start']=='M' and h['identity']>=0.45
            and 0.85 <= h['prot_len']/h['qlen'] <= 1.15):
        return 'A'
    return 'B'

def main():
    manifest=list(csv.DictReader(open(f'{BASE}/main/work/species_manifest.tsv'),delimiter='\t'))
    cells=[]; locus_rows=[]
    for sp in manifest:
        key=key_of(sp['species'])
        hits=parse_species(key)
        # all candidate loci (for synteny + copy number)
        all_cand=candidates(hits,[g for g in GENES if g not in UNRESOLVED]+['MLPL345','IRED12','HLT12'])
        # positive control
        ldc=candidates(hits,['LDC'])
        genes_with_cand=sum(1 for g in GENES if g not in UNRESOLVED and candidates(hits,[QUERY.get(g,g)]))
        pos_ok = bool(ldc) or genes_with_cand>=8
        quality_ok = sp['assembly_level']!='Contig' and sp['species'] not in FRAGMENTED
        assigned={}  # gene -> hit or None
        notes={}
        grouped=set()
        for genes,prefix in GROUPS:
            grouped.update(genes)
            cand=candidates(hits,[prefix])
            # distinct loci, best hit per locus
            loci={}
            for h in cand:
                lid=locus_id(h)
                if lid not in loci or h['identity']>loci[lid]['identity']: loci[lid]=h
            ranked=sorted(loci.values(),key=lambda h:(-h['identity'],-h['score']))
            for i,g in enumerate(genes):
                if i<len(ranked):
                    assigned[g]=ranked[i]
                    notes[g]=f'pair/trio unit: {len(ranked)} distinct loci for {len(genes)} genes; assignment within unit unresolved'
                else:
                    assigned[g]=None
                    notes[g]=f'pair/trio unit: only {len(ranked)} distinct loci for {len(genes)} genes; separate copy not detected'
        # MLPL2/MLPL6 cross-assignment by relative identity
        cand26=candidates(hits,['MLPL2','MLPL6'])
        loci26={}
        for h in cand26:
            lid=locus_id(h)
            loci26.setdefault(lid,{})[h['query']]=h
        # locus preference: identity diff MLPL2-MLPL6
        pref=[]
        for lid,d in loci26.items():
            i2=d['MLPL2']['identity'] if 'MLPL2' in d else 0
            i6=d['MLPL6']['identity'] if 'MLPL6' in d else 0
            pref.append((i2-i6,lid,d))
        pref.sort(key=lambda x:-x[0])
        used=set()
        if pref:
            d=pref[0][2]; assigned['MLPL2']=d.get('MLPL2') or list(d.values())[0]; used.add(pref[0][1])
            notes['MLPL2']='locus assigned by MLPL2-vs-MLPL6 relative identity'
        rest=[p for p in pref if p[1] not in used]
        if rest:
            rest.sort(key=lambda x:x[0])
            d=rest[0][2]; assigned['MLPL6']=d.get('MLPL6') or list(d.values())[0]
            notes['MLPL6']='locus assigned by MLPL2-vs-MLPL6 relative identity'
        for g in GENES:
            if g in UNRESOLVED or g in grouped or g in ('MLPL2','MLPL6'): continue
            cand=candidates(hits,[g])
            assigned[g]=cand[0] if cand else None
        for g in GENES:
            if g in UNRESOLVED:
                cells.append(dict(species=sp['species'],tribe=sp['tribe'],scope=sp['scope'],assembly=sp['accession'],
                    assembly_level=sp['assembly_level'],gene=g,state='U',reason='teacher_unresolved_conditionB',
                    identity='',qcov='',contig='',start='',end='',strand='',frameshift='',stop='',
                    prot_len='',ortholog_locus_count='',paralog_total_loci='',locus_count_note='teacher_unresolved: not counted',note='candidate_only/missing teacher; no conservation/disruption claim'))
                continue
            h=assigned.get(g)
            if h is not None:
                st=state_of(h,sp,all_cand)
                reason={'A':'full_length_candidate','B':'partial_or_disrupted_candidate','C':'locus_disruption_synteny_supported'}[st]
                cells.append(dict(species=sp['species'],tribe=sp['tribe'],scope=sp['scope'],assembly=sp['accession'],
                    assembly_level=sp['assembly_level'],gene=g,state=st,reason=reason,
                    identity=h['identity'],qcov=h['qcov'],contig=h['contig'],start=h['start'],end=h['end'],
                    strand=h['strand'],frameshift=h['frameshift'],stop=h['stop'],prot_len=h['prot_len'],
                    ortholog_locus_count=max(1,locus_counts(hits,[QUERY.get(g,g)],g in grouped)[0]),
                    paralog_total_loci=locus_counts(hits,[QUERY.get(g,g)],g in grouped)[1],
                    locus_count_note='unit-level distinct loci identity>=0.50 qcov>=0.50, shared within pair/trio' if g in grouped else 'identity>=0.50,qcov>=0.70,within 0.20 of best',
                    note=notes.get(g,'')))
            else:
                if pos_ok and quality_ok:
                    st,reason='D','not_detected_sufficient_quality'
                elif not pos_ok:
                    st,reason='U','positive_control_failed'
                else:
                    st,reason='U','assembly_quality_insufficient_for_D'
                cells.append(dict(species=sp['species'],tribe=sp['tribe'],scope=sp['scope'],assembly=sp['accession'],
                    assembly_level=sp['assembly_level'],gene=g,state=st,reason=reason,
                    identity='',qcov='',contig='',start='',end='',strand='',frameshift='',stop='',
                    prot_len='',ortholog_locus_count=(locus_counts(hits,[QUERY.get(g,g)],g in grouped)[0] if (st=='D' or g in grouped) else ''),
                    paralog_total_loci=(locus_counts(hits,[QUERY.get(g,g)],g in grouped)[1] if (st=='D' or g in grouped) else ''),
                    locus_count_note=('0 detected under search conditions (not proof of absence)' if st=='D' else 'not countable: '+reason),
                    note=notes.get(g,'no candidate identity>=0.35 qcov>=0.30')))
        # locus rows for copy number / trees
        for h in all_cand:
            locus_rows.append(dict(species=sp['species'],scope=sp['scope'],query=h['query'],identity=h['identity'],
                qcov=h['qcov'],contig=h['contig'],start=h['start'],end=h['end'],strand=h['strand'],
                frameshift=h['frameshift'],stop=h['stop'],prot_len=h['prot_len'],protein=h['protein']))
    os.makedirs(f'{BASE}/main/work',exist_ok=True)
    with open(f'{BASE}/main/work/cells_raw.tsv','w',newline='') as fh:
        w=csv.DictWriter(fh,fieldnames=list(cells[0].keys()),delimiter='\t'); w.writeheader(); w.writerows(cells)
    with open(f'{BASE}/main/work/loci_raw.tsv','w',newline='') as fh:
        w=csv.DictWriter(fh,fieldnames=list(locus_rows[0].keys()),delimiter='\t'); w.writeheader(); w.writerows(locus_rows)
    from collections import Counter
    core=[c for c in cells if c['scope']=='core_genistoid']
    print('core cells',len(core),Counter(c['state'] for c in core))
    print('outgroup cells',len(cells)-len(core),Counter(c['state'] for c in cells if c['scope']!='core_genistoid'))
    print('locus rows',len(locus_rows))

if __name__=='__main__':
    main()
