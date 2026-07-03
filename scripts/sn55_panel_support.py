#!/usr/bin/env python3
"""Evaluate read support for public top-panel variants in a cached SN55 task BAM."""
import json, urllib.request, collections, sys
from pathlib import Path
import pysam

PROJECT=Path('/opt/subnet-niome')
CFTR_START=117480000
TASK=sys.argv[1] if len(sys.argv)>1 else '699141bb-dbf2-4db9-8759-a6e070f5b8bc'
WORK=Path('/tmp/sn55_native')/('task_'+TASK)
BAM=WORK/'aln.bam'
PAYLOAD=WORK/'native_payload.json'
UID=212; HOT='5GHZLzRY5koPWPYbVwMb8YtqLtze3jaAhcxVby9mQDy4ztrG'

def fetch_rows(pages=8):
    rows=[]
    for p in range(1,pages+1):
        req=urllib.request.Request(f'https://niome-api.genomes.io/api/miner_scores?per_page=100&page={p}',headers={'User-Agent':'Mozilla/5.0'})
        rows += (json.load(urllib.request.urlopen(req,timeout=20)).get('items') or [])
    return rows

def recs(log):
    out=[]
    for line in (log or '').splitlines():
        if line.startswith('chr'):
            p=line.split('\t')
            if len(p)>=5:
                gt=(p[9].split(':')[0] if len(p)>9 and p[9] else '')
                out.append((p[0],int(p[1]),p[2],p[3],p[4].split(',')[0],gt))
    return out

def current_pred_set():
    if not PAYLOAD.exists(): return set()
    data=json.loads(PAYLOAD.read_text())
    return {(c,p,r,a) for c,p,vid,r,a,gt in recs(data.get('vcf',''))}

def top_consensus(rows, task):
    trs=[r for r in rows if r.get('task_id')==task and recs(r.get('log'))]
    trs.sort(key=lambda r: float(r.get('final_score') or 0), reverse=True)
    top=trs[:20]
    votes=collections.Counter(); gt=collections.defaultdict(collections.Counter)
    for row in top:
        seen=set()
        for c,p,vid,r,a,g in recs(row.get('log')):
            k=(c,p,r,a)
            if k not in seen:
                seen.add(k); votes[k]+=1; gt[k][g]+=1
    cons=[]
    for k,v in votes.items():
        if v>=max(3,len(top)//2):
            cons.append((*k, gt[k].most_common(1)[0][0], v))
    return sorted(cons, key=lambda x:x[1]), trs[0] if trs else None

def support_variant(bam, chrom, pos, ref, alt):
    local=pos-CFTR_START
    out={'depth':0,'ref':0,'alt':0,'other':0,'indel_alt':0,'examples':[]}
    # Pileup at first reference base of representation.
    for col in bam.pileup('7', local, local+1, truncate=True, stepper='all', min_base_quality=0, max_depth=100000):
        if col.reference_pos != local: continue
        for pr in col.pileups:
            if pr.is_refskip or pr.query_position is None: continue
            q=pr.alignment.query_sequence
            qp=pr.query_position
            base=q[qp].upper() if qp < len(q) else ''
            out['depth'] += 1
            # SNV
            if len(ref)==1 and len(alt)==1:
                if base==alt: out['alt']+=1
                elif base==ref: out['ref']+=1
                else: out['other']+=1
            # insertion, VCF REF base + inserted sequence in ALT
            elif len(alt)>len(ref) and alt.startswith(ref):
                ins=alt[len(ref):]
                if pr.indel==len(ins):
                    seq=q[qp+1:qp+1+len(ins)].upper()
                    if seq==ins:
                        out['alt']+=1; out['indel_alt']+=1
                    else:
                        out['other']+=1
                else:
                    out['ref']+=1
            # deletion, VCF ALT is prefix/smaller
            elif len(ref)>len(alt) and ref.startswith(alt):
                dellen=len(ref)-len(alt)
                if pr.indel == -dellen:
                    out['alt']+=1; out['indel_alt']+=1
                else:
                    out['ref']+=1
            else:
                # fallback: local haplotype starts with ALT around qp
                hap=q[qp:qp+len(alt)].upper()
                if hap==alt: out['alt']+=1
                elif base==ref[:1]: out['ref']+=1
                else: out['other']+=1
            if len(out['examples'])<3 and (out['alt'] or out['other']):
                out['examples'].append({'qpos':qp,'base':base,'indel':pr.indel,'cigar':pr.alignment.cigarstring})
    out['af']= out['alt']/out['depth'] if out['depth'] else 0
    return out

def emit_decision(sup, ref, alt, top_gt):
    # exploratory thresholds, not deployment
    if sup['depth'] < 6: return False
    if len(ref)==1 and len(alt)==1:
        return sup['alt']>=2 and sup['af']>=0.12
    return sup['alt']>=2 and sup['af']>=0.10

rows=fetch_rows()
cons, top=top_consensus(rows,TASK)
pred=current_pred_set()
print('task',TASK,'bam',BAM.exists(),'top_uid',top and top.get('miner_uid'),'top_final',top and top.get('final_score'),'consensus',len(cons),'current_pred',len(pred))
bam=pysam.AlignmentFile(str(BAM),'rb')
would=[]
for chrom,pos,ref,alt,gt,votes in cons:
    sup=support_variant(bam,chrom,pos,ref,alt)
    in_pred=(chrom,pos,ref,alt) in pred
    decision=emit_decision(sup,ref,alt,gt)
    if decision: would.append((chrom,pos,ref,alt,gt,sup))
    flag=('IN' if in_pred else 'MISS') + (' WOULD' if decision and not in_pred else '')
    print(f"{flag} {pos} {ref}>{alt} top_gt={gt} votes={votes} depth={sup['depth']} alt={sup['alt']} ref={sup['ref']} af={sup['af']:.3f} indel_alt={sup['indel_alt']}")
print('would_emit_total',len(would),'would_new',sum((c,p,r,a) not in pred for c,p,r,a,gt,s in would),'would_overlap_top',len(would))
