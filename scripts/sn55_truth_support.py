#!/usr/bin/env python3
import json, sys
from pathlib import Path
import pysam
CFTR_START=117480000
TASK=sys.argv[1] if len(sys.argv)>1 else '699141bb-dbf2-4db9-8759-a6e070f5b8bc'
ROOT=Path('/opt/subnet-niome')
BAM=Path('/tmp/sn55_native')/('task_'+TASK)/'aln.bam'
PAYLOAD=Path('/tmp/sn55_native')/('task_'+TASK)/'native_payload.json'
TRUTH=ROOT/'data/sn55_public_truth_cache'/TASK/'truth.vcf'

def recs(text):
 out=[]
 for line in text.splitlines():
  if line.startswith('chr'):
   p=line.split('\t')
   if len(p)>=5: out.append((p[0],int(p[1]),p[3],p[4].split(',')[0]))
 return out

def support_variant(bam, chrom, pos, ref, alt):
 local=pos-CFTR_START
 out={'depth':0,'ref':0,'alt':0,'other':0,'af':0.0}
 for col in bam.pileup('7', local, local+1, truncate=True, stepper='all', min_base_quality=0, max_depth=100000):
  if col.reference_pos != local: continue
  for pr in col.pileups:
   if pr.is_refskip or pr.query_position is None: continue
   q=pr.alignment.query_sequence; qp=pr.query_position
   if qp>=len(q): continue
   base=q[qp].upper(); out['depth']+=1
   if len(ref)==1 and len(alt)==1:
    if base==alt: out['alt']+=1
    elif base==ref: out['ref']+=1
    else: out['other']+=1
   elif len(alt)>len(ref) and alt.startswith(ref):
    ins=alt[len(ref):]
    if pr.indel==len(ins) and q[qp+1:qp+1+len(ins)].upper()==ins: out['alt']+=1
    else: out['ref']+=1
   elif len(ref)>len(alt) and ref.startswith(alt):
    dellen=len(ref)-len(alt)
    if pr.indel == -dellen: out['alt']+=1
    else: out['ref']+=1
   else:
    if q[qp:qp+len(alt)].upper()==alt: out['alt']+=1
    elif base==ref[0]: out['ref']+=1
    else: out['other']+=1
 out['af']=out['alt']/out['depth'] if out['depth'] else 0.0
 return out

bam=pysam.AlignmentFile(str(BAM),'rb')
truth=set(recs(TRUTH.read_text()))
payload=json.loads(PAYLOAD.read_text()) if PAYLOAD.exists() else {}
pred=set(recs(payload.get('vcf','')))
print('task',TASK,'truth',len(truth),'pred',len(pred),'tp',len(truth&pred),'fp',len(pred-truth),'fn',len(truth-pred))
print('FN support')
for c,p,r,a in sorted(truth-pred, key=lambda x:x[1]):
 sup=support_variant(bam,c,p,r,a)
 print(f"{p} {r}>{a} depth={sup['depth']} alt={sup['alt']} ref={sup['ref']} af={sup['af']:.3f}")
print('FP support')
for c,p,r,a in sorted(pred-truth, key=lambda x:x[1]):
 sup=support_variant(bam,c,p,r,a)
 print(f"{p} {r}>{a} depth={sup['depth']} alt={sup['alt']} ref={sup['ref']} af={sup['af']:.3f}")
