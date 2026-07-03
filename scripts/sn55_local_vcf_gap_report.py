#!/usr/bin/env python3
"""Analyze local SN55 read-caller gap against cached public truth."""
import json, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from niome_subnet.protocol import GenomicsTaskSynapse
from niome_subnet.genomics.model import Task, TaskInput, TaskOutputSpec, TaskGenomeContext
from niome_subnet.genomics.scoring import score_annotations
import scripts.sn55_proxy_miner as miner

def vcf_keys(text):
    out=[]
    for line in text.splitlines():
        if not line or line.startswith('#'):
            continue
        p=line.split('\t')
        if len(p)>=5:
            out.append((p[0], int(p[1]), p[3], p[4].split(',',1)[0], p[2]))
    return out

def main():
    if len(sys.argv) != 4:
        print('usage: sn55_local_vcf_gap_report.py <task_id> <read1.fq> <read2.fq>')
        raise SystemExit(2)
    tid, r1, r2 = sys.argv[1:]
    cache = Path('/opt/subnet-niome/data/sn55_public_truth_cache') / tid
    truth_vcf = cache / 'truth.vcf'
    truth_ann = cache / 'cftr2_annotations.json'
    if not truth_vcf.exists() or not truth_ann.exists():
        raise SystemExit(f'missing cached truth for {tid}')
    syn = GenomicsTaskSynapse(task=Task(task_id='gap-'+tid, version='1', type='x', input=TaskInput(read1_fastq=r1, read2_fastq=r2), output_spec=TaskOutputSpec(format='vcf', required_fields=[]), genome_context=TaskGenomeContext(chromosome='7', region='CFTR', gene='CFTR'), expected_variant_count=0), encryption_key='')
    pred_vcf, pred_ann, source = miner.call_variants_from_reads(syn)
    truth = vcf_keys(truth_vcf.read_text())
    pred = vcf_keys(pred_vcf)
    truth_set={(c,p,r,a) for c,p,r,a,_ in truth}
    pred_set={(c,p,r,a) for c,p,r,a,_ in pred}
    ann_truth=json.loads(truth_ann.read_text())
    print(json.dumps({'task_id': tid,'source': source,'truth_variants': len(truth_set),'pred_variants': len(pred_set),'tp_exact': len(truth_set & pred_set),'fp_exact': len(pred_set - truth_set),'fn_exact': len(truth_set - pred_set),'annotation_score_direct': score_annotations(pred_ann, ann_truth),'annotation_count': len(pred_ann),'annotation_overlap': len(set(pred_ann) & set(ann_truth)),'fn': sorted(list(truth_set - pred_set), key=lambda x:x[1]),'fp': sorted(list(pred_set - truth_set), key=lambda x:x[1])}, indent=2))
if __name__ == '__main__':
    main()
