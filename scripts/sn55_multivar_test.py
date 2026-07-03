import sys
from pathlib import Path
sys.path.insert(0, 'scripts')
from sn55_proxy_miner import CFTR_REF, CFTR_REGION_START, call_variants_from_reads
from niome_subnet.protocol import GenomicsTaskSynapse
from niome_subnet.genomics.model import Task, TaskInput, TaskOutputSpec, TaskGenomeContext

seq = ''.join(l.strip() for l in open(CFTR_REF) if not l.startswith('>'))
work = Path('/tmp/sn55_synth_multivar')
work.mkdir(exist_ok=True)
r1 = work / 'r1.fq'; r2 = work / 'r2.fq'
variants = [
    ('g551d', 117587806, 'snp', 'A'),
    ('f508del', 117559591, 'del_tctt_to_t', None),
]
with r1.open('w') as f1, r2.open('w') as f2:
    idx = 0
    for name, pos, kind, alt in variants:
        local = pos - CFTR_REGION_START
        for i in range(50):
            offset = (i % 7) - 3
            if kind == 'snp':
                start = local - 50 + offset
                read = list(seq[start:start+101]); read[local-start] = alt; read = ''.join(read)
                start2 = local - 30 + offset
                read2 = list(seq[start2:start2+101])
                if 0 <= local-start2 < len(read2): read2[local-start2] = alt
                read2 = ''.join(read2)
            else:
                start = local - 50 + offset
                read = (seq[start:local+1] + seq[local+4:start+104])[:101]
                start2 = local - 30 + offset
                read2 = (seq[start2:local+1] + seq[local+4:start2+104])[:101]
            f1.write(f'@{name}_{idx}/1\n{read}\n+\n{"I"*len(read)}\n')
            f2.write(f'@{name}_{idx}/2\n{read2}\n+\n{"I"*len(read2)}\n')
            idx += 1

syn = GenomicsTaskSynapse(
    task=Task(task_id='synth-multivar', version='1', type='x',
              input=TaskInput(read1_fastq=str(r1), read2_fastq=str(r2)),
              output_spec=TaskOutputSpec(format='vcf', required_fields=[]),
              genome_context=TaskGenomeContext(chromosome='7', region='CFTR', gene='CFTR'),
              expected_variant_count=5),
    encryption_key='')
vcf, ann, source = call_variants_from_reads(syn)
print('source', source)
print(vcf)
print('ann_keys', sorted(ann.keys()))
