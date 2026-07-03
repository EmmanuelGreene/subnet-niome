import sys
from pathlib import Path
sys.path.insert(0, 'scripts')
from sn55_proxy_miner import CFTR_REF, CFTR_REGION_START, call_variants_from_reads
from niome_subnet.protocol import GenomicsTaskSynapse
from niome_subnet.genomics.model import Task, TaskInput, TaskOutputSpec, TaskGenomeContext

seq = ''.join(l.strip() for l in open(CFTR_REF) if not l.startswith('>'))
pos = 117587806  # rs75527207 G>A
local = pos - CFTR_REGION_START  # zero-index
work = Path('/tmp/sn55_synth_reads')
work.mkdir(exist_ok=True)
r1 = work / 'r1.fq'
r2 = work / 'r2.fq'
with r1.open('w') as f1, r2.open('w') as f2:
    for i in range(40):
        start = local - 50 + (i % 5) - 2
        read = list(seq[start:start+101])
        read[local-start] = 'A'
        read = ''.join(read)
        qual = 'I' * len(read)
        f1.write(f'@r{i}/1\n{read}\n+\n{qual}\n')
        start2 = local - 30 + (i % 5) - 2
        read2 = list(seq[start2:start2+101])
        if 0 <= local-start2 < len(read2):
            read2[local-start2] = 'A'
        read2 = ''.join(read2)
        qual2 = 'I' * len(read2)
        f2.write(f'@r{i}/2\n{read2}\n+\n{qual2}\n')

syn = GenomicsTaskSynapse(
    task=Task(
        task_id='synth-g551d', version='1', type='x',
        input=TaskInput(read1_fastq=str(r1), read2_fastq=str(r2)),
        output_spec=TaskOutputSpec(format='vcf', required_fields=[]),
        genome_context=TaskGenomeContext(chromosome='7', region='CFTR', gene='CFTR'),
        expected_variant_count=3,
    ),
    encryption_key='',
)
vcf, ann, source = call_variants_from_reads(syn)
print('source', source)
print(vcf)
print('annotations', ann)
