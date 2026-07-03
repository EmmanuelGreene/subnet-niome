import sys, subprocess
from pathlib import Path
sys.path.insert(0, 'scripts')
from sn55_proxy_miner import CFTR_REF, CFTR_REGION_START, call_variants_from_reads
from niome_subnet.protocol import GenomicsTaskSynapse
from niome_subnet.genomics.model import Task, TaskInput, TaskOutputSpec, TaskGenomeContext

seq = ''.join(l.strip() for l in open(CFTR_REF) if not l.startswith('>'))
pos = 117559591  # rs113993960 F508del TCTT->T
local = pos - CFTR_REGION_START  # zero-index of first base T in TCTT
print('ref_at_pos', seq[local:local+8])
work = Path('/tmp/sn55_synth_f508del')
work.mkdir(exist_ok=True)
r1 = work / 'r1.fq'; r2 = work / 'r2.fq'
# Create reads with 3 bp deletion after anchor T: REF TCTT -> ALT T.
# Read is 50 bases before pos + anchor T + sequence after deleted CTT.
with r1.open('w') as f1, r2.open('w') as f2:
    for i in range(60):
        offset = (i % 7) - 3
        start = local - 50 + offset
        # 101bp read on alt haplotype spans deletion
        left = seq[start:local+1]
        right = seq[local+4:start+104]  # skip CTT, keep length about 101
        read = (left + right)[:101]
        f1.write(f'@del{i}/1\n{read}\n+\n{"I"*len(read)}\n')
        start2 = local - 30 + offset
        left2 = seq[start2:local+1]
        right2 = seq[local+4:start2+104]
        read2 = (left2 + right2)[:101]
        f2.write(f'@del{i}/2\n{read2}\n+\n{"I"*len(read2)}\n')

syn = GenomicsTaskSynapse(
    task=Task(task_id='synth-f508del', version='1', type='x',
              input=TaskInput(read1_fastq=str(r1), read2_fastq=str(r2)),
              output_spec=TaskOutputSpec(format='vcf', required_fields=[]),
              genome_context=TaskGenomeContext(chromosome='7', region='CFTR', gene='CFTR'),
              expected_variant_count=3),
    encryption_key='')
try:
    vcf, ann, source = call_variants_from_reads(syn)
    print('source', source)
    print(vcf)
    print('annotations', ann)
except Exception as e:
    print('CALLER_ERR', type(e).__name__, e)
    # Dump raw manual pipeline for debugging
    ref=CFTR_REF; bam=work/'manual.bam'; vcf_gz=work/'manual.vcf.gz'
    subprocess.run(f'bwa mem {ref} {r1} {r2} | samtools sort -o {bam}', shell=True, check=True)
    subprocess.run(['samtools','index',str(bam)], check=True)
    subprocess.run(f'bcftools mpileup -Ou -f {ref} {bam} | bcftools call -mv -Oz -o {vcf_gz}', shell=True, check=True)
    subprocess.run(['bcftools','index','-f',str(vcf_gz)], check=True)
    print(subprocess.check_output(['bcftools','view',str(vcf_gz)], text=True))
