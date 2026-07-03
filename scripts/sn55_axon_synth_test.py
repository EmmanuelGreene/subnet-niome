import sys, json, time, uuid, urllib.request
from pathlib import Path
sys.path.insert(0, 'scripts')
import probe_sn55_proxy as p
from sn55_proxy_miner import CFTR_REF, CFTR_REGION_START
from niome_subnet.protocol import GenomicsTaskSynapse
from niome_subnet.genomics.model import Task, TaskInput, TaskOutputSpec, TaskGenomeContext
from niome_subnet.utils.encryption import generate_keypair, decrypt
import bittensor as bt

# Make synthetic reads with rs75527207 G>A
seq = ''.join(l.strip() for l in open(CFTR_REF) if not l.startswith('>'))
pos = 117587806
local = pos - CFTR_REGION_START
work = Path('/tmp/sn55_axon_synth_reads')
work.mkdir(exist_ok=True)
r1 = work / 'r1.fq'; r2 = work / 'r2.fq'
with r1.open('w') as f1, r2.open('w') as f2:
    for i in range(40):
        start = local - 50 + (i % 5) - 2
        read = list(seq[start:start+101]); read[local-start] = 'A'; read = ''.join(read)
        f1.write(f'@r{i}/1\n{read}\n+\n{"I"*len(read)}\n')
        start2 = local - 30 + (i % 5) - 2
        read2 = list(seq[start2:start2+101])
        if 0 <= local-start2 < len(read2): read2[local-start2] = 'A'
        read2 = ''.join(read2)
        f2.write(f'@r{i}/2\n{read2}\n+\n{"I"*len(read2)}\n')

sub, mg = p.load_metagraph(); val = p.axon_tuple(mg,154); tgt = p.axon_tuple(mg,212)
pub, priv = generate_keypair()
syn = GenomicsTaskSynapse(
    task=Task(task_id='axon-synth-g551d', version='1', type='x',
              input=TaskInput(read1_fastq=str(r1), read2_fastq=str(r2)),
              output_spec=TaskOutputSpec(format='vcf', required_fields=[]),
              genome_context=TaskGenomeContext(chromosome='7', region='CFTR', gene='CFTR'),
              expected_variant_count=3),
    timeout=60, encryption_key=pub)
syn.dendrite = bt.TerminalInfo(ip=val['ip'], port=val['port'], hotkey=val['hotkey'], nonce=time.time_ns(), uuid=str(uuid.uuid4()), signature='')
syn.axon = bt.TerminalInfo(ip=tgt['ip'], port=tgt['port'], hotkey=tgt['hotkey'])
body = json.dumps(syn.model_dump(), default=str).encode()
headers = {k: str(v) for k, v in syn.to_headers().items()}
headers.update({'Content-Type':'application/json','Accept':'application/json','Host':f"{tgt['ip']}:{tgt['port']}",'Connection':'close','bt_header_dendrite_signature':''})
req = urllib.request.Request(f"http://{tgt['ip']}:{tgt['port']}/GenomicsTaskSynapse", data=body, headers=headers, method='POST')
with urllib.request.urlopen(req, timeout=30) as r:
    data = json.loads(r.read().decode())
print('http', r.status, 'axon', (data.get('axon') or {}).get('status_code'), (data.get('axon') or {}).get('status_message'), 'has_vcf', bool(data.get('encrypted_vcf')), 'has_ann', bool(data.get('encrypted_annotations')))
vcf = decrypt(priv, data['encrypted_vcf']); ann = json.loads(decrypt(priv, data['encrypted_annotations']))
print('vcf_variant_lines', len([l for l in vcf.splitlines() if not l.startswith('#')]))
print(vcf)
print('ann_keys', sorted(ann.keys()))
