#!/usr/bin/env python3
"""SN55/NIOME proxy feasibility probes.

Modes:
  empty-sig: Send a manual GenomicsTaskSynapse with real validator identity and empty dendrite signature.
  canonical: Use local wallet hotkey via bittensor Dendrite to send a properly signed request.

No production miner is modified by this script.
"""
import argparse, asyncio, json, time, uuid, urllib.request, urllib.error, socket
import bittensor as bt
from niome_subnet.protocol import GenomicsTaskSynapse
from niome_subnet.genomics.model import Task, TaskInput, TaskOutputSpec, TaskGenomeContext

NETUID = 55
VALIDATOR_CANDIDATES = [154, 119, 204, 242, 251]
TOP_TARGET_UIDS = [3, 5, 19, 16, 41, 90, 118, 135, 160, 252]
REACHABLE_SAMPLE_UIDS = [1, 2, 13, 20, 23, 27, 33, 37, 51, 54, 63, 72, 75]

def make_task():
    return Task(
        task_id=f"probe-{uuid.uuid4()}",
        version="1",
        type="genomics_probe",
        input=TaskInput(read1_fastq="https://example.com/r1.fq", read2_fastq="https://example.com/r2.fq"),
        output_spec=TaskOutputSpec(format="vcf", required_fields=["vcf_content"]),
        genome_context=TaskGenomeContext(chromosome="7", region="CFTR", gene="CFTR"),
        expected_variant_count=1,
    )

def load_metagraph():
    sub = bt.Subtensor(network="finney")
    mg = sub.metagraph(NETUID)
    return sub, mg

def axon_tuple(mg, uid):
    ax = mg.axons[uid]
    return {"uid": uid, "hotkey": mg.hotkeys[uid], "ip": ax.ip, "port": int(ax.port), "serving": bool(ax.is_serving), "vpermit": bool(mg.validator_permit[uid]), "incentive": float(mg.I[uid])}

def tcp_probe(ip, port, timeout=2):
    try:
        s = socket.create_connection((ip, port), timeout=timeout)
        s.close()
        return "open"
    except Exception as e:
        return type(e).__name__

def post_empty_sig(val, tgt, timeout=10):
    syn = GenomicsTaskSynapse(task=make_task(), timeout=60, encryption_key="")
    syn.dendrite = bt.TerminalInfo(ip=val["ip"], port=val["port"], hotkey=val["hotkey"], nonce=time.time_ns(), uuid=str(uuid.uuid4()), signature="")
    syn.axon = bt.TerminalInfo(ip=tgt["ip"], port=tgt["port"], hotkey=tgt["hotkey"])
    body = json.dumps(syn.model_dump(), default=str).encode()
    headers = {k: str(v) for k, v in syn.to_headers().items()}
    headers.update({
        "Content-Type": "application/json",
        "Accept": "application/json",
        "Host": f"{tgt['ip']}:{tgt['port']}",
        "Connection": "close",
        "bt_header_dendrite_signature": "",
    })
    req = urllib.request.Request(f"http://{tgt['ip']}:{tgt['port']}/GenomicsTaskSynapse", data=body, headers=headers, method="POST")
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            txt = r.read().decode("utf-8", "replace")
            return r.status, txt
    except urllib.error.HTTPError as e:
        return e.code, e.read().decode("utf-8", "replace")
    except Exception as e:
        return "ERR", f"{type(e).__name__}: {e}"

async def canonical_probe(wallet_name, hotkey_name, target_uids):
    sub, mg = load_metagraph()
    wallet = bt.Wallet(name=wallet_name, hotkey=hotkey_name, path="/root/.bittensor/wallets")
    dendrite = bt.Dendrite(wallet=wallet)
    for uid in target_uids:
        tgt = axon_tuple(mg, uid)
        syn = GenomicsTaskSynapse(task=make_task(), timeout=60, encryption_key="")
        print(f"CANONICAL target uid={uid} {tgt['ip']}:{tgt['port']} inc={tgt['incentive']:.6f} tcp={tcp_probe(tgt['ip'], tgt['port'], 1.5)}")
        try:
            t0 = time.time()
            resp = await dendrite.forward(axons=mg.axons[uid], synapse=syn, deserialize=False, timeout=12)
            dt = time.time() - t0
            if resp is None:
                print(f"  result=None elapsed={dt:.2f}s")
            else:
                d = resp.model_dump() if hasattr(resp, "model_dump") else {}
                ax = d.get("axon", {})
                print(f"  axon_status={ax.get('status_code')} msg={ax.get('status_message')} elapsed={dt:.2f}s encrypted_vcf={bool(d.get('encrypted_vcf'))} encrypted_annotations={bool(d.get('encrypted_annotations'))}")
        except Exception as e:
            print(f"  ERR {type(e).__name__}: {e}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["empty-sig", "canonical", "list"], default="list")
    ap.add_argument("--wallet.name", dest="wallet_name", default="mywallet")
    ap.add_argument("--wallet.hotkey", dest="hotkey_name", default="sn55_1")
    ap.add_argument("--targets", default="top", help="top, sample, or comma-separated UIDs")
    args = ap.parse_args()
    sub, mg = load_metagraph()
    vals = [axon_tuple(mg, u) for u in VALIDATOR_CANDIDATES if u < len(mg.axons) and bool(mg.validator_permit[u])]
    vals = [v for v in vals if v["serving"] and v["ip"] != "0.0.0.0"] or vals
    if args.targets == "top":
        targets = TOP_TARGET_UIDS
    elif args.targets == "sample":
        targets = REACHABLE_SAMPLE_UIDS
    else:
        targets = [int(x) for x in args.targets.split(",") if x.strip()]

    if args.mode == "list":
        print("validators")
        for v in vals: print(v)
        print("targets")
        for uid in targets:
            t = axon_tuple(mg, uid)
            print({**t, "tcp": tcp_probe(t["ip"], t["port"], 1.5)})
        return

    if args.mode == "empty-sig":
        val = vals[0]
        print("mode=empty-sig validator", val)
        for uid in targets:
            tgt = axon_tuple(mg, uid)
            tcp = tcp_probe(tgt["ip"], tgt["port"], 1.5)
            st, txt = post_empty_sig(val, tgt)
            preview = txt[:350].replace("\n", " ")
            ok_vcf = False; ok_ann = False; ax_status = None; ax_msg = None
            try:
                d = json.loads(txt); ok_vcf = bool(d.get("encrypted_vcf")); ok_ann = bool(d.get("encrypted_annotations")); ax_status = (d.get("axon") or {}).get("status_code"); ax_msg = (d.get("axon") or {}).get("status_message")
            except Exception: pass
            print(f"uid={uid} {tgt['ip']}:{tgt['port']} inc={tgt['incentive']:.6f} tcp={tcp} http={st} axon={ax_status}/{ax_msg} encrypted_vcf={ok_vcf} encrypted_annotations={ok_ann} body={preview}")
        return

    if args.mode == "canonical":
        asyncio.run(canonical_probe(args.wallet_name, args.hotkey_name, targets))

if __name__ == "__main__":
    main()
