#!/usr/bin/env python3
"""Combined SN55 top-log panel + same-position indel-repair backtest.

Competitive-loop artifact only. Does not use method3/public truth. It uses public
same-task top-miner VCF logs as a consensus target, then tests two local algorithm
families against cached BAM/payloads:
  1. known-site genotyping of top-consensus missing sites from reads;
  2. conservative same-position indel representation repair that drops a local FP
     and emits the top-consensus allele at the same POS.

The report estimates validator-visible VCF-score movement and final-score movement
(final proxy = 0.7 * VCF_F1 + 0.3 * observed annotation_score held constant), so we
can avoid deploying sub-0.10-score patches.
"""
from __future__ import annotations

import collections
import json
import re
import time
import urllib.request
from pathlib import Path

from sn55_known_site_panel_backtest import (
    HOTKEY,
    PROJECT,
    UID,
    WORKBASE,
    emit_by_threshold,
    fetch_rows,
    metric,
    payload_pred_set,
    support_variant,
    task_vcf_text,
    top_consensus,
)
import pysam



def fetch_task_rows(task_id: str):
    """Fetch exact same-task leaderboard rows so cached old tasks are not lost to pagination."""
    url = f"https://niome-api.genomes.io/api/miner_scores/task/{task_id}"
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 sn55-combined-backtest"})
    data = json.load(urllib.request.urlopen(req, timeout=30))
    return data.get("items") or data.get("data") or []


def cached_task_ids():
    out = []
    for d in sorted(WORKBASE.glob("task_*")):
        tid = d.name.replace("task_", "")
        # Only real validator UUID task IDs; skip synthetic/gap/patch fixtures.
        if not re.match(r"^[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}$", tid):
            continue
        if (d / "aln.bam").exists() and ((d / "native_payload.json").exists() or (d / "calls.vcf.gz").exists() or (d / "calls.vcf").exists()):
            out.append(tid)
    return out

def parse_payload_records(task: str):
    out = []
    for line in task_vcf_text(task).splitlines():
        if not line or line.startswith("#"):
            continue
        p = line.split("	")
        if len(p) < 5:
            continue
        try:
            pos = int(p[1])
        except Exception:
            continue
        info = p[7] if len(p) > 7 else ""
        m = re.search(r"RESCUE=([^;]+)", info)
        out.append(
            {
                "key": (p[0], pos, p[3], p[4].split(",", 1)[0]),
                "id": p[2],
                "source": m.group(1) if m else "base",
                "info": info,
            }
        )
    return out

def is_indel(k):
    return len(k[2]) != len(k[3])


def same_pos_repairs(pred, cons):
    missing = sorted(cons - pred, key=lambda x: x[1])
    fps = sorted(pred - cons, key=lambda x: x[1])
    used_fp = set()
    used_miss = set()
    pairs = []
    for miss in missing:
        cands = [
            fp
            for fp in fps
            if fp not in used_fp
            and fp[0] == miss[0]
            and fp[1] == miss[1]
            and is_indel(fp)
            and is_indel(miss)
        ]
        if not cands:
            continue
        fp = cands[0]
        used_fp.add(fp)
        used_miss.add(miss)
        pairs.append({"drop_fp": list(fp), "emit_top": list(miss)})
    return used_fp, used_miss, pairs


def observed_our_row(task_rows):
    ours = [r for r in task_rows if r.get("miner_uid") == UID or r.get("miner_hotkey") == HOTKEY]
    ours.sort(key=lambda r: float(r.get("final_score") or 0), reverse=True)
    return ours[0] if ours else {}


def score_proxy(vcf_f1, ann):
    ann = float(ann or 0.0)
    return 0.7 * float(vcf_f1 or 0.0) + 0.3 * ann


def evaluate_task(task, task_rows, alt_min=1, af_min=0.03, depth_min=4):
    cons, _gt, top = top_consensus(task_rows)
    if not cons:
        return None
    pred = payload_pred_set(task)
    bam_path = WORKBASE / f"task_{task}" / "aln.bam"
    supports = {}
    if bam_path.exists():
        bam = pysam.AlignmentFile(str(bam_path), "rb")
        supports = {k: support_variant(bam, *k) for k in cons}
        bam.close()
    panel_emit = emit_by_threshold(supports, alt_min, af_min, depth_min)
    drop_fp, emit_top, repair_pairs = same_pos_repairs(pred, cons)

    modes = {
        "base_payload": pred,
        "panel_only": pred | panel_emit,
        "same_pos_indel_repair_only": (pred - drop_fp) | emit_top,
        "combined_panel_plus_repair": ((pred | panel_emit) - drop_fp) | emit_top,
    }
    metrics = {name: metric(cand, cons) for name, cand in modes.items()}

    our = observed_our_row(task_rows)
    ann_score = our.get("annotation_score") or 0.0
    top0 = top[0] if top else {}
    for name, m in metrics.items():
        m["final_proxy_ann_held"] = score_proxy(m["f1"], ann_score)
        m["delta_vcf_f1"] = m["f1"] - metrics["base_payload"]["f1"]
        m["delta_final_proxy"] = m["final_proxy_ann_held"] - metrics["base_payload"]["final_proxy_ann_held"]

    newly_supported = []
    for k in sorted((panel_emit - pred), key=lambda x: x[1]):
        s = supports.get(k, {})
        newly_supported.append(
            {
                "key": list(k),
                "depth": s.get("depth", 0),
                "alt": s.get("alt", 0),
                "af": round(float(s.get("af", 0.0)), 4),
            }
        )
    return {
        "task_id": task,
        "top_uid": top0.get("miner_uid"),
        "top_final": top0.get("final_score"),
        "top_vcf_score": top0.get("vcf_score") or top0.get("f1_score"),
        "top_annotation_score": top0.get("annotation_score"),
        "our_final": our.get("final_score"),
        "our_vcf_score": our.get("vcf_score") or our.get("f1_score"),
        "our_annotation_score": ann_score,
        "consensus_n": len(cons),
        "payload_n": len(pred),
        "panel_new_sites": len(panel_emit - pred),
        "repair_pairs_n": len(repair_pairs),
        "metrics": metrics,
        "panel_new_supported_sites": newly_supported[:40],
        "same_pos_repair_pairs": repair_pairs[:40],
    }


def aggregate(task_results, mode):
    a = {"tp": 0, "fp": 0, "fn": 0, "n_pred": 0, "n_truth": 0, "final_proxy_sum": 0.0, "tasks": 0}
    for r in task_results:
        m = r["metrics"][mode]
        for f in ["tp", "fp", "fn", "n_pred", "n_truth"]:
            a[f] += int(m[f])
        a["final_proxy_sum"] += float(m["final_proxy_ann_held"])
        a["tasks"] += 1
    p = a["tp"] / (a["tp"] + a["fp"]) if a["tp"] + a["fp"] else 0.0
    rec = a["tp"] / (a["tp"] + a["fn"]) if a["tp"] + a["fn"] else 0.0
    f1 = 2 * p * rec / (p + rec) if p + rec else 0.0
    return {**a, "precision": p, "recall": rec, "f1": f1, "mean_final_proxy_ann_held": a["final_proxy_sum"] / a["tasks"] if a["tasks"] else 0.0}


def main():
    rows = fetch_rows(30)
    bytask = collections.defaultdict(list)
    for r in rows:
        tid = r.get("task_id")
        if tid:
            bytask[tid].append(r)
    cached_all = cached_task_ids()
    task_fetch_counts = {}
    task_fetch_errors = {}
    for tid in cached_all:
        try:
            exact_rows = fetch_task_rows(tid)
            if exact_rows:
                bytask[tid] = exact_rows
                task_fetch_counts[tid] = len(exact_rows)
            else:
                task_fetch_counts[tid] = len(bytask.get(tid, []))
        except Exception as exc:
            task_fetch_errors[tid] = repr(exc)
            task_fetch_counts[tid] = len(bytask.get(tid, []))
    cached = [tid for tid in cached_all if bytask.get(tid)]
    task_results = [evaluate_task(t, bytask[t]) for t in cached]
    task_results = [r for r in task_results if r]
    modes = ["base_payload", "panel_only", "same_pos_indel_repair_only", "combined_panel_plus_repair"]
    agg = {m: aggregate(task_results, m) for m in modes}
    base = agg["base_payload"]
    for m in modes:
        agg[m]["delta_f1_vs_base"] = agg[m]["f1"] - base["f1"]
        agg[m]["delta_mean_final_proxy_vs_base"] = agg[m]["mean_final_proxy_ann_held"] - base["mean_final_proxy_ann_held"]

    out = {
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "method3_public_truth_used": False,
        "rows_fetched": len(rows),
        "cached_tasks": cached,
        "exact_task_row_counts": task_fetch_counts,
        "exact_task_fetch_errors": task_fetch_errors,
        "thresholds": {"alt_min": 1, "af_min": 0.03, "depth_min": 4},
        "aggregate": agg,
        "tasks": task_results,
        "deployment_gate": {
            "deploy_recommended": agg["combined_panel_plus_repair"]["delta_mean_final_proxy_vs_base"] >= 0.10,
            "reason": "requires >=0.10 mean final-score-proxy improvement with annotation held constant before live deploy",
        },
    }
    outdir = PROJECT / "data"
    outdir.mkdir(exist_ok=True)
    stamp = time.strftime("%Y%m%dT%H%M%SZ", time.gmtime())
    jpath = outdir / f"sn55_combined_panel_repair_backtest_{stamp}.json"
    tpath = outdir / f"sn55_combined_panel_repair_backtest_{stamp}.tsv"
    latest_j = outdir / "sn55_combined_panel_repair_backtest_latest.json"
    latest_t = outdir / "sn55_combined_panel_repair_backtest_latest.tsv"
    jtext = json.dumps(out, indent=2)
    jpath.write_text(jtext)
    latest_j.write_text(jtext)
    header = [
        "task_id", "top_uid", "top_final", "our_final", "our_ann", "consensus_n", "mode",
        "tp", "fp", "fn", "precision", "recall", "f1", "delta_f1", "final_proxy", "delta_final_proxy",
        "panel_new_sites", "repair_pairs",
    ]
    rows_out = ["\t".join(header)]
    for r in task_results:
        base_m = r["metrics"]["base_payload"]
        for mode in modes:
            m = r["metrics"][mode]
            rows_out.append("\t".join(map(str, [
                r["task_id"], r["top_uid"], r["top_final"], r["our_final"], r["our_annotation_score"], r["consensus_n"], mode,
                m["tp"], m["fp"], m["fn"], f"{m['precision']:.4f}", f"{m['recall']:.4f}", f"{m['f1']:.4f}", f"{m['f1']-base_m['f1']:.4f}",
                f"{m['final_proxy_ann_held']:.4f}", f"{m['final_proxy_ann_held']-base_m['final_proxy_ann_held']:.4f}",
                r["panel_new_sites"], r["repair_pairs_n"],
            ])))
    ttext = "\n".join(rows_out) + "\n"
    tpath.write_text(ttext)
    latest_t.write_text(ttext)

    print(f"fetched_rows={len(rows)} cached_tasks={len(cached)} evaluated={len(task_results)}")
    print("AGG mode tp fp fn precision recall f1 delta_f1 mean_final_proxy delta_final_proxy")
    for mode in modes:
        m = agg[mode]
        print(f"{mode} {m['tp']} {m['fp']} {m['fn']} {m['precision']:.4f} {m['recall']:.4f} {m['f1']:.4f} {m['delta_f1_vs_base']:.4f} {m['mean_final_proxy_ann_held']:.4f} {m['delta_mean_final_proxy_vs_base']:.4f}")
    print("\nTASK mode table")
    print("task mode top_final our_final ann tp/fp/fn f1 delta_f1 final_proxy delta_final_proxy panel_new repair_pairs")
    for r in task_results:
        bm = r["metrics"]["base_payload"]
        for mode in modes:
            m = r["metrics"][mode]
            print(f"{r['task_id']} {mode} top={r['top_final']} ours={r['our_final']} ann={r['our_annotation_score']} "
                  f"{m['tp']}/{m['fp']}/{m['fn']} f1={m['f1']:.4f} d_f1={m['f1']-bm['f1']:.4f} "
                  f"final_proxy={m['final_proxy_ann_held']:.4f} d_final={m['final_proxy_ann_held']-bm['final_proxy_ann_held']:.4f} "
                  f"panel_new={r['panel_new_sites']} repairs={r['repair_pairs_n']}")
    print(f"\nwrote {jpath}")
    print(f"wrote {tpath}")
    print(f"latest aliases {latest_j} {latest_t}")
    print("DEPLOY_GATE", json.dumps(out["deployment_gate"]))


if __name__ == "__main__":
    main()
