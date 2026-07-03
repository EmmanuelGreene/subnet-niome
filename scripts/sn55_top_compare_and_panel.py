#!/usr/bin/env python3
"""Mine NIOME SN55 public score logs for same-task top-vs-ours VCF gaps.

Outputs:
- data/sn55_top_compare_latest.json: per-task top/ours summaries and missing/extra variants
- data/sn55_top_public_panel.json: consensus/public top variant panel with support
- data/sn55_top_compare_latest.tsv: compact diff rows

This intentionally does NOT use public truth/method3. It only compares public miner VCF logs.
"""
from __future__ import annotations

import argparse
import collections
import datetime as dt
import json
import re
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path
from typing import Any

API_BASES = [
    "https://niome-api.genomes.io/api",
    "https://niome-leaderboard.genomes.io/api",
]
DEFAULT_HOTKEY = "5GHZLzRY5koPWPYbVwMb8YtqLtze3jaAhcxVby9mQDy4ztrG"
DEFAULT_UID = 212
UA = "Mozilla/5.0 (SN55 top-consensus miner analysis; public score logs)"


def fetch_json(path_or_url: str, retries: int = 3) -> Any:
    last = None
    urls = [path_or_url] if path_or_url.startswith("http") else [b + path_or_url for b in API_BASES]
    for url in urls:
        for attempt in range(retries):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
                with urllib.request.urlopen(req, timeout=30) as r:
                    return json.loads(r.read().decode("utf-8", "replace"))
            except Exception as exc:  # noqa: BLE001
                last = exc
                time.sleep(0.5 * (attempt + 1))
        # try next base
    raise RuntimeError(f"fetch failed {path_or_url}: {type(last).__name__}: {last}")


def items_from(data: Any) -> list[dict[str, Any]]:
    if isinstance(data, list):
        return [x for x in data if isinstance(x, dict)]
    if isinstance(data, dict):
        for key in ("items", "data", "results", "scores"):
            val = data.get(key)
            if isinstance(val, list):
                return [x for x in val if isinstance(x, dict)]
    return []


def final_score(row: dict[str, Any]) -> float | None:
    log = str(row.get("log") or "")
    m = re.search(r"Final Score:\s*([0-9.]+)", log)
    if m:
        return float(m.group(1))
    v = row.get("vcf_score")
    a = row.get("annotation_score")
    if v is not None and a is not None:
        try:
            return 0.7 * float(v) + 0.3 * float(a)
        except Exception:  # noqa: BLE001
            return None
    return None


def extract_miner_vcf(log: str) -> str:
    if "Miner VCF" not in log:
        return ""
    text = log.split("Miner VCF", 1)[1]
    # Logs may append truth/eval sections; stop on common section labels if present.
    stops = ["\nTruth VCF", "\nGround Truth", "\nValidator", "\nAnnotation", "\nScore"]
    cut = len(text)
    for marker in stops:
        idx = text.find(marker)
        if idx > 0:
            cut = min(cut, idx)
    return text[:cut].strip() + "\n"


def norm_chrom(chrom: str) -> str:
    if chrom == "7":
        return "chr7"
    return chrom


def parse_vcf_records(vcf: str) -> list[dict[str, Any]]:
    records: list[dict[str, Any]] = []
    for line in vcf.splitlines():
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) < 5:
            continue
        try:
            pos = int(parts[1])
        except ValueError:
            continue
        alt = parts[4].split(",", 1)[0]
        info = parts[7] if len(parts) > 7 else ""
        gt = ""
        if len(parts) >= 10 and parts[8]:
            fmt = parts[8].split(":")
            sample = parts[9].split(":")
            if "GT" in fmt:
                idx = fmt.index("GT")
                if idx < len(sample):
                    gt = sample[idx]
        records.append(
            {
                "chrom": norm_chrom(parts[0]),
                "pos": pos,
                "id": parts[2],
                "ref": parts[3],
                "alt": alt,
                "qual": parts[5] if len(parts) > 5 else "",
                "filter": parts[6] if len(parts) > 6 else "",
                "info": info,
                "gt": gt,
                "key": (norm_chrom(parts[0]), pos, parts[3], alt),
            }
        )
    return records


def key_str(key: tuple[str, int, str, str]) -> str:
    return f"{key[0]}:{key[1]}:{key[2]}>{key[3]}"


def summarize_row(row: dict[str, Any]) -> dict[str, Any]:
    vcf = extract_miner_vcf(str(row.get("log") or ""))
    recs = parse_vcf_records(vcf)
    return {
        "uid": row.get("miner_uid"),
        "hotkey": row.get("miner_hotkey"),
        "created_at": row.get("created_at"),
        "final": final_score(row),
        "vcf_score": row.get("vcf_score"),
        "annotation_score": row.get("annotation_score"),
        "weight": row.get("weight"),
        "vcf_count": len(recs),
        "records": recs,
    }


def rec_public(rec: dict[str, Any]) -> dict[str, Any]:
    return {
        "chrom": rec["chrom"],
        "pos": rec["pos"],
        "id": rec.get("id", ""),
        "ref": rec["ref"],
        "alt": rec["alt"],
        "gt": rec.get("gt", ""),
        "qual": rec.get("qual", ""),
        "info": rec.get("info", ""),
    }


def latest_task_ids(hotkey: str, limit: int) -> list[str]:
    data = fetch_json(f"/miner_scores/miner/{hotkey}")
    ids: list[str] = []
    seen: set[str] = set()
    for row in items_from(data):
        tid = str(row.get("task_id") or "")
        if tid and tid not in seen:
            ids.append(tid)
            seen.add(tid)
        if len(ids) >= limit:
            break
    return ids


def analyze_task(task_id: str, our_uid: int, hotkey: str, top_n: int) -> dict[str, Any]:
    data = fetch_json(f"/miner_scores/task/{task_id}")
    rows = [r for r in items_from(data) if r.get("vcf_score") is not None or "Miner VCF" in str(r.get("log") or "")]
    summaries = [summarize_row(r) for r in rows]
    summaries = [s for s in summaries if s["final"] is not None]
    summaries.sort(key=lambda s: (s["final"] if s["final"] is not None else -1), reverse=True)
    top = summaries[:top_n]
    ours = [s for s in summaries if s.get("uid") == our_uid or s.get("hotkey") == hotkey]
    ours.sort(key=lambda s: (s["final"] if s["final"] is not None else -1), reverse=True)
    our_best = ours[0] if ours else None

    consensus_counter: collections.Counter[tuple[str, int, str, str]] = collections.Counter()
    top_rec_examples: dict[tuple[str, int, str, str], dict[str, Any]] = {}
    top_ids: collections.defaultdict[tuple[str, int, str, str], collections.Counter[str]] = collections.defaultdict(collections.Counter)
    top_gts: collections.defaultdict[tuple[str, int, str, str], collections.Counter[str]] = collections.defaultdict(collections.Counter)
    for s in top:
        seen_keys = set()
        for rec in s["records"]:
            key = rec["key"]
            if key in seen_keys:
                continue
            seen_keys.add(key)
            consensus_counter[key] += 1
            top_rec_examples.setdefault(key, rec)
            if rec.get("id") and rec.get("id") != ".":
                top_ids[key][str(rec["id"])] += 1
            if rec.get("gt"):
                top_gts[key][str(rec["gt"])] += 1

    our_keys = set(rec["key"] for rec in (our_best or {}).get("records", [])) if our_best else set()
    consensus_keys = {k for k, c in consensus_counter.items() if c >= max(1, (top_n + 1) // 2)}
    all_top_keys = set(consensus_counter)
    missing_consensus = sorted(consensus_keys - our_keys, key=lambda k: (k[1], k[2], k[3]))
    extra_vs_consensus = sorted(our_keys - consensus_keys, key=lambda k: (k[1], k[2], k[3]))

    def miss_obj(k: tuple[str, int, str, str]) -> dict[str, Any]:
        rec = top_rec_examples[k]
        return {
            **rec_public(rec),
            "key": key_str(k),
            "top_support": consensus_counter[k],
            "top_id_votes": dict(top_ids[k].most_common()),
            "top_gt_votes": dict(top_gts[k].most_common()),
        }

    our_extra_examples = {rec["key"]: rec for rec in (our_best or {}).get("records", [])} if our_best else {}
    out = {
        "task_id": task_id,
        "row_count": len(rows),
        "top_n": top_n,
        "top": [
            {k: s[k] for k in ("uid", "hotkey", "created_at", "final", "vcf_score", "annotation_score", "weight", "vcf_count")}
            for s in top
        ],
        "ours": [
            {k: s[k] for k in ("uid", "hotkey", "created_at", "final", "vcf_score", "annotation_score", "weight", "vcf_count")}
            for s in ours[:8]
        ],
        "consensus_variant_count": len(consensus_keys),
        "top_union_variant_count": len(all_top_keys),
        "our_best_variant_count": len(our_keys),
        "missing_consensus_count": len(missing_consensus),
        "extra_vs_consensus_count": len(extra_vs_consensus),
        "missing_consensus": [miss_obj(k) for k in missing_consensus[:200]],
        "extra_vs_consensus": [
            {**rec_public(our_extra_examples[k]), "key": key_str(k), "top_support": consensus_counter.get(k, 0)}
            for k in extra_vs_consensus[:200]
            if k in our_extra_examples
        ],
    }
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--hotkey", default=DEFAULT_HOTKEY)
    ap.add_argument("--uid", type=int, default=DEFAULT_UID)
    ap.add_argument("--tasks", type=int, default=8)
    ap.add_argument("--top-n", type=int, default=12)
    ap.add_argument("--out-dir", default="data")
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    task_ids = latest_task_ids(args.hotkey, args.tasks)
    if not task_ids:
        raise SystemExit("no task ids found for hotkey")

    analyses = []
    panel: dict[tuple[str, int, str, str], dict[str, Any]] = {}
    support_tasks: collections.defaultdict[tuple[str, int, str, str], set[str]] = collections.defaultdict(set)
    support_total: collections.Counter[tuple[str, int, str, str]] = collections.Counter()
    id_votes: collections.defaultdict[tuple[str, int, str, str], collections.Counter[str]] = collections.defaultdict(collections.Counter)
    gt_votes: collections.defaultdict[tuple[str, int, str, str], collections.Counter[str]] = collections.defaultdict(collections.Counter)

    for tid in task_ids:
        print(f"analyze task {tid}", file=sys.stderr)
        a = analyze_task(tid, args.uid, args.hotkey, args.top_n)
        analyses.append(a)
        for miss in a["missing_consensus"]:
            k = (miss["chrom"], int(miss["pos"]), miss["ref"], miss["alt"])
            panel.setdefault(k, {kk: miss[kk] for kk in ("chrom", "pos", "ref", "alt", "key")})
            support_tasks[k].add(tid)
            support_total[k] += int(miss.get("top_support") or 0)
            for vid, n in (miss.get("top_id_votes") or {}).items():
                id_votes[k][vid] += int(n)
            for gt, n in (miss.get("top_gt_votes") or {}).items():
                gt_votes[k][gt] += int(n)

    panel_rows = []
    for k, base in panel.items():
        row = dict(base)
        row["task_count_missing_from_ours"] = len(support_tasks[k])
        row["top_support_total"] = support_total[k]
        row["top_id_votes"] = dict(id_votes[k].most_common())
        row["top_gt_votes"] = dict(gt_votes[k].most_common())
        panel_rows.append(row)
    panel_rows.sort(key=lambda r: (-r["task_count_missing_from_ours"], -r["top_support_total"], r["pos"]))

    result = {
        "generated_at": dt.datetime.now(dt.UTC).isoformat(),
        "hotkey": args.hotkey,
        "uid": args.uid,
        "task_ids": task_ids,
        "analyses": analyses,
    }
    (out_dir / "sn55_top_compare_latest.json").write_text(json.dumps(result, indent=2, default=str))
    (out_dir / "sn55_top_public_panel.json").write_text(json.dumps({"generated_at": result["generated_at"], "panel": panel_rows}, indent=2))

    lines = ["task_id\tour_final\tour_vcf\tour_ann\ttop_final\ttop_vcf\ttop_ann\tour_vcf_n\ttop_vcf_n\tconsensus_n\tmissing_n\textra_n"]
    for a in analyses:
        our = a["ours"][0] if a["ours"] else {}
        top = a["top"][0] if a["top"] else {}
        lines.append("\t".join(str(x) for x in [
            a["task_id"],
            round(float(our.get("final") or -1), 4), round(float(our.get("vcf_score") or -1), 4), round(float(our.get("annotation_score") or -1), 4),
            round(float(top.get("final") or -1), 4), round(float(top.get("vcf_score") or -1), 4), round(float(top.get("annotation_score") or -1), 4),
            our.get("vcf_count", ""), top.get("vcf_count", ""), a["consensus_variant_count"], a["missing_consensus_count"], a["extra_vs_consensus_count"],
        ]))
    (out_dir / "sn55_top_compare_latest.tsv").write_text("\n".join(lines) + "\n")

    print("wrote", out_dir / "sn55_top_compare_latest.json")
    print("wrote", out_dir / "sn55_top_public_panel.json")
    print("wrote", out_dir / "sn55_top_compare_latest.tsv")
    print("\n".join(lines[: min(len(lines), 12)]))
    print("panel_missing_variants", len(panel_rows))
    print("top_panel_examples")
    for row in panel_rows[:25]:
        print(row)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
