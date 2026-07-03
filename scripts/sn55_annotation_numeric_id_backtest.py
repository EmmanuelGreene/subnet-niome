#!/usr/bin/env python3
"""Backtest exact CFTR2 numeric-ID annotation coverage for SN55 cached tasks.

This is a competitive-loop artifact, not a deploy script. It ignores method3/public
truth as a live path, but uses already cached truth annotations solely as backtest
labels. It compares our native payload annotations, public top-log consensus VCF
numeric IDs (direct or harvested key->numeric map), and the currently learned
annotation database.
"""
from __future__ import annotations

import collections
import json
import re
import time
import urllib.request
from pathlib import Path

PROJECT = Path('/opt/subnet-niome')
WORKBASE = Path('/tmp/sn55_native')
TRUTH_CACHE = PROJECT / 'data' / 'sn55_public_truth_cache'
UID = 212
HOTKEY = '5GHZLzRY5koPWPYbVwMb8YtqLtze3jaAhcxVby9mQDy4ztrG'
TASK_API = 'https://niome-api.genomes.io/api/miner_scores/task/{}'


def get_json(url: str, timeout: int = 30):
    req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0 sn55-annotation-numeric-backtest'})
    return json.load(urllib.request.urlopen(req, timeout=timeout))


def is_numeric(x) -> bool:
    return bool(re.fullmatch(r'\d{4,8}', str(x or '')))


def load_json(path: Path, default):
    try:
        return json.loads(path.read_text()) if path.exists() else default
    except Exception:
        return default


def recs_from_vcf(vcf: str):
    out = []
    for line in (vcf or '').splitlines():
        if not line or line.startswith('#'):
            continue
        p = line.split('\t')
        if len(p) < 5:
            continue
        try:
            pos = int(p[1])
        except Exception:
            continue
        out.append({'chrom': p[0], 'pos': pos, 'id': p[2], 'ref': p[3], 'alt': p[4].split(',', 1)[0]})
    return out


def recs_from_log(log: str):
    return recs_from_vcf('\n'.join(l for l in (log or '').splitlines() if l.startswith('chr')))


def key(r):
    return f"{r['chrom']}|{r['pos']}|{r['ref']}|{r['alt']}"


def top_consensus_rows(rows, top_n=20):
    with_vcf = [r for r in rows if recs_from_log(r.get('log') or '')]
    with_vcf.sort(key=lambda r: float(r.get('final_score') or 0.0), reverse=True)
    top = with_vcf[:min(top_n, len(with_vcf))]
    votes = collections.Counter()
    id_votes = collections.defaultdict(collections.Counter)
    for row in top:
        seen = set()
        for rec in recs_from_log(row.get('log') or ''):
            k = key(rec)
            if k in seen:
                continue
            seen.add(k)
            votes[k] += 1
            if is_numeric(rec['id']):
                id_votes[k][rec['id']] += 1
    min_votes = max(3, len(top)//2)
    consensus = {k for k, v in votes.items() if v >= min_votes}
    consensus_ids = {}
    for k in consensus:
        if id_votes[k]:
            consensus_ids[k] = id_votes[k].most_common(1)[0][0]
    return top, consensus, consensus_ids


def ann_score(pred_ids, truth_ids):
    pred = set(map(str, pred_ids)); truth = set(map(str, truth_ids))
    overlap = pred & truth
    denom = max(len(pred), len(truth)) if max(len(pred), len(truth)) else 1
    return {'tp': len(overlap), 'fp': len(pred-truth), 'fn': len(truth-pred), 'score': len(overlap)/denom,
            'pred_n': len(pred), 'truth_n': len(truth)}


def main():
    id_map = load_json(PROJECT/'data'/'sn55_learned_vcf_numeric_id_map.json', {})
    learned = load_json(PROJECT/'data'/'sn55_learned_cftr2_annotations.json', {})
    tasks = []
    for d in sorted(TRUTH_CACHE.glob('*')):
        if d.is_dir() and (d/'cftr2_annotations.json').exists():
            tasks.append(d.name)
    rows_out = []
    detail = []
    for task in tasks:
        truth_ann = load_json(TRUTH_CACHE/task/'cftr2_annotations.json', {})
        truth_ids = {str(k) for k in truth_ann if is_numeric(k)}
        payload = load_json(WORKBASE/f'task_{task}'/'native_payload.json', {})
        payload_ann = payload.get('annotations') if isinstance(payload, dict) else {}
        payload_ann_ids = {str(k) for k in (payload_ann or {}) if is_numeric(k)}
        payload_vcf_ids = {str(r['id']) for r in recs_from_vcf(payload.get('vcf', '') if isinstance(payload, dict) else '') if is_numeric(r['id'])}
        try:
            api = get_json(TASK_API.format(task))
            task_rows = api.get('items') or api.get('data') or []
            fetch_error = ''
        except Exception as exc:
            task_rows = []
            fetch_error = f'{type(exc).__name__}:{exc}'
        top, consensus, top_direct_ids = top_consensus_rows(task_rows)
        top_mapped_ids = set(top_direct_ids.values())
        for k in consensus:
            mapped = id_map.get(k)
            if mapped and is_numeric(mapped):
                top_mapped_ids.add(str(mapped))
        top_learned_available = {i for i in top_mapped_ids if i in learned}
        payload_s = ann_score(payload_ann_ids, truth_ids)
        payload_vcf_s = ann_score(payload_vcf_ids, truth_ids)
        top_s = ann_score(top_mapped_ids, truth_ids)
        top_learned_s = ann_score(top_learned_available, truth_ids)
        best_top = top[0] if top else {}
        our_rows = [r for r in task_rows if r.get('miner_uid') == UID or r.get('miner_hotkey') == HOTKEY]
        our_rows.sort(key=lambda r: float(r.get('final_score') or 0.0), reverse=True)
        our = our_rows[0] if our_rows else {}
        row = {
            'task_id': task, 'truth_n': len(truth_ids), 'has_payload': bool(payload),
            'top_final': best_top.get('final_score'), 'top_uid': best_top.get('miner_uid'),
            'our_final': our.get('final_score'), 'our_ann_score_public': our.get('annotation_score'),
            'payload_ann': payload_s, 'payload_vcf_ids': payload_vcf_s,
            'top_consensus_numeric': top_s, 'top_consensus_learned_available': top_learned_s,
            'consensus_n': len(consensus), 'top_numeric_ids_n': len(top_mapped_ids),
            'missing_payload_truth_ids': sorted(truth_ids - payload_ann_ids),
            'missing_top_truth_ids': sorted(truth_ids - top_mapped_ids),
            'top_not_payload_ids': sorted((top_mapped_ids & truth_ids) - payload_ann_ids),
            'fetch_error': fetch_error,
        }
        detail.append(row)
        rows_out.append(row)
    # Aggregate only tasks with a native payload: these are actionable for local genotyper/annotation patching.
    actionable = [r for r in rows_out if r['has_payload']]
    def agg_score(field):
        pred_tp = sum(r[field]['tp'] for r in actionable)
        pred_fp = sum(r[field]['fp'] for r in actionable)
        pred_fn = sum(r[field]['fn'] for r in actionable)
        denom = max(pred_tp + pred_fp, pred_tp + pred_fn) or 1
        return {'tp': pred_tp, 'fp': pred_fp, 'fn': pred_fn, 'score': pred_tp/denom}
    out = {
        'generated_at': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
        'method3_public_truth_used_live': False,
        'backtest_label_source': 'cached cftr2_annotations.json only',
        'tasks_total': len(rows_out),
        'tasks_with_native_payload': len(actionable),
        'learned_numeric_id_map_n': len(id_map),
        'learned_cftr2_annotation_n': len(learned),
        'aggregate_payload_tasks': {
            'payload_ann': agg_score('payload_ann'),
            'payload_vcf_ids': agg_score('payload_vcf_ids'),
            'top_consensus_numeric': agg_score('top_consensus_numeric'),
            'top_consensus_learned_available': agg_score('top_consensus_learned_available'),
        },
        'tasks': detail,
    }
    outdir = PROJECT/'data'; outdir.mkdir(exist_ok=True)
    stamp = time.strftime('%Y%m%dT%H%M%SZ', time.gmtime())
    jpath = outdir/f'sn55_annotation_numeric_id_backtest_{stamp}.json'
    tpath = outdir/f'sn55_annotation_numeric_id_backtest_{stamp}.tsv'
    latest_j = outdir/'sn55_annotation_numeric_id_backtest_latest.json'
    latest_t = outdir/'sn55_annotation_numeric_id_backtest_latest.tsv'
    text = json.dumps(out, indent=2)
    jpath.write_text(text); latest_j.write_text(text)
    header = ['task_id','has_payload','top_uid','top_final','our_final','public_ann','truth_n','payload_score','payload_tp_fp_fn','top_score','top_tp_fp_fn','top_learned_score','top_not_payload_ids','missing_payload_truth_ids']
    lines = ['\t'.join(header)]
    for r in detail:
        lines.append('\t'.join(map(str, [
            r['task_id'], r['has_payload'], r['top_uid'], r['top_final'], r['our_final'], r['our_ann_score_public'], r['truth_n'],
            f"{r['payload_ann']['score']:.4f}", f"{r['payload_ann']['tp']}/{r['payload_ann']['fp']}/{r['payload_ann']['fn']}",
            f"{r['top_consensus_numeric']['score']:.4f}", f"{r['top_consensus_numeric']['tp']}/{r['top_consensus_numeric']['fp']}/{r['top_consensus_numeric']['fn']}",
            f"{r['top_consensus_learned_available']['score']:.4f}", ','.join(r['top_not_payload_ids'][:20]), ','.join(r['missing_payload_truth_ids'][:20]),
        ])))
    t = '\n'.join(lines) + '\n'
    tpath.write_text(t); latest_t.write_text(t)
    print(f"tasks_total={out['tasks_total']} payload_tasks={out['tasks_with_native_payload']} learned_id_map={out['learned_numeric_id_map_n']} learned_annotations={out['learned_cftr2_annotation_n']}")
    print('AGG payload_tasks mode tp fp fn score')
    for mode, vals in out['aggregate_payload_tasks'].items():
        print(f"{mode} {vals['tp']} {vals['fp']} {vals['fn']} {vals['score']:.4f}")
    print('TASKS task top_final ours public_ann truth payload(tp/fp/fn/score) top_numeric(tp/fp/fn/score) top_not_payload_ids')
    for r in detail:
        p = r['payload_ann']; t = r['top_consensus_numeric']
        print(f"{r['task_id']} top={r['top_final']} ours={r['our_final']} ann={r['our_ann_score_public']} truth={r['truth_n']} payload={p['tp']}/{p['fp']}/{p['fn']}/{p['score']:.4f} top={t['tp']}/{t['fp']}/{t['fn']}/{t['score']:.4f} top_not_payload={','.join(r['top_not_payload_ids'][:12])}")
    print(f'wrote {jpath}')
    print(f'wrote {tpath}')


if __name__ == '__main__':
    main()
