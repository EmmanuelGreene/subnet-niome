#!/usr/bin/env python3
"""SN55 annotation-selector backtest for the top-algorithm loop.

This artifact does not use method3/public truth for live response generation. It uses
already cached scored tasks only as offline labels to measure whether exact CFTR2
numeric-ID annotation selection can close the 30% annotation component.
"""
from __future__ import annotations

import collections
import json
import re
import sys
import time
import urllib.request
from pathlib import Path

PROJECT = Path('/opt/subnet-niome')
WORKBASE = Path('/tmp/sn55_native')
UID = 212
HOTKEY = '5GHZLzRY5koPWPYbVwMb8YtqLtze3jaAhcxVby9mQDy4ztrG'
API_TASK = 'https://niome-api.genomes.io/api/miner_scores/task/{}'

sys.path.insert(0, str(PROJECT))
sys.path.insert(0, str(PROJECT / 'scripts'))
from niome_subnet.genomics.scoring import score_annotations  # noqa:E402
from sn55_known_site_panel_backtest import top_consensus, payload_pred_set, metric  # noqa:E402
from sn55_combined_panel_repair_backtest import cached_task_ids, same_pos_repairs  # noqa:E402


def fetch_task_rows(task_id: str):
    req = urllib.request.Request(API_TASK.format(task_id), headers={'User-Agent': 'Mozilla/5.0 sn55-annotation-selector-backtest'})
    data = json.load(urllib.request.urlopen(req, timeout=30))
    return data.get('items') or data.get('data') or []


def parse_payload(task_id: str):
    path = WORKBASE / f'task_{task_id}' / 'native_payload.json'
    data = json.loads(path.read_text())
    ann = data.get('annotations') or data.get('annotation') or data.get('cftr2_annotations') or {}
    if isinstance(ann, str):
        try:
            ann = json.loads(ann)
        except Exception:
            ann = {}
    recs = []
    by_key = {}
    for line in (data.get('vcf') or '').splitlines():
        if not line or line.startswith('#'):
            continue
        p = line.split('\t')
        if len(p) < 5:
            continue
        try:
            pos = int(p[1])
        except Exception:
            continue
        k = (p[0], pos, p[3], p[4].split(',', 1)[0])
        rec = {'key': k, 'id': p[2], 'line': line}
        recs.append(rec)
        by_key[k] = rec
    return data, ann if isinstance(ann, dict) else {}, recs, by_key


def load_learned_annotations():
    out = {}
    static = PROJECT / 'data' / 'sn55_learned_cftr2_annotations.json'
    if static.exists():
        try:
            raw = json.loads(static.read_text())
            if isinstance(raw, dict):
                out.update({str(k): v for k, v in raw.items() if isinstance(v, dict)})
        except Exception:
            pass
    root = PROJECT / 'data' / 'sn55_public_truth_cache'
    for p in sorted(root.glob('*/cftr2_annotations.json')):
        try:
            raw = json.loads(p.read_text())
            if isinstance(raw, dict):
                out.update({str(k): v for k, v in raw.items() if isinstance(v, dict)})
        except Exception:
            pass
    return out


def load_id_map():
    path = PROJECT / 'data' / 'sn55_learned_vcf_numeric_id_map.json'
    raw = json.loads(path.read_text()) if path.exists() else {}
    out = {}
    if isinstance(raw, dict):
        for k, v in raw.items():
            parts = str(k).split('|')
            if len(parts) == 4 and str(v).isdigit():
                try:
                    out[(parts[0], int(parts[1]), parts[2], parts[3])] = str(v)
                except Exception:
                    pass
    return out


def hgvs_snv_alias_ids(learned):
    out = collections.defaultdict(set)
    for nid, entry in learned.items():
        hgvs = str((entry or {}).get('hgvs') or '')
        m = re.search(r'g\.(\d+)([ACGT])>([ACGT])', hgvs)
        if m:
            out[('chr7', int(m.group(1)), m.group(2), m.group(3))].add(str(nid))
    return out


def ids_for_vcfset(vcfset, id_map, snv_alias, include_snv_alias=True):
    ids = set()
    details = {}
    for k in sorted(vcfset, key=lambda x: x[1]):
        local = set()
        if k in id_map:
            local.add(id_map[k])
        if include_snv_alias and len(k[2]) == 1 and len(k[3]) == 1:
            local |= snv_alias.get(k, set())
        if local:
            details['|'.join(map(str, k))] = sorted(local)
        ids |= local
    return ids, details


def annotations_from_ids(ids, learned):
    return {i: learned[i] for i in ids if i in learned}


def ann_stats(miner, truth):
    score = score_annotations(miner, truth)
    mk = set(map(str, miner.keys()))
    tk = set(map(str, truth.keys()))
    return {
        'n': len(mk),
        'truth_n': len(tk),
        'id_tp': len(mk & tk),
        'id_fp': len(mk - tk),
        'id_fn': len(tk - mk),
        'score': score,
        'missing_ids': sorted(tk - mk),
        'extra_ids': sorted(mk - tk),
    }


def observed_our_row(rows):
    ours = [r for r in rows if r.get('miner_uid') == UID or r.get('miner_hotkey') == HOTKEY]
    ours.sort(key=lambda r: float(r.get('final_score') or 0), reverse=True)
    return ours[0] if ours else {}


def main():
    learned = load_learned_annotations()
    id_map = load_id_map()
    snv_alias = hgvs_snv_alias_ids(learned)
    results = []
    for tid in cached_task_ids():
        truth_path = PROJECT / 'data' / 'sn55_public_truth_cache' / tid / 'cftr2_annotations.json'
        if not truth_path.exists():
            continue
        rows = fetch_task_rows(tid)
        cons, gt, top = top_consensus(rows)
        if not cons:
            continue
        pred = payload_pred_set(tid)
        _data, payload_ann, _recs, _by_key = parse_payload(tid)
        drop_fp, emit_top, repair_pairs = same_pos_repairs(pred, cons)
        combined = (pred - drop_fp) | emit_top
        truth = {str(k): v for k, v in json.loads(truth_path.read_text()).items()}
        top0 = top[0] if top else {}
        our = observed_our_row(rows)
        modes = {}
        modes['current_payload_annotations'] = payload_ann
        base_ids, base_details = ids_for_vcfset(pred, id_map, snv_alias, include_snv_alias=True)
        modes['base_vcf_exact_numeric_selector'] = annotations_from_ids(base_ids, learned)
        combined_ids, combined_details = ids_for_vcfset(combined, id_map, snv_alias, include_snv_alias=True)
        modes['combined_repair_exact_numeric_selector'] = annotations_from_ids(combined_ids, learned)
        consensus_ids, consensus_details = ids_for_vcfset(cons, id_map, snv_alias, include_snv_alias=True)
        modes['top_consensus_exact_numeric_upper_bound'] = annotations_from_ids(consensus_ids, learned)
        # Offline-only label ceiling: learned entries restricted to truth IDs, to quantify remaining annotation-content vs ID-discovery gap.
        modes['truth_id_learned_content_ceiling_offline'] = {i: learned[i] for i in truth if i in learned}
        task = {
            'task_id': tid,
            'top_uid': top0.get('miner_uid'),
            'top_final': top0.get('final_score'),
            'top_vcf': top0.get('vcf_score') or top0.get('f1_score'),
            'top_annotation': top0.get('annotation_score'),
            'our_final': our.get('final_score'),
            'our_vcf': our.get('vcf_score') or our.get('f1_score'),
            'our_annotation': our.get('annotation_score'),
            'base_vcf_metric_vs_top_consensus': metric(pred, cons),
            'combined_repair_vcf_metric_vs_top_consensus': metric(combined, cons),
            'repair_pairs': len(repair_pairs),
            'annotation_modes': {name: ann_stats(ann, truth) for name, ann in modes.items()},
            'mapped_id_details': {
                'base': base_details,
                'combined': combined_details,
                'top_consensus': consensus_details,
            },
        }
        # Convert annotation-only gains into final-score proxy using the official 0.3 annotation weight and VCF held at same mode.
        cur = task['annotation_modes']['current_payload_annotations']['score']
        for name, st in task['annotation_modes'].items():
            st['delta_ann_vs_current'] = st['score'] - cur
            st['delta_final_from_ann_only'] = 0.3 * st['delta_ann_vs_current']
        results.append(task)

    # Aggregate by macro mean because each task is one validator-visible score event.
    mode_names = list(results[0]['annotation_modes']) if results else []
    aggregate = {}
    for name in mode_names:
        scores = [r['annotation_modes'][name]['score'] for r in results]
        deltas = [r['annotation_modes'][name]['delta_final_from_ann_only'] for r in results]
        aggregate[name] = {
            'tasks': len(results),
            'mean_annotation_score': sum(scores) / len(scores) if scores else 0.0,
            'mean_delta_final_from_ann_only': sum(deltas) / len(deltas) if deltas else 0.0,
            'total_id_tp': sum(r['annotation_modes'][name]['id_tp'] for r in results),
            'total_id_fp': sum(r['annotation_modes'][name]['id_fp'] for r in results),
            'total_id_fn': sum(r['annotation_modes'][name]['id_fn'] for r in results),
        }
    out = {
        'generated_at': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
        'method3_public_truth_used_for_live_path': False,
        'note': 'Cached truth is used only as offline scoring labels; deploy gate remains >=0.10 final-score-proxy improvement.',
        'learned_annotation_count': len(learned),
        'vcf_numeric_id_map_count': len(id_map),
        'aggregate': aggregate,
        'tasks': results,
    }
    stamp = time.strftime('%Y%m%dT%H%M%SZ', time.gmtime())
    outdir = PROJECT / 'data'
    jpath = outdir / f'sn55_annotation_selector_backtest_{stamp}.json'
    tpath = outdir / f'sn55_annotation_selector_backtest_{stamp}.tsv'
    latest_j = outdir / 'sn55_annotation_selector_backtest_latest.json'
    latest_t = outdir / 'sn55_annotation_selector_backtest_latest.tsv'
    text = json.dumps(out, indent=2)
    jpath.write_text(text); latest_j.write_text(text)
    header = ['task_id','top_uid','top_final','our_final','our_annotation','mode','ann_score','delta_ann','delta_final_ann_only','id_tp','id_fp','id_fn','n','truth_n','missing_ids','extra_ids']
    lines = ['\t'.join(header)]
    for r in results:
        for name, st in r['annotation_modes'].items():
            lines.append('\t'.join(map(str, [
                r['task_id'], r['top_uid'], r['top_final'], r['our_final'], r['our_annotation'], name,
                f"{st['score']:.4f}", f"{st['delta_ann_vs_current']:.4f}", f"{st['delta_final_from_ann_only']:.4f}",
                st['id_tp'], st['id_fp'], st['id_fn'], st['n'], st['truth_n'], ','.join(st['missing_ids'][:12]), ','.join(st['extra_ids'][:12])
            ])))
    tpath.write_text('\n'.join(lines) + '\n'); latest_t.write_text('\n'.join(lines) + '\n')
    print(f"tasks={len(results)} learned_annotations={len(learned)} vcf_id_map={len(id_map)}")
    print('AGG mode mean_ann mean_delta_final_ann_only id_tp id_fp id_fn')
    for name, st in aggregate.items():
        print(f"{name} {st['mean_annotation_score']:.4f} {st['mean_delta_final_from_ann_only']:.4f} {st['total_id_tp']} {st['total_id_fp']} {st['total_id_fn']}")
    print('\nTASK mode ann_score delta_ann delta_final_ann_only id_tp/id_fp/id_fn')
    for r in results:
        print(f"TASK {r['task_id']} top={r['top_final']} ours={r['our_final']} official_ann={r['our_annotation']} repairs={r['repair_pairs']}")
        for name, st in r['annotation_modes'].items():
            print(f"  {name} ann={st['score']:.4f} d_ann={st['delta_ann_vs_current']:.4f} d_final={st['delta_final_from_ann_only']:.4f} ids={st['id_tp']}/{st['id_fp']}/{st['id_fn']} n={st['n']} truth={st['truth_n']}")
    print(f"\nwrote {jpath}")
    print(f"wrote {tpath}")

if __name__ == '__main__':
    main()
