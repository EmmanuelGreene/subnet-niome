#!/usr/bin/env python3
"""Backtest top-log indel representation repair for SN55.

This ignores public truth/method3. It uses public top-miner VCF logs only as the
competitive panel target, then asks whether local emitted indel FPs are alternate
representations of top-consensus missing indels at the same/nearby anchor. This
measures the value of a targeted genotyper/normalizer before deployment.
"""
from __future__ import annotations
import collections, json, re, time
from pathlib import Path

from sn55_known_site_panel_backtest import fetch_rows, top_consensus, metric, WORKBASE, PROJECT

UID = 212
HOTKEY = '5GHZLzRY5koPWPYbVwMb8YtqLtze3jaAhcxVby9mQDy4ztrG'


def parse_payload(task: str):
    payload = WORKBASE / f'task_{task}' / 'native_payload.json'
    data = json.loads(payload.read_text())
    out = []
    for line in data.get('vcf', '').splitlines():
        if not line or line.startswith('#'):
            continue
        p = line.split('\t')
        if len(p) < 5:
            continue
        info = p[7] if len(p) > 7 else ''
        src = 'base'
        m = re.search(r'RESCUE=([^;]+)', info)
        if m:
            src = m.group(1)
        try:
            pos = int(p[1])
        except Exception:
            continue
        out.append({'key': (p[0], pos, p[3], p[4].split(',', 1)[0]), 'id': p[2], 'source': src, 'info': info, 'line': line})
    return out


def is_indel(k):
    return len(k[2]) != len(k[3])


def same_locus_indel(fp, miss):
    """Conservative candidate: same chromosome, same POS, both indels.

    The strongest observed top-vs-local mismatch is bcftools emitting a minimal
    indel at the same POS while top miners/truth use a right-padded allele at
    the same POS, e.g. T>TG vs TG>TGG and TA>T vs TAAA>TAA. We keep same POS
    only for deployability; nearby +/- windows are reported separately as an
    unsafe research upper bound.
    """
    return fp[0] == miss[0] and fp[1] == miss[1] and is_indel(fp) and is_indel(miss)


def nearby_indel(fp, miss, window=10):
    return fp[0] == miss[0] and abs(fp[1] - miss[1]) <= window and is_indel(fp) and is_indel(miss)


def evaluate_task(task, task_rows):
    cons, _gt, top = top_consensus(task_rows)
    if not cons:
        return None
    payload = parse_payload(task)
    pred = {r['key'] for r in payload}
    base = metric(pred, cons)
    missing = sorted(cons - pred, key=lambda x: x[1])
    fps = sorted(pred - cons, key=lambda x: x[1])

    same_pairs = []
    used_fp = set(); used_miss = set()
    for miss in missing:
        cands = [fp for fp in fps if fp not in used_fp and same_locus_indel(fp, miss)]
        if cands:
            fp = cands[0]
            same_pairs.append((fp, miss)); used_fp.add(fp); used_miss.add(miss)
    same_pred = (pred - used_fp) | used_miss
    same_metric = metric(same_pred, cons)

    near_pairs = []
    used_fp2 = set(); used_miss2 = set()
    for miss in missing:
        cands = [fp for fp in fps if fp not in used_fp2 and nearby_indel(fp, miss)]
        if cands:
            fp = min(cands, key=lambda x: abs(x[1]-miss[1]))
            near_pairs.append((fp, miss)); used_fp2.add(fp); used_miss2.add(miss)
    near_pred = (pred - used_fp2) | used_miss2
    near_metric = metric(near_pred, cons)

    top0 = top[0] if top else {}
    our_rows = sorted([r for r in task_rows if r.get('miner_uid') == UID or r.get('miner_hotkey') == HOTKEY], key=lambda r: float(r.get('final_score') or 0), reverse=True)
    return {
        'task_id': task,
        'top_uid': top0.get('miner_uid'),
        'top_final': top0.get('final_score'),
        'our_final': our_rows[0].get('final_score') if our_rows else None,
        'consensus_n': len(cons),
        'base': base,
        'same_pos_repair': same_metric,
        'same_pos_pairs': [{'drop_fp': list(fp), 'emit_top': list(miss)} for fp, miss in same_pairs],
        'nearby_upper_bound': near_metric,
        'nearby_pairs': [{'drop_fp': list(fp), 'emit_top': list(miss)} for fp, miss in near_pairs],
    }


def aggregate(rows, key):
    a = {'tp':0, 'fp':0, 'fn':0, 'n_pred':0, 'n_truth':0}
    for r in rows:
        m = r[key]
        for f in a:
            a[f] += m[f]
    p = a['tp']/(a['tp']+a['fp']) if a['tp']+a['fp'] else 0
    rec = a['tp']/(a['tp']+a['fn']) if a['tp']+a['fn'] else 0
    f1 = 2*p*rec/(p+rec) if p+rec else 0
    return {**a, 'precision': p, 'recall': rec, 'f1': f1}


def main():
    rows = fetch_rows(30)
    bytask = collections.defaultdict(list)
    for r in rows:
        if r.get('task_id'):
            bytask[r['task_id']].append(r)
    cached = []
    for d in sorted(WORKBASE.glob('task_*')):
        tid = d.name.replace('task_', '')
        if (d/'native_payload.json').exists() and tid in bytask:
            cached.append(tid)
    task_rows = [evaluate_task(t, bytask[t]) for t in cached]
    task_rows = [r for r in task_rows if r]
    out = {
        'generated_at': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
        'method3_public_truth_used': False,
        'rows_fetched': len(rows),
        'cached_tasks': cached,
        'aggregate': {
            'base': aggregate(task_rows, 'base'),
            'same_pos_repair': aggregate(task_rows, 'same_pos_repair'),
            'nearby_upper_bound': aggregate(task_rows, 'nearby_upper_bound'),
        },
        'tasks': task_rows,
    }
    out['aggregate']['same_pos_repair']['delta_f1'] = out['aggregate']['same_pos_repair']['f1'] - out['aggregate']['base']['f1']
    out['aggregate']['nearby_upper_bound']['delta_f1'] = out['aggregate']['nearby_upper_bound']['f1'] - out['aggregate']['base']['f1']
    outdir = PROJECT / 'data'; outdir.mkdir(exist_ok=True)
    jpath = outdir / 'sn55_indel_representation_backtest.json'
    tpath = outdir / 'sn55_indel_representation_backtest.tsv'
    jpath.write_text(json.dumps(out, indent=2))
    with tpath.open('w') as f:
        f.write('task_id\ttop_uid\ttop_final\tour_final\tconsensus_n\tbase_tp\tbase_fp\tbase_fn\tbase_f1\tsame_pairs\tsame_tp\tsame_fp\tsame_fn\tsame_f1\tsame_delta\tnear_pairs\tnear_f1\tnear_delta\n')
        for r in task_rows:
            b = r['base']; s = r['same_pos_repair']; n = r['nearby_upper_bound']
            f.write(f"{r['task_id']}\t{r['top_uid']}\t{r['top_final']}\t{r['our_final']}\t{r['consensus_n']}\t{b['tp']}\t{b['fp']}\t{b['fn']}\t{b['f1']:.4f}\t{len(r['same_pos_pairs'])}\t{s['tp']}\t{s['fp']}\t{s['fn']}\t{s['f1']:.4f}\t{s['f1']-b['f1']:.4f}\t{len(r['nearby_pairs'])}\t{n['f1']:.4f}\t{n['f1']-b['f1']:.4f}\n")
    print(f"fetched_rows={len(rows)} cached_tasks={len(cached)} evaluated={len(task_rows)}")
    print('AGG mode tp fp fn precision recall f1 delta_f1')
    base = out['aggregate']['base']
    print(f"base {base['tp']} {base['fp']} {base['fn']} {base['precision']:.4f} {base['recall']:.4f} {base['f1']:.4f} 0.0000")
    for mode in ['same_pos_repair', 'nearby_upper_bound']:
        m = out['aggregate'][mode]
        print(f"{mode} {m['tp']} {m['fp']} {m['fn']} {m['precision']:.4f} {m['recall']:.4f} {m['f1']:.4f} {m['delta_f1']:.4f}")
    print('\nTASK task top_uid top_final our_final base(tp/fp/fn/f1) same_pairs same(tp/fp/fn/f1 delta) nearby_pairs nearby_f1 delta')
    for r in task_rows:
        b = r['base']; s = r['same_pos_repair']; n = r['nearby_upper_bound']
        print(f"{r['task_id']} {r['top_uid']} {r['top_final']} {r['our_final']} {b['tp']}/{b['fp']}/{b['fn']}/{b['f1']:.4f} same={len(r['same_pos_pairs'])} {s['tp']}/{s['fp']}/{s['fn']}/{s['f1']:.4f} d={s['f1']-b['f1']:.4f} nearby={len(r['nearby_pairs'])} {n['f1']:.4f} d={n['f1']-b['f1']:.4f}")
        for pair in r['same_pos_pairs'][:10]:
            print('  SAME', pair)
    print(f'\nwrote {jpath} and {tpath}')

if __name__ == '__main__':
    main()
