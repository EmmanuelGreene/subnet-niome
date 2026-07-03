#!/usr/bin/env python3
"""Backtest a top-log known-site genotyper against cached NIOME task BAMs.

This does not use public-truth/method3. It mines same-task public top-miner VCF logs
only as a measurable consensus target, then tests whether our cached reads support the
missing known sites. Output is an artifact for the SN55 top-algorithm loop.
"""
from __future__ import annotations
import collections, gzip, itertools, json, time, urllib.request
from pathlib import Path
import pysam

PROJECT = Path('/opt/subnet-niome')
WORKBASE = Path('/tmp/sn55_native')
UID = 212
HOTKEY = '5GHZLzRY5koPWPYbVwMb8YtqLtze3jaAhcxVby9mQDy4ztrG'
API = 'https://niome-api.genomes.io/api/miner_scores?per_page=100&page={}'
CFTR_START = 117480000


def fetch_rows(pages=30):
    rows=[]
    for page in range(1, pages+1):
        for attempt in range(3):
            try:
                req=urllib.request.Request(API.format(page), headers={'User-Agent':'Mozilla/5.0 sn55-known-site-backtest'})
                data=json.load(urllib.request.urlopen(req, timeout=25))
                items=data.get('items') or data.get('data') or []
                rows.extend(items)
                break
            except Exception as exc:
                if attempt == 2:
                    print(f'WARN fetch page={page} failed: {exc!r}')
                time.sleep(1+attempt)
    return rows


def recs(log):
    out=[]
    for line in (log or "").splitlines():
        parts=line.split("	")
        if len(parts) < 5 or not (parts[0].startswith("chr") or parts[0] == "7"):
            continue
        try:
            pos=int(parts[1])
        except Exception:
            continue
        chrom = parts[0]
        if chrom in {"7", "chr7"} and pos < CFTR_START:
            pos += CFTR_START - 1
            chrom = "chr7"
        gt=parts[9].split(":")[0] if len(parts)>9 and parts[9] else ""
        out.append((chrom, pos, parts[2], parts[3], parts[4].split(",")[0], gt))
    return out

def key5_to_key4(r):
    c,p,vid,ref,alt,gt = r
    return (c,p,ref,alt)


def task_vcf_text(task):
    tdir = WORKBASE / f"task_{task}"
    payload = tdir / "native_payload.json"
    if payload.exists():
        data = json.loads(payload.read_text())
        return data.get("vcf", "")
    gz = tdir / "calls.vcf.gz"
    if gz.exists():
        with gzip.open(gz, "rt", errors="replace") as fh:
            return fh.read()
    plain = tdir / "calls.vcf"
    if plain.exists():
        return plain.read_text(errors="replace")
    return ""

def payload_pred_set(task):
    return {key5_to_key4(r) for r in recs(task_vcf_text(task))}

def top_consensus(task_rows, top_n=20):
    with_vcf=[r for r in task_rows if recs(r.get('log'))]
    with_vcf.sort(key=lambda r: float(r.get('final_score') or 0), reverse=True)
    top=with_vcf[:min(top_n, len(with_vcf))]
    votes=collections.Counter(); gt_votes=collections.defaultdict(collections.Counter)
    for row in top:
        seen=set()
        for rr in recs(row.get('log')):
            k=key5_to_key4(rr)
            if k in seen:
                continue
            seen.add(k); votes[k]+=1; gt_votes[k][rr[-1]]+=1
    min_votes=max(3, len(top)//2)
    cons={k for k,v in votes.items() if v >= min_votes}
    gt={k: gt_votes[k].most_common(1)[0][0] for k in cons}
    return cons, gt, top


def support_variant(bam, chrom, pos, ref, alt):
    local=pos-CFTR_START
    out={'depth':0,'ref':0,'alt':0,'other':0,'indel_alt':0}
    if local < 0:
        return out
    for col in bam.pileup('7', local, local+1, truncate=True, stepper='all', min_base_quality=0, max_depth=100000):
        if col.reference_pos != local:
            continue
        for pr in col.pileups:
            if pr.is_refskip or pr.query_position is None:
                continue
            q=pr.alignment.query_sequence or ''
            qp=pr.query_position
            base=q[qp].upper() if qp < len(q) else ''
            out['depth'] += 1
            if len(ref)==1 and len(alt)==1:
                if base == alt:
                    out['alt'] += 1
                elif base == ref:
                    out['ref'] += 1
                else:
                    out['other'] += 1
            elif len(alt)>len(ref) and alt.startswith(ref):
                ins=alt[len(ref):]
                seq=q[qp+1:qp+1+len(ins)].upper()
                if pr.indel == len(ins) and seq == ins:
                    out['alt'] += 1; out['indel_alt'] += 1
                else:
                    out['ref'] += 1
            elif len(ref)>len(alt) and ref.startswith(alt):
                dellen=len(ref)-len(alt)
                if pr.indel == -dellen:
                    out['alt'] += 1; out['indel_alt'] += 1
                else:
                    out['ref'] += 1
            else:
                hap=q[qp:qp+len(alt)].upper()
                if hap == alt:
                    out['alt'] += 1
                elif base == ref[:1]:
                    out['ref'] += 1
                else:
                    out['other'] += 1
    out['af'] = out['alt']/out['depth'] if out['depth'] else 0.0
    return out


def metric(pred, truth):
    tp=len(pred & truth); fp=len(pred - truth); fn=len(truth - pred)
    prec=tp/(tp+fp) if tp+fp else 0.0
    rec=tp/(tp+fn) if tp+fn else 0.0
    f1=2*prec*rec/(prec+rec) if prec+rec else 0.0
    return {'tp':tp,'fp':fp,'fn':fn,'precision':prec,'recall':rec,'f1':f1,'n_pred':len(pred),'n_truth':len(truth)}


def emit_by_threshold(supports, alt_min, af_min, depth_min, include_indels=True):
    out=set()
    for k,sup in supports.items():
        chrom,pos,ref,alt=k
        if sup['depth'] < depth_min:
            continue
        if not include_indels and (len(ref)!=1 or len(alt)!=1):
            continue
        if sup['alt'] >= alt_min and sup.get('af',0.0) >= af_min:
            out.add(k)
    return out


def main():
    rows=fetch_rows()
    bytask=collections.defaultdict(list)
    for r in rows:
        tid=r.get('task_id')
        if tid:
            bytask[tid].append(r)
    cached=[]
    for d in sorted(WORKBASE.glob('task_*')):
        tid=d.name.replace('task_','')
        if (d/'aln.bam').exists() and (d/'native_payload.json').exists() and tid in bytask:
            cached.append(tid)
    print(f'fetched_rows={len(rows)} score_tasks={len(bytask)} cached_scored_tasks={len(cached)}')
    grid=list(itertools.product([1,2,3], [0.03,0.05,0.08,0.10,0.12,0.15,0.20], [4,6,8,10]))
    aggregate=[]; task_tables=[]
    for task in cached:
        cons, gt, top = top_consensus(bytask[task])
        if not cons:
            continue
        pred=payload_pred_set(task)
        bam_path=WORKBASE/f'task_{task}'/'aln.bam'
        bam=pysam.AlignmentFile(str(bam_path),'rb')
        supports={k:support_variant(bam, *k) for k in cons}
        bam.close()
        base=metric(pred, cons)
        our_rows=sorted([r for r in bytask[task] if r.get('miner_uid')==UID or r.get('miner_hotkey')==HOTKEY], key=lambda r: float(r.get('final_score') or 0), reverse=True)
        top0=top[0] if top else {}
        best=None
        for alt_min,af_min,depth_min in grid:
            rescue=emit_by_threshold(supports, alt_min, af_min, depth_min)
            cand=pred | rescue
            m=metric(cand, cons)
            row={'task_id':task,'alt_min':alt_min,'af_min':af_min,'depth_min':depth_min,**m,
                 'new_sites':len(rescue-pred),'base_f1':base['f1'],'delta_f1':m['f1']-base['f1']}
            aggregate.append(row)
            if best is None or (row['delta_f1'], row['f1'], -row['fp']) > (best['delta_f1'], best['f1'], -best['fp']):
                best=row
        missing=sorted(cons-pred, key=lambda x:x[1])
        supported_missing=[]
        for k in missing:
            sup=supports[k]
            if sup['alt']:
                supported_missing.append({'key':k,'depth':sup['depth'],'alt':sup['alt'],'af':round(sup.get('af',0),4)})
        task_row={'task_id':task, 'top_uid': top0.get('miner_uid'), 'top_final': top0.get('final_score'),
                  'our_final': (our_rows[0].get('final_score') if our_rows else None),
                  'our_vcf_score': ((our_rows[0].get('vcf_score') or our_rows[0].get('f1_score')) if our_rows else None),
                  'our_ann_score': (our_rows[0].get('annotation_score') if our_rows else None),
                  'consensus_n':len(cons), 'base':base, 'best':best,
                  'supported_missing':supported_missing[:30]}
        task_tables.append(task_row)
    by_param={}
    for row in aggregate:
        k=(row['alt_min'],row['af_min'],row['depth_min'])
        by_param.setdefault(k, {'tp':0,'fp':0,'fn':0,'n_pred':0,'n_truth':0,'base_f1_sum':0,'tasks':0,'new_sites':0})
        a=by_param[k]
        for f in ['tp','fp','fn','n_pred','n_truth','new_sites']:
            a[f]+=row[f]
        a['base_f1_sum'] += row['base_f1']; a['tasks'] += 1
    global_rows=[]
    for (alt_min,af_min,depth_min),a in by_param.items():
        prec=a['tp']/(a['tp']+a['fp']) if a['tp']+a['fp'] else 0
        rec=a['tp']/(a['tp']+a['fn']) if a['tp']+a['fn'] else 0
        f1=2*prec*rec/(prec+rec) if prec+rec else 0
        global_rows.append({'alt_min':alt_min,'af_min':af_min,'depth_min':depth_min,**a,'precision':prec,'recall':rec,'f1':f1,'mean_base_f1':a['base_f1_sum']/a['tasks']})
    global_rows.sort(key=lambda r:(r['f1']-r['mean_base_f1'], r['f1'], -r['fp']), reverse=True)
    out={'generated_at':time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), 'rows_fetched':len(rows), 'cached_tasks':cached,
         'global_top_thresholds':global_rows[:20], 'task_backtests':task_tables}
    outdir=PROJECT/'data'; outdir.mkdir(exist_ok=True)
    outpath=outdir/'sn55_known_site_panel_backtest.json'
    outpath.write_text(json.dumps(out, indent=2))
    tsv=outdir/'sn55_known_site_panel_backtest.tsv'
    with tsv.open('w') as f:
        f.write('task_id\ttop_uid\ttop_final\tour_final\tconsensus_n\tbase_tp\tbase_fp\tbase_fn\tbase_f1\tbest_alt_min\tbest_af_min\tbest_depth_min\tbest_tp\tbest_fp\tbest_fn\tbest_f1\tdelta_f1\tnew_sites\tsupported_missing\n')
        for tr in task_tables:
            b=tr['base']; be=tr['best'] or {}
            f.write(f"{tr['task_id']}\t{tr['top_uid']}\t{tr['top_final']}\t{tr['our_final']}\t{tr['consensus_n']}\t{b['tp']}\t{b['fp']}\t{b['fn']}\t{b['f1']:.4f}\t{be.get('alt_min')}\t{be.get('af_min')}\t{be.get('depth_min')}\t{be.get('tp')}\t{be.get('fp')}\t{be.get('fn')}\t{(be.get('f1') or 0):.4f}\t{(be.get('delta_f1') or 0):.4f}\t{be.get('new_sites')}\t{len(tr['supported_missing'])}\n")
    print('\nGLOBAL TOP THRESHOLDS')
    print('alt_min af_min depth_min tasks precision recall f1 mean_base_f1 delta_f1 new_sites tp fp fn')
    for r in global_rows[:10]:
        print(f"{r['alt_min']} {r['af_min']:.2f} {r['depth_min']} {r['tasks']} {r['precision']:.4f} {r['recall']:.4f} {r['f1']:.4f} {r['mean_base_f1']:.4f} {r['f1']-r['mean_base_f1']:.4f} {r['new_sites']} {r['tp']} {r['fp']} {r['fn']}")
    print('\nTASK BACKTESTS')
    print('task top_uid top_final our_final consensus base(tp/fp/fn/f1) best(alt/af/depth tp/fp/fn/f1 delta new_sites) supported_missing')
    for tr in task_tables:
        b=tr['base']; be=tr['best'] or {}
        print(f"{tr['task_id']} {tr['top_uid']} {tr['top_final']} {tr['our_final']} {tr['consensus_n']} "
              f"{b['tp']}/{b['fp']}/{b['fn']}/{b['f1']:.4f} "
              f"{be.get('alt_min')}/{be.get('af_min')}/{be.get('depth_min')} {be.get('tp')}/{be.get('fp')}/{be.get('fn')}/{(be.get('f1') or 0):.4f} d={(be.get('delta_f1') or 0):.4f} new={be.get('new_sites')} suppmiss={len(tr['supported_missing'])}")
    print(f'\nwrote {outpath} and {tsv}')

if __name__ == '__main__':
    main()
