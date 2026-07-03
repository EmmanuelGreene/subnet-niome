#!/usr/bin/env python3
"""Mine public NIOME top VCF logs and compare latest top consensus to our output.
No deployment; this is the panel-building artifact for targeted genotyper work.
"""
import collections, json, urllib.request, time
from pathlib import Path
HOTKEY='5GHZLzRY5koPWPYbVwMb8YtqLtze3jaAhcxVby9mQDy4ztrG'
UID=212
API='https://niome-api.genomes.io/api/miner_scores?per_page=100&page={}'

def fetch_pages(n=15):
    rows=[]
    for p in range(1,n+1):
        for a in range(3):
            try:
                req=urllib.request.Request(API.format(p),headers={'User-Agent':'Mozilla/5.0'})
                data=json.load(urllib.request.urlopen(req,timeout=20))
                items=data.get('items') or data.get('data') or []
                rows.extend(items)
                break
            except Exception as e:
                if a==2: print('WARN page',p,'failed',repr(e))
                time.sleep(1+a)
    return rows

def vcf_records(log):
    out=[]
    for line in (log or '').splitlines():
        if not line.startswith('chr'):
            continue
        p=line.split('\t')
        if len(p)<5:
            continue
        try: pos=int(p[1])
        except Exception: continue
        gt=(p[9].split(':')[0] if len(p)>9 and p[9] else '')
        out.append({'chrom':p[0],'pos':pos,'id':p[2],'ref':p[3],'alt':p[4].split(',')[0],'gt':gt,'qual':p[5] if len(p)>5 else '', 'filter':p[6] if len(p)>6 else ''})
    return out

def key(r): return (r['chrom'],r['pos'],r['ref'],r['alt'])

def main():
    rows=fetch_pages()
    bytask=collections.defaultdict(list)
    for r in rows:
        if r.get('task_id'):
            bytask[r['task_id']].append(r)
    print('rows',len(rows),'tasks',len(bytask))
    panel=collections.Counter(); panel_gt=collections.defaultdict(collections.Counter)
    task_summaries=[]
    for tid, trs in bytask.items():
        with_vcf=[r for r in trs if vcf_records(r.get('log'))]
        if len(with_vcf)<5: continue
        with_vcf.sort(key=lambda r: float(r.get('final_score') or 0), reverse=True)
        top=with_vcf[:min(20,len(with_vcf))]
        votes=collections.Counter(); gt_votes=collections.defaultdict(collections.Counter)
        for row in top:
            seen=set()
            for rec in vcf_records(row.get('log')):
                k=key(rec)
                if k in seen: continue
                seen.add(k); votes[k]+=1; gt_votes[k][rec['gt']]+=1
        min_votes=max(3, len(top)//2)
        consensus=[(k,c,gt_votes[k].most_common(1)[0]) for k,c in votes.items() if c>=min_votes]
        for k,c,gt in consensus:
            panel[k]+=1; panel_gt[k][gt[0]]+=1
        top_score=float(top[0].get('final_score') or 0)
        task_summaries.append((tid, len(trs), len(consensus), top_score, top[0].get('miner_uid')))
    task_summaries.sort(key=lambda x: x[0])
    print('task_summaries')
    for x in task_summaries[-10:]: print(x)
    latest=collections.Counter(r.get('task_id') for r in rows).most_common(1)[0][0]
    trs=bytask[latest]
    top_rows=sorted([r for r in trs if vcf_records(r.get('log'))], key=lambda r: float(r.get('final_score') or 0), reverse=True)
    our_rows=sorted([r for r in trs if r.get('miner_uid')==UID or r.get('miner_hotkey')==HOTKEY], key=lambda r: float(r.get('final_score') or 0), reverse=True)
    top_set=set(key(x) for x in vcf_records(top_rows[0].get('log'))) if top_rows else set()
    our_set=set(key(x) for x in vcf_records(our_rows[0].get('log'))) if our_rows else set()
    print('\nlatest',latest)
    if top_rows: print('top',top_rows[0].get('miner_uid'),top_rows[0].get('final_score'),top_rows[0].get('vcf_score') or top_rows[0].get('f1_score'),top_rows[0].get('annotation_score'),'n',len(top_set))
    if our_rows: print('ours',our_rows[0].get('final_score'),our_rows[0].get('vcf_score') or our_rows[0].get('f1_score'),our_rows[0].get('annotation_score'),'n',len(our_set),'overlap',len(top_set & our_set),'missing',len(top_set-our_set),'extra',len(our_set-top_set))
    print('\nlatest_missing_top_with_global_panel_support')
    for k in sorted(top_set-our_set, key=lambda x:x[1]):
        print(k,'global_tasks',panel[k],'gt',panel_gt[k].most_common(1)[:2])
    print('\nrecurring_panel_top50')
    for k,c in panel.most_common(50):
        print(k,'tasks',c,'gt',panel_gt[k].most_common(1)[0])
    out={'latest_task':latest,'panel':[{'chrom':k[0],'pos':k[1],'ref':k[2],'alt':k[3],'task_count':c,'gt':panel_gt[k].most_common(1)[0][0]} for k,c in panel.most_common()]}
    Path('data/sn55_top_public_panel.json').write_text(json.dumps(out,indent=2))
    print('\nwrote data/sn55_top_public_panel.json variants',len(out['panel']))
if __name__=='__main__': main()
