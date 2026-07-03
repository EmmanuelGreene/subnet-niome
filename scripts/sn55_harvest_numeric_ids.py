#!/usr/bin/env python3
"""Harvest SN55 public API numeric CFTR2 IDs into local prior files."""
import json, re, time, urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
HEADERS = {"User-Agent":"Mozilla/5.0","Referer":"https://niome-leaderboard.genomes.io/","Accept":"application/json,text/plain,*/*"}
SCORES = "https://niome-api.genomes.io/api/miner_scores"
GT = "https://niome-api.genomes.io/api/tasks/ground_truth_urls"

def get_json(url, timeout=15):
    return json.loads(urllib.request.urlopen(urllib.request.Request(url, headers=HEADERS), timeout=timeout).read().decode('utf-8','replace'))

def is_num(x):
    return bool(re.fullmatch(r"\d{4,8}", str(x or "")))

def parse_vcf_map(log):
    out={}
    if not log or 'Miner VCF' not in log: return out
    for line in log.split('Miner VCF',1)[1].splitlines():
        if not line or line.startswith('#'): continue
        p=line.split('\t')
        if len(p) >= 5 and is_num(p[2]):
            chrom=p[0]; pos=p[1]; ref=p[3]; alt=p[4].split(',',1)[0]
            out[f"{chrom}|{pos}|{ref}|{alt}"] = p[2]
    return out

def load(path):
    try: return json.loads(path.read_text()) if path.exists() else {}
    except Exception: return {}

def save(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, separators=(',', ':'), sort_keys=True))

def harvest_current_truth():
    ann_path=ROOT/'data'/'sn55_learned_cftr2_annotations.json'
    ann=load(ann_path)
    try:
        urls=get_json(GT)
        ann_url=urls.get('annotations')
        if ann_url:
            data=get_json(ann_url)
            if isinstance(data, dict):
                before=len(ann); ann.update(data); save(ann_path, ann)
                return len(ann)-before, len(ann)
    except Exception as e:
        print(f"current_truth_err {type(e).__name__}:{e}", flush=True)
    return 0, len(ann)

def harvest_scores(max_pages=None):
    map_path=ROOT/'data'/'sn55_learned_vcf_numeric_id_map.json'
    idmap=load(map_path)
    first=get_json(f"{SCORES}?page=1&per_page=100")
    pages=int((first.get('pagination') or {}).get('pages') or 1)
    if max_pages: pages=min(pages, max_pages)
    items=first.get('items') or []
    new=0; scanned=0
    for page in range(1, pages+1):
        if page != 1:
            try: items=get_json(f"{SCORES}?page={page}&per_page=100").get('items') or []
            except Exception as e:
                print(f"score_page_err page={page} {type(e).__name__}:{e}", flush=True); continue
        for item in items:
            scanned += 1
            for k,v in parse_vcf_map(item.get('log') or '').items():
                if k not in idmap: new += 1
                idmap[k]=v
        if page % 100 == 0:
            save(map_path, idmap)
            print(f"progress page={page}/{pages} scores={scanned} map={len(idmap)} new={new}", flush=True)
        time.sleep(0.02)
    save(map_path, idmap)
    return scanned, new, len(idmap), pages

if __name__ == '__main__':
    added,total=harvest_current_truth()
    scanned,new,total_map,pages=harvest_scores()
    print(json.dumps({'truth_annotations_added':added,'truth_annotations_total':total,'score_pages':pages,'scores_scanned':scanned,'vcf_numeric_map_new':new,'vcf_numeric_map_total':total_map}, indent=2))
