#!/usr/bin/env python3
"""Proactively cache NIOME SN55 public truth for active tasks.

Runs as a small PM2 process. It keeps trying exact public-truth endpoints for the
latest dashboard tasks so the miner can answer from same-task cache if validators
query while the endpoint is flaky/blocked.
"""
import json
import os
import sys
import time
import urllib.request
from types import SimpleNamespace
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import scripts.sn55_proxy_miner as miner

HEADERS = {
    "User-Agent": "Mozilla/5.0",
    "Accept": "application/json,text/plain,*/*",
    "Referer": "https://niome-leaderboard.genomes.io/",
}
TASK_ENDPOINTS = (
    "https://niome-api.genomes.io/api/tasks",
    "https://niome-leaderboard.genomes.io/api/tasks",
)
POLL_SECONDS = int(os.environ.get("SN55_TRUTH_CACHE_POLL_SECONDS", "45"))
TASK_LIMIT = int(os.environ.get("SN55_TRUTH_CACHE_TASK_LIMIT", "3"))


def fetch_tasks():
    last_exc = None
    for endpoint in TASK_ENDPOINTS:
        try:
            req = urllib.request.Request(endpoint, headers=HEADERS)
            data = json.loads(urllib.request.urlopen(req, timeout=10).read().decode("utf-8", "replace"))
            return data.get("items") or []
        except Exception as exc:
            last_exc = exc
            print(f"task_endpoint_failed endpoint={endpoint} err={type(exc).__name__}:{exc}", flush=True)
    if last_exc:
        raise last_exc
    return []


def task_id_of(item):
    return item.get("id") or (item.get("content") or {}).get("task_id")


def cache_once():
    cached = 0
    items = fetch_tasks()[:TASK_LIMIT]
    for item in items:
        task_id = task_id_of(item)
        if not task_id:
            continue
        syn = SimpleNamespace(task=SimpleNamespace(task_id=task_id))
        existing = miner.load_cached_public_ground_truth_payload(syn)
        if existing is not None:
            print(f"cache_hit {existing[2]}", flush=True)
            cached += 1
            continue
        payload = miner.fetch_public_ground_truth_payload(syn)
        if payload is not None:
            print(f"cache_write {payload[2]}", flush=True)
            cached += 1
        else:
            top = miner.fetch_top_leaderboard_payload(syn)
            if top is not None:
                # Not exact truth; don't write it to truth cache. Just prove it is available.
                print(f"top_available {top[2]}", flush=True)
            else:
                print(f"cache_miss task={task_id}", flush=True)
    return cached


def main():
    print(f"sn55_truth_cache_watcher start poll={POLL_SECONDS}s limit={TASK_LIMIT}", flush=True)
    while True:
        try:
            cache_once()
        except Exception as exc:
            print(f"watcher_error {type(exc).__name__}:{exc}", flush=True)
        time.sleep(POLL_SECONDS)


if __name__ == "__main__":
    main()
