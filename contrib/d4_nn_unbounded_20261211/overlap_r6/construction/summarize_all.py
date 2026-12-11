"""summarize_all.py — totals per (class, label length) over all data_search*.json files."""
import json, glob, collections
tags = collections.defaultdict(list)
for f in glob.glob('data_search*.json'):
    d = json.load(open(f))
    wl = '4' if f.startswith('data_search4') else ('3' if f.startswith('data_search_') else '')
    tags[(f.split('_')[0], d['tag'], wl)].append(d)
for (pre, t, wl), ds in sorted(tags.items()):
    H = collections.Counter()
    for d in ds:
        for k, v in d['hist'].items(): H[int(k)] += v
    print(f"{pre:14s} {t:8s} chunks {len(ds)}/{ds[0]['nchunks']}  structures {sum(H.values()):9d}  "
          f"best|S| hist { {k: H[k] for k in sorted(H) if k > 0} }  pair-level hits {sum(len(d['hits']) for d in ds)}")
