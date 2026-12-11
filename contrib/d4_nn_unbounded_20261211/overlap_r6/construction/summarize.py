"""Summarise data_search_*.json per class: histogram of max |S| (values <= 0: pretest failure, fewer than 4
candidate labels), number of canonical structures, hits (pair-level |S| >= 4) and their triple-level verdicts."""
import json, glob, collections, sys
from verify_hits import verify, word
tags = collections.defaultdict(list)
for f in glob.glob('data_search_*.json'):
    d = json.load(open(f)); tags[d['tag']].append(d)
for t, ds in sorted(tags.items()):
    H = collections.Counter()
    for d in ds:
        for k, v in d['hist'].items(): H[int(k)] += v
    hits = [h for d in ds for h in d['hits']]
    ok3 = sum(1 for h in hits if not verify(h['rep'], [x for x in h['S'] if x]))
    print(f"{t}: chunks {len(ds)}/{ds[0]['nchunks']}, structures {sum(H.values())}, "
          f"max|S| hist { {k: H[k] for k in sorted(H) if k > 0} }, pretest-fail {sum(H[k] for k in H if k <= 0)}, "
          f"pair-level hits {len(hits)}, surviving triple test {ok3}")
