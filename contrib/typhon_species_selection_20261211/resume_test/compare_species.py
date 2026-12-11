"""Compare energies_*.jsonl between a reference dir and a resumed dir: same contents, no duplicates, identical E/resid.
--at-interrupt DIR: files as they were at the interrupt.  --resumed-log: stdout of the resumed run.sh."""
import json, sys, os, glob, argparse
ap = argparse.ArgumentParser(); ap.add_argument('ref'); ap.add_argument('test'); ap.add_argument('--resumed-log')
ap.add_argument('--at-interrupt'); a = ap.parse_args(); ok = True
def load(fn):
    rs = [json.loads(l) for l in open(fn)]
    return rs
pre = 0
for fr in sorted(glob.glob(os.path.join(a.ref, 'energies_*.jsonl'))):
    b = os.path.basename(fr); ft = os.path.join(a.test, b)
    R = {tuple(r['content']): r for r in load(fr)}; Tl = load(ft); T = {tuple(r['content']): r for r in Tl}
    dup = len(Tl) - len(T)
    maxdE = max(abs(R[c]['E'] - T[c]['E']) for c in R if c in T)
    bit = all(R[c]['E'] == T[c]['E'] and R[c]['resid'] == T[c]['resid'] and R[c]['matvecs'] == T[c]['matvecs'] for c in R if c in T)
    p = 0
    if a.at_interrupt and os.path.exists(os.path.join(a.at_interrupt, b)):
        p = sum(1 for l in open(os.path.join(a.at_interrupt, b)) if l.strip())
    pre += p
    print(f'{b}: ref {len(R)} contents, test {len(T)} (+{dup} duplicate lines), finished before interrupt {p}, max|dE|={maxdE:.2e}, bitwise E/resid/matvecs={bit}')
    if set(R) != set(T) or dup or not bit: ok = False
for fr in ['pr8_summary.jsonl']:
    A = [json.loads(l) for l in open(os.path.join(a.ref, fr))]; B = [json.loads(l) for l in open(os.path.join(a.test, fr))]
    strip = lambda s: {k: v for k, v in s.items() if k != 'cpu_sec'}
    same = [strip(x) for x in A] == [strip(x) for x in B]
    print(f'pr8_summary identical (excluding cpu_sec): {same}; ' + '; '.join(f"n={s['n']} N={s['N']} Dc_lin={s['Dc_lin']} Dc_one={s['Dc_one']}" for s in B))
    ok &= same
if a.resumed_log:
    lines = [json.loads(l) for l in open(a.resumed_log) if l.startswith('{')]
    computed = sum(1 for r in lines if 'content' in r)
    starts = [(r['n'], r['N'], r['contents'], r['done']) for r in lines if r.get('event') == 'start']
    total = sum(len(load(f)) for f in glob.glob(os.path.join(a.ref, 'energies_*.jsonl')))
    print(f'resumed run: start events (n, N, contents, already done) = {starts}; contents computed after restart = {computed}; total = {total}; finished before interrupt = {pre}')
    if computed != total - pre: ok = False
print('PASS' if ok else 'FAIL')
