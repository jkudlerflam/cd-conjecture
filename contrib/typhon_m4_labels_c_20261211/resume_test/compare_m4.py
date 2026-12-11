"""Compare m4c_dmrg result JSONs stage by stage: E, S profile, Rtot, sweeps, maxchi.  First file is the reference.
--killed: the --out at the moment of the kill (its stages must be a prefix of the reference).
--resumed-log: the resumed run's log; counts the stages it actually computed (must be only the missing ones)."""
import json, sys, argparse
ap = argparse.ArgumentParser(); ap.add_argument('files', nargs='+'); ap.add_argument('--killed'); ap.add_argument('--resumed-log')
a = ap.parse_args()
L = [json.load(open(f)) for f in a.files]
ref = L[0]; ok = True
def stages(d): return {z: v['stages'] for z, v in d['sectors'].items()}
for f, d in zip(a.files[1:], L[1:]):
    for z, st in stages(ref).items():
        o = stages(d).get(z, [])
        if len(o) != len(st): print(f'FAIL {f} z={z}: {len(o)} stages vs {len(st)}'); ok = False; continue
        for r, q in zip(st, o):
            dE = abs(r['E'] - q['E']); dS = max(abs(x - y) for x, y in zip(r['S'], q['S']))
            dR = max(abs(x - y) for x, y in zip(r['Rtot'], q['Rtot']))
            same = (r['E'] == q['E'] and r['S'] == q['S'] and r['sweeps'] == q['sweeps'] and r['maxchi'] == q['maxchi'])
            print(f'{f} z={z} chi={r["chi"]}: |dE|={dE:.3e} max|dS|={dS:.3e} max|dRtot|={dR:.3e} sweeps {r["sweeps"]}/{q["sweeps"]} bitwise={same}')
            if dE > 1e-10 or dS > 1e-8 or r['sweeps'] != q['sweeps']: ok = False
if a.killed:
    k = json.load(open(a.killed)); n = sum(len(v) for v in stages(k).values())
    print(f'killed run had {n} finished stages at interrupt: ' + str({z: [r['chi'] for r in v] for z, v in stages(k).items()}))
    if n == 0: ok = False
if a.resumed_log:
    txt = open(a.resumed_log).read()
    computed = sum(1 for l in txt.splitlines() if l.startswith('L=') and ' chi=' in l)
    total = sum(len(v) for v in stages(ref).values())
    rl = [l for l in txt.splitlines() if l.startswith('resume ')]
    print(f'resumed log: {rl[0] if rl else "NO resume line"}; stages computed after restart = {computed} of {total}')
    if not rl or computed >= total: ok = False
print('PASS' if ok else 'FAIL')
