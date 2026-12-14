"""Adversary: independent dump of every chi ladder from raw JSON (does not import analyze_c.py)."""
import json, glob, math, sys, os
root = sys.argv[1] if len(sys.argv) > 1 else '../../../runs/typhon'
files = sorted(glob.glob(os.path.join(root, 'm4labels-*', 'results', '*_L*.json')))
for f in files:
    if 'smoke' in f or 'resumetest' in f: continue
    d = json.load(open(f)); inf = d['info']
    print('#', f.split('typhon/')[-1], ' J', inf['J'], 'c3', inf['c3'], 'L', inf['L'], 'max_sweeps', inf.get('max_sweeps'), 'mixer_off', inf.get('mixer_off_after'))
    for z, sec in d['sectors'].items():
        print('  Z', z, ' start', sec.get('start'))
        prev = None
        for st in sec['stages']:
            S = st['S']; m = len(S)//2
            sm = (S[m-1]+2*S[m]+S[m+1])/4
            dS = max(abs(a-b) for a, b in zip(S, prev['S'])) if prev else float('nan')
            print('   chi %5d maxchi %5d sw %2d E %.10f dElast %+.1e terr %.1e Smid %.4f Ssm %.4f maxS %.4f dSmax %.3g Rtot %s sec %.0f' % (
                st['chi'], st['maxchi'], st['sweeps'], st['E'], st['dE_last_sweep'], st['terr'], st['Smid'], sm, max(S), dS,
                [round(r, 3) for r in st['Rtot']], st['sec']))
            assert abs(S[m]-st['Smid']) < 1e-12, 'Smid not at index L/2'
            prev = st
