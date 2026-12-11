"""Smoke ED: sector-resolved open-chain ED of the K3 model (ed_k3.py) at J = J2, c3 in {0, +2/3, -2/3}.
usage: python smoke_ed.py --L 48 --J 0.1 --out ../results/smoke_ed_L48.json  (N = L/8)"""
import argparse, json, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ed_k3
ap = argparse.ArgumentParser(); ap.add_argument('--L', type=int); ap.add_argument('--J', type=float)
ap.add_argument('--out'); a = ap.parse_args()
L, N, J = a.L, a.L // 8, a.J
res = dict(L=L, N=N, J=J, J2=J, sectors={}, comp={})
t0 = time.time()
if L == 32:   # repo value: NOTES.md validation table, composition 1111, J = J2 = 0.1, no K3
    H0, HK, cf = ed_k3.build(L, N, J, comp=(1, 1, 1, 1))
    w, _ = ed_k3.lowest(H0); res['comp']['1111_c3=0'] = dict(dim=len(cf), E=[float(x) for x in w])
    print('comp 1111 c3=0', len(cf), w, flush=True)
for z in (0, 2, 4):
    t1 = time.time(); H0, HK, cf = ed_k3.build(L, N, J, z=z); tb = time.time() - t1
    row = dict(dim=len(cf), nnzK=int(HK.nnz), build_sec=round(tb, 1))
    for lab, c3 in (('0', 0.0), ('+2/3', 2 / 3), ('-2/3', -2 / 3)):
        w, v = ed_k3.lowest(H0 + c3 * HK)
        row['c3=' + lab] = dict(E=[float(x) for x in w], comp=ed_k3.comp_weights(cf, v[:, 0]))
        print(f'z={z} dim={len(cf)} c3={lab}: E={w} comp={row["c3=" + lab]["comp"]} ({time.time() - t0:.0f}s)', flush=True)
    res['sectors'][str(z)] = row
    json.dump(res, open(a.out, 'w'), indent=1)
res['sec'] = round(time.time() - t0, 1); json.dump(res, open(a.out, 'w'), indent=1)
