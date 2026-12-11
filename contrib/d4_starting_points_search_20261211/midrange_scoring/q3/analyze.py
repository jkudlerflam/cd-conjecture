import json, glob, sys, numpy as np
D = {}
for f in glob.glob('data/ed_L*_N*.json'):
    r = json.load(open(f)); D[(r['L'], r['N'])] = r
def tup(k): return tuple(int(x) for x in (k.split(',') if ',' in k else k))
for J in ['0.25', '0.5', '1.0']:
    print(f'\n=== J = {J}')
    for (L, N) in sorted(D):
        if 6 * N != L: continue
        E = D[(L, N)]['E'][J]; order = sorted(E, key=lambda k: E[k][0])
        b = N // 3; r = N - 3 * b; bal = ''.join(map(str, sorted([b + (1 if i < r else 0) for i in range(3)], reverse=True)))
        two = min([k for k in E if tup(k)[2] == 0 and tup(k)[1] > 0], key=lambda k: E[k][0])
        print(f'L={L} N={N}: ' + '  '.join(f'{k}:{E[k][0] - E[bal][0]:+.4f}' for k in order[:7]),
              f'| best two-res {two} {E[two][0]-E[bal][0]:+.4f} | E_bal {E[bal][0]:.5f} gap_k0(bal) {E[bal][1]-E[bal][0]:.4f} gap_k0(win) {E[order[0]][1]-E[order[0]][0]:.4f}')
        # compressibility
        if (L, N - 1) in D and (L, N + 1) in D:
            em = min(v[0] for v in D[(L, N - 1)]['E'][J].values()); ep = min(v[0] for v in D[(L, N + 1)]['E'][J].values())
            e0 = E[order[0]][0]
            print(f'    E(N-1),E(N),E(N+1) best: {em:.5f} {e0:.5f} {ep:.5f}  mu+={ep-e0:.4f} mu-={e0-em:.4f} charge gap*L={(ep+em-2*e0)*L:.3f}')
        st = D[(L, N)].get('stiff', {}).get(J, {})
        for k, s in st.items():
            print(f'    stiff {k}: L*C_charge(per species avg)={L*s["charge"]:.4f} L*label_eigs={np.round(np.array(s["label_eigs"])*L,4).tolist()} L*Ceigs={np.round(np.array(s["eigs"])*L,4).tolist()}')
