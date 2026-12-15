import json,glob,os
ROOT=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','..','runs','typhon')
for pat in ['n2e6_L96','n2e6_L192','n2e4_L96','n2e4_L192','n3e10_L64','n3e10_L128']:
    f=glob.glob(os.path.join(ROOT,f'chiralc-{pat}-v2-*','results','*.jsonl'))[0]
    rs=[json.loads(l) for l in open(f)][1:]
    for r in rs:
        if r['lam']>=0.1:
            print(pat,r['lam'],r['chi'],f"E={r['E']:.5f} Smid={r['S_mid']:.3f} dc={r['dc']:+.2f} trunc={r['trunc_err']:.1e} legs={[round(x,3) for x in r['leg_density']]} sw={r['sweeps']}")
