import json,numpy as np
D='/home/user/cd-conjecture/contrib/c_numerics_20261211/qubit/wall_out/'
for f in ['logical_p4_m12_chi256_lam0_PS34.json','logical_p4_m24_chi256_lam0_PS34.json','logical_p4_m48_chi128_lam0_PS34.json','logical_p3_m128_chi128_lam0_PS34.json']:
    d=json.load(open(D+f)); S=np.array(d['S']); m=d['m']; x=np.arange(1,m)
    out=[]
    for Le in (m,m+1):
        X=np.log(2*Le/np.pi*np.sin(np.pi*x/Le))
        q=d['q']
        # model: c/6 X + a + b cos(2pi x/q)*... general: per-residue offsets times 1/chord-ish ; use residue-dependent constants
        for frac in (0.1,0.2,0.3):
            sel=(x>=frac*m)&(x<=(1-frac)*m)
            A=[X[sel]]+[ (x[sel]%q==r).astype(float) for r in range(q)]
            # oscillation decaying as 1/chord^K: add residue terms divided by sqrt(chord)
            A2=A+[((x[sel]%q==r)/np.exp(X[sel])**0.5) for r in range(1,q)]
            for AA,name in ((A,'const'),(A2,'decay')):
                co=np.linalg.lstsq(np.array(AA).T,S[sel],rcond=None)[0]; out.append((Le-m,frac,name,round(6*co[0],3)))
    print(f, m, out)
    # pair estimate: S_mid averaged over q cuts
