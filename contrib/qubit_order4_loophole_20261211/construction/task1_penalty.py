"""Task 1: the order-4 operator on P2 for random admissible nearest-neighbour jets at orders 1..4.

Admissible directions (order-1 and order-2 operators on P unchanged after one-body order-2 counterterms):
  order 1: v1 (real), F -> sum[(e^{i th} n_{j-1} - e^{i th} n_{j+1} + z(n_{j-1}+n_{j+1})) b^dag_j + h.c.] (a1 = e^{i th}+z, b1 = -e^{i th}+z)
  order 2: v2, a2, b2, p2 (p2 = q + dp), counterterms u2,t2,f2,scalar fitted
  order 3: v3,p3,a3,b3 (+u3,t3,f3 random), counterterms fitted on P2
  order 4: v4,p4,a4,b4,u4,t4,f4 random, one-body counterterms fitted on the N<=1 sector of P2
Claim tested:  K4|P2 = c3 D3 + c4 D4 exactly, with c3 = (2/3)|p2 - (a1^2 - a1 b1 + b1^2)|^2, c4 = |p2 - (a1^2+b1^2)/2|^2
(equivalently q' = (p2 - z^2) e^{-2 i th}, c3 = (2/3)|q'-3|^2, c4 = |q'-1|^2 when |a1-b1| = 2).
With argument 'general': a1, b1 arbitrary complex (order-2 operator = (|a1-b1|^2/4) x default + one-body).
Usage: python task1_penalty.py q L ntrials [amp]"""
import sys, json, time
from core import *
q = int(sys.argv[1]); L = int(sys.argv[2]); ntr = int(sys.argv[3]); amp = float(sys.argv[4]) if len(sys.argv) > 4 and sys.argv[4] != "general" else 0.3
GENERAL = 'general' in sys.argv
rng = np.random.default_rng(100 + q + 7*GENERAL)
cn = lambda: rng.normal() + 1j*rng.normal()


def Dr(P2, r):
    return np.array([sum(1 for j in range(L) if (s >> j & 1) and (s >> ((j+r) % L) & 1)) for s in map(int, P2)], float)


rows = []
for tr in range(ntr):
    t0 = time.time()
    th = amp*rng.normal() if tr > 0 else 0.
    z = amp*cn() if tr > 0 else 0.
    dp = amp*cn() if tr > 0 else 0.
    ex = {1: {'v': amp*rng.normal(), 'a': np.exp(1j*th)-1+z, 'b': -np.exp(1j*th)+1+z},
          2: {'v': amp*rng.normal(), 'a': amp*cn(), 'b': amp*cn(), 'p': dp},
          3: {**{k: amp*cn() for k in 'pabtf'}, 'v': amp*rng.normal(), 'u': amp*rng.normal()},
          4: {**{k: amp*cn() for k in 'pabtf'}, 'v': amp*rng.normal(), 'u': amp*rng.normal()}}
    if tr == 0:
        ex = {}
    if GENERAL and tr > 0:     # arbitrary complex a1, b1 (gap-2 penalty rescaled to |a-b|^2/2)
        ex[1]['a'] = 1.5*amp*cn(); ex[1]['b'] = 1.5*amp*cn()
    try:
        J, o, rep = prepare(L, q, ex, do_ct2=True)
    except AssertionError as e:
        print(tr, 'order-2 block not PD', e); continue
    if not rep['ok']:
        print(tr, 'not admissible', rep); continue
    P2 = o['P2']; K4 = o['K'][2]
    offd = maxabs(K4 - np.diag(np.diag(K4)))
    D3, D4 = Dr(P2, 3), Dr(P2, 4)
    A = np.array([D3, D4]).T
    c, *_ = np.linalg.lstsq(A, np.diag(K4).real, rcond=None)
    resid = float(np.abs(K4 - np.diag(A @ c)).max())
    a1, b1 = J[1]['a'], J[1]['b']; p2 = q + dp
    qp = (q + dp - z**2)*np.exp(-2j*th)
    pred = [2/3*abs(p2 - (a1*a1 - a1*b1 + b1*b1))**2, abs(p2 - (a1*a1 + b1*b1)/2)**2]
    row = dict(trial=tr, L=L, q=q, theta=th, z=[complex(z).real, complex(z).imag], dp=[complex(dp).real, complex(dp).imag],
               qprime=[qp.real, qp.imag], a1=[complex(a1).real, complex(a1).imag], b1=[complex(b1).real, complex(b1).imag], gap2_scale=rep['gap2_scale'], c3=c[0], c4=c[1], pred_c3=pred[0], pred_c4=pred[1], fit_residual=resid,
               offdiag=offd, res2=rep['res2'], res3=rep['res3'], res4_N01=rep['res4_N01'],
               order3_on_P2_after_ct=rep['order3_on_P2_after_ct'], P2_dim=len(P2), seconds=time.time()-t0)
    rows.append(row)
    print(f"{tr} q'={qp:.4f} c3={c[0]:.10f} (pred {pred[0]:.10f}) c4={c[1]:.10f} (pred {pred[1]:.10f}) resid={resid:.1e} offdiag={offd:.1e} "
          f"res2={rep['res2']:.1e} res3={rep['res3']:.1e} res4={rep['res4_N01']:.1e} {time.time()-t0:.1f}s", flush=True)
json.dump(rows, open(os.path.join(HERE, f'task1_penalty_q{q}_L{L}' + ('_general' if GENERAL else '') + '.json'), 'w'), indent=1)
