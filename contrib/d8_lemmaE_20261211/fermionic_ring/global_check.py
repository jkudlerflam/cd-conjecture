"""Global illustration (whole partition function, not one family): a ring with code cells {0,1}
and a defect state D that absorbs one payload fermion (charge 2 => u = i^2 = -1, non-semionic).
  H = code XXZ+NNN (only on all-code supports) + Delta n_D + eps (|D><1| + h.c.) + g (D hops onto 0).
Checks: (a) code parity P_code is NOT conserved; P_code * prod(-1)^{n_D} is;
        (b) Tr e^{-beta H} = sum_s Tr[ Pi_s e^{-beta H^F_s} ] with H^F_s written with local JW fermions
            (payload a, defect b), twist s on the cut, s = P_code*(-1)^{N_D} (the global label of
            Theorem R1 when every odd defect carries one string);
        (c) the 'code-parity twist' alternative (twist read off from P_code) is wrong.
Writes global_check.json."""
import json
import numpy as np
from scipy.linalg import expm

E = lambda i, j: np.eye(3)[:, [i]] @ np.eye(3)[[j], :]        # |i><j|, states 0,1,D=2


class R3:
    def __init__(self, L):
        self.L = L; self.D = 3 ** L

    def site(self, o, j):
        out = np.eye(1)
        for i in range(self.L):
            out = np.kron(out, o if i == j else np.eye(3))
        return out

    def prod_diag(self, d, sites):
        out = np.ones(self.D)
        for j in sites:
            out = out * np.diag(self.site(np.diag(d), j))
        return np.diag(out)


def build(L, s=None, t=1.0, V=0.7, mu=0.3, t2=0.4, Delta=1.3, eps=0.45, g=0.35, mode='spin'):
    R = R3(L); H = np.zeros((R.D, R.D))
    if mode == 'spin':
        sp = lambda j: R.site(E(1, 0), j); sm = lambda j: R.site(E(0, 1), j)
        zc = lambda j: R.site(np.diag([1., -1., 0.]), j)           # Z on the code, 0 on D (Z_X projector)
        bd = lambda j: R.site(E(2, 0), j); bm = lambda j: R.site(E(0, 2), j)
    else:
        par = [1., -1., -1.]                                         # 1 and D both fermion-odd
        strn = lambda j: R.prod_diag(par, range(j))
        sm = lambda j: strn(j) @ R.site(E(0, 1), j); sp = lambda j: sm(j).T
        bm = lambda j: strn(j) @ R.site(E(0, 2), j); bd = lambda j: bm(j).T
        zc = lambda j: R.site(np.diag([1., -1., 0.]), j)
    n1 = lambda j: R.site(E(1, 1), j); nD = lambda j: R.site(E(2, 2), j)
    for i in range(L):
        j = (i + 1) % L; k = (i + 2) % L
        tw = (-s if j < i else 1.) if mode == 'fermion' else 1.
        tw2 = (-s if k < i else 1.) if mode == 'fermion' else 1.
        mid = zc(j) if mode == 'spin' else zc(j) @ R.prod_diag([1., -1., -1.], [j])  # code projector on middle
        H += -t * tw * (sp(i) @ sm(j) + sp(j) @ sm(i)) + V * n1(i) @ n1(j)
        H += -t2 * tw2 * (sp(i) @ mid @ sm(k) + sp(k) @ mid @ sm(i))
        H += mu * n1(i) + Delta * nD(i)
        # creation/annihilation of the defect from a payload fermion (on-site, even in the fermion picture)
        H += eps * (R.site(E(2, 1), i) + R.site(E(1, 2), i))
        # defect hop D0 <-> 0D across bond (i, j)
        H += -g * tw * (bd(j) @ bm(i) + bd(i) @ bm(j))
    return R, H


def main():
    beta = 2.0; out = []
    for L in (4, 5, 6):
        R, Hs = build(L, mode='spin')
        Pc = R.prod_diag([1., -1., 1.], range(L)); Pt = R.prod_diag([1., -1., -1.], range(L))
        comm_c = np.abs(Hs @ Pc - Pc @ Hs).max(); comm_t = np.abs(Hs @ Pt - Pt @ Hs).max()
        Zspin = np.trace(expm(-beta * Hs))
        Zf = 0.; Znaive = 0.
        for s in (1, -1):
            _, Hf = build(L, s=s, mode='fermion')
            Zf += np.trace((np.eye(R.D) + s * Pt) / 2 @ expm(-beta * Hf))
            Znaive += np.trace((np.eye(R.D) + s * Pc) / 2 @ expm(-beta * Hf))
        rec = dict(L=L, beta=beta, comm_Pcode=comm_c, comm_Ptotal=comm_t, Z_spin=Zspin, Z_fermion=Zf,
                   rel_err=abs(Zf - Zspin) / Zspin, Z_codeparity_twist=Znaive,
                   rel_err_codeparity_twist=abs(Znaive - Zspin) / Zspin)
        out.append(rec)
        print({k: (f'{v:.3e}' if isinstance(v, float) else v) for k, v in rec.items()})
    json.dump(out, open('global_check.json', 'w'), indent=1, default=float)


if __name__ == '__main__':
    main()
