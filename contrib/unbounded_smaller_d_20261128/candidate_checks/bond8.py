"""Literal eight-state, single-express candidate; no CFT claim.

All amplitudes below are coefficients of |output><input|; Hermitian
conjugates are added.  The two ports are deliberately asymmetric.
"""
import numpy as np

LET = ("L0", "L1", "R0", "R1", "W", "A", "B", "XA")
IDX = {x: i for i, x in enumerate(LET)}
HEADS = ("W", "A", "B", "XA")
CHARGE = dict(L0=0, L1=2, R0=0, R1=2, W=0, A=-1, B=1, XA=-1)
d = len(LET)


def rules(p):
    """Return (output_pair, input_pair, amplitude, family) entries."""
    out = []
    for a in (0, 1):
        for s in HEADS:
            z = (-1)**a if s in ("A", "XA") else 1
            phase = np.exp(1j*p.get("phiA", 0.0)) if s == "XA" else 1
            out.append(((f"L{a}", s), (s, f"R{a}"), -z*phase, "walk"))
    for y in ("R0", "R1") + HEADS:
        out.append(((y, "XA"), (y, "A"), -p.get("sw", 1.0), "left_switch"))
    for y in ("L0", "L1") + HEADS:
        out.append((("XA", y), ("A", y),
                    -p.get("td", 0.0)*np.exp(1j*p.get("psiA", np.pi)),
                    "right_switch"))
    out.extend([
        (("XA", "B"), ("W", "W"),
         p.get("lam", 0.0)*np.exp(-1j*np.pi/4), "port"),
        (("B", "A"), ("W", "W"),
         p.get("lam", 0.0)*p.get("rho", 1.0)*np.exp(1j*np.pi/4), "port"),
        (("B", "R0"), ("A", "R1"), p.get("g", 0.0), "conversion"),
    ])
    return out


def onsite(p):
    o = np.zeros(d)
    for s in HEADS:
        o[IDX[s]] = p.get("nu", 0.0)
    for s in ("A", "B", "XA"):
        o[IDX[s]] += p.get("Delta" + s, p["Delta"])
    o[IDX["XA"]] += p.get("D", 0.0)
    for s in LET:
        o[IDX[s]] += p.get("f", 0.0)*CHARGE[s]/2
    return o


def bond(p):
    w = np.zeros((d*d, d*d), complex)
    for out, inp, amp, _ in rules(p):
        w[IDX[out[0]]*d+IDX[out[1]], IDX[inp[0]]*d+IDX[inp[1]]] += amp
    w += w.conj().T
    bad = np.zeros((d*d, d*d))
    for a in (0, 1):
        for b in (0, 1):
            i = IDX[f"L{a}"]*d+IDX[f"R{b}"]
            bad[i, i] = 1
    return w, onsite(p), bad


def full_bond(p):
    w, o, bad = bond(p)
    return w + 0.5*(np.kron(np.diag(o), np.eye(d))
                    + np.kron(np.eye(d), np.diag(o))) + p.get("K", 0.0)*bad


def local_checks(p):
    """Exhaust all four-site contexts for bad-pair number preservation."""
    w, _, _ = bond(p)
    q = np.array([CHARGE[s] for s in LET])
    q2 = (q[:, None]+q[None, :]).reshape(-1)
    head = np.array([s in HEADS for s in LET], int)
    head2 = (head[:, None]+head[None, :]).reshape(-1)
    def forbidden(a, b):
        return int(LET[a][0] == "L" and LET[b][0] == "R")
    defects = []
    for r, c in zip(*np.nonzero(w)):
        a, b, x, y = r//d, r%d, c//d, c%d
        for l in range(d):
            for rr in range(d):
                before = forbidden(l, x)+forbidden(x, y)+forbidden(y, rr)
                after = forbidden(l, a)+forbidden(a, b)+forbidden(b, rr)
                if before != after:
                    defects.append((LET[l], LET[x], LET[y], LET[rr], LET[a], LET[b]))
    return dict(d=d, hermiticity_max=float(abs(w-w.conj().T).max()),
                charge_commutator_max=float(abs(w*(q2[:, None]-q2[None, :])).max()),
                head_commutator_max=float(abs(w*(head2[:, None]-head2[None, :])).max()),
                forbidden_count_violations=len(defects),
                literal_hermitian_transitions=int(np.count_nonzero(np.triu(w, 1))),
                directed_offdiagonal_matrix_units=int(np.count_nonzero(w)),
                violation_examples=defects[:3])
