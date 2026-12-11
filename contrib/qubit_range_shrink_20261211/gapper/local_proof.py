"""Finite checks for Theorem G (gapper/README.md).  Usage: python3 local_proof.py NAME rp
Checks, for the design NAME with penalty windows of length rp (F = set of rp-bit legal factors, any phase):
 (A) PHASE: every f in F occurs in legal strings at exactly one phase mod l, and for every (rp+1)-string whose two
     rp-windows are both in F the second phase is the first + 1 (mod l).
 (B) LOCAL: for every string of length M = rd + 2(rp-1) all of whose rp-windows are in F, and whose central gate
     window [rp-1, rp-1+rd) is in G, every rewrite (a,b)->(a',b') of the gate keeps all rp-windows in F.
     (=> [D_i, F_i] = 0 where F_i = [all penalty windows meeting gate window i are good].)
     Also checks: gate fires there only at the aligned phase.
 (C) C1 = max number of firing gates whose window meets one fixed rp-window (any string), by DP over bit strings;
     C1b = same but with the fixed rp-window required to be NOT in F.
Independent of the gate-building code in ../lowerbound.
"""
import itertools, sys, json
from designs import DESIGNS


def legal_strings(W, nwords):
    for seq in itertools.product(range(len(W)), repeat=nwords):
        yield seq, ''.join(W[a] for a in seq)


def factors_with_phase(W, r):
    l = len(W[0]); nw = (r + l - 1) // l + 1
    ph = {}
    for _, s in legal_strings(W, nw):
        for p in range(l):
            ph.setdefault(s[p:p + r], set()).add(p)
    return ph


def gate_set(Dz):
    W, l, nd, rd = Dz['W'], Dz['l'], Dz['nd'], Dz['rd']
    G = {}
    for a, b in itertools.product(range(len(W)), repeat=2):
        y = W[a] + W[b][:nd]
        assert len(y) == rd
        G[y] = (a, b)
    return G


def rewrites(Dz, y):
    W, nd = Dz['W'], Dz['nd']
    return [W[a2] + W[b2][:nd] for a2 in range(len(W)) for b2 in range(len(W))]


def main(name, rp):
    Dz = DESIGNS[name]; W, l, rd = Dz['W'], Dz['l'], Dz['rd']
    ph = factors_with_phase(W, rp)
    F = set(ph)
    G = gate_set(Dz)
    out = dict(design=name, rp=rp, rd=rd, nF=len(F))
    # (A)
    uniq = all(len(v) == 1 for v in ph.values())
    cons = True
    for f in F:
        for c in '01':
            g = f[1:] + c
            if g in F and len(ph[f]) == 1 and len(ph[g]) == 1:
                if (min(ph[f]) + 1) % l != min(ph[g]):
                    cons = False
    out['PHASE_unique'] = uniq; out['PHASE_consistent'] = cons
    # (B) DFS over strings of length M with all rp-windows in F
    M = rd + 2 * (rp - 1)
    c0 = rp - 1
    nstr = 0; nfire = 0; bad = 0; misaligned = 0
    stack = [f for f in F]
    while stack:
        s = stack.pop()
        if len(s) == M:
            nstr += 1
            y = s[c0:c0 + rd]
            if y in G:
                nfire += 1
                # phase of first window: position 0 of s has phase p => gate at c0 aligned iff (p + c0) % l == 0
                p = min(ph[s[:rp]])
                if (p + c0) % l != 0:
                    misaligned += 1
                for y2 in rewrites(Dz, y):
                    t = s[:c0] + y2 + s[c0 + rd:]
                    if any(t[j:j + rp] not in F for j in range(M - rp + 1)):
                        bad += 1
            continue
        for c in '01':
            t = s + c
            if t[-rp:] in F:
                stack.append(t)
    out.update(LOCAL_strings=nstr, LOCAL_firing=nfire, LOCAL_violations=bad, LOCAL_misaligned=misaligned)
    # (C) DP: strings of length rd-1 + (rd+rp-1) ... positions i = 0..rd+rp-2 are gate starts; central window at
    # [rd-1, rd-1+rp).  Brute DP over bits with state = last rd-1 bits (and flag for central window badness).
    T = 2 * rd + rp - 2
    cw = (rd - 1, rd - 1 + rp)
    best = {}
    # we need the central window content to decide badness: track it explicitly only via a second pass:
    # simple approach: enumerate central window content x (2^rp), and run DP on left and right parts.
    C1 = 0; C1b = 0
    Gs = set(G)
    for xi in range(2 ** rp):
        x = format(xi, '0%db' % rp)
        # left part: rd-1 bits before; right part: rd-1 bits after. Gates overlapping central window lie in
        # s = left + x + right with starts 0..rd+rp-2.  Enumerate left (2^(rd-1)) and right separately is too
        # costly jointly; gates starting at i < rd-1 need left bits and part of x and maybe right bits if
        # rp < rd... handle generally by DP over the full string with x fixed.
        dp = {'': 0}
        for pos in range(T):
            nd_ = {}
            for st, v in dp.items():
                opts = [x[pos - cw[0]]] if cw[0] <= pos < cw[1] else '01'
                for c in opts:
                    s2 = st + c
                    v2 = v
                    if len(s2) == rd:
                        v2 += s2 in Gs
                        s2 = s2[1:]
                    if nd_.get(s2, -1) < v2:
                        nd_[s2] = v2
            dp = nd_
        m = max(dp.values())
        C1 = max(C1, m)
        if x not in F:
            C1b = max(C1b, m)
    out['C1'] = C1; out['C1_badwindow'] = C1b
    out['ok'] = uniq and cons and bad == 0 and misaligned == 0
    print(json.dumps(out), flush=True)
    return out


if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]))
