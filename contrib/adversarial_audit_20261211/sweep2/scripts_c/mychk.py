"""Independent checker (no code shared with codes/frame.py).
Legal strings: period l; residues not in F1 mod l carry constants cst[q]; slot k carries symbol a_k in A on
positions F1 + k*l (F1 = list of absolute positions, distinct residues mod l; F1 may span >= l = 'interleaved').
Window [s,e).  Gate = minimal gate T(A): set of restrictions of aligned legal strings.  Fields F1, F1+l.
Conditions per PROOF.md section 1 (CONS, EXCL, FIELD, SPACING)."""
import itertools

def gate_set(l, F1, cst, A, s, e, gate_extra=()):
    r = e - s; m = len(F1)
    slots = sorted({(p - f) // l for p in range(s, e) for f in F1 if (p - f) % l == 0})
    base = 0
    for p in range(s, e):
        q = p % l
        if q in cst: base |= cst[q] << (e - 1 - p)
    T = set()
    for combo in itertools.product(A, repeat=len(slots)):
        w = base
        for k, a in zip(slots, combo):
            for j, f in enumerate(F1):
                p = f + k * l
                if s <= p < e and (a >> (m - 1 - j)) & 1: w |= 1 << (e - 1 - p)
        T.add(w)
    return T | set(gate_extra)

def conditions(l, F1, r, s, T, spacing=True, want=('CONS','EXCL','FIELD','SPACING')):
    """window offsets relative to s; positions in window k = p - s."""
    fl = [frozenset(f - s for f in F1), frozenset(f + l - s for f in F1)]
    fmask = sum(1 << (r - 1 - k) for f in fl for k in f)
    res = {'CONS': True, 'EXCL': True, 'FIELD': True, 'SPACING': True}
    full = (1 << r) - 1
    for dl in range(1, r):
        n = r - dl
        # pairs: window0 content t, window dl content u, overlap t[dl:] == u[:n]
        byhead = {}
        for u in T: byhead.setdefault(u >> dl, []).append(u)
        pair = any((t & ((1 << n) - 1)) in byhead for t in T)
        if pair:
            if dl < l: res['EXCL'] = False
            fd = [frozenset(k + dl for k in f) for f in fl]
            if any(a & b and a != b for a in fl for b in fd): res['FIELD'] = False
            if l < dl < 2 * l: res['SPACING'] = False
    if 2 * l > r: res['SPACING'] = False
    if 'CONS' in want:
        # for each delta (both signs), t in T, ext o: gate at delta must not depend on fields of window 0
        for dl in [x for x in range(-(r - 1), r) if x]:
            nf = abs(dl)
            grp = {}
            for t in T:
                key0 = t & ~fmask & full
                for o in range(1 << nf):
                    if dl > 0: w = ((t << nf) & full) | o
                    else: w = (t >> nf) | (o << (r - nf))
                    g = w in T
                    k = (key0, o)
                    if grp.setdefault(k, g) != g: res['CONS'] = False; break
                if not res['CONS']: break
            if not res['CONS']: break
    res['ok'] = res['CONS'] and res['EXCL'] and res['FIELD'] and (res['SPACING'] or not spacing)
    return res
