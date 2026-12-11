"""Adversary: independent re-check of the finite conditions PHASE, LOCAL, C of gapper/README.md (Theorem G).
Own code, does not import gapper/. Strings are python str of '0'/'1'.
usage: python3 gapper_finite.py d7 7     (name, r_p)
"""
import sys, itertools, json

WORDS = {
    'd3': (['0001', '1001', '1101'], 2),
    'd4': ([a + b + '001' for a in '01' for b in '01'], 2),
    'd7': ([''.join(x) + '001' for x in itertools.product('01', repeat=3) if ''.join(x) != '001'], 3),
    'd8': ([''.join(x) + '0001' for x in itertools.product('01', repeat=3)], 3),
    'd5': (['00001', '00101', '01101', '10001', '11001'], 3),
    'd6': (['00001', '00101', '01101', '10001', '11001', '11101'], 3),
}


def setup(name):
    W, nd = WORDS[name]
    l = len(W[0]); rd = l + nd
    G = {}
    for a, wa in enumerate(W):
        for b, wb in enumerate(W):
            G[wa + wb[:nd]] = (a, b)
    assert len(G) == len(W) ** 2
    return W, nd, l, rd, G


def factors(W, l, r):
    """r-bit factors of legal (bi-infinite periodic-free) strings with phase = offset of start inside its word."""
    k = r // l + 2
    ph = {}
    for seq in itertools.product(range(len(W)), repeat=k):
        s = ''.join(W[x] for x in seq)
        for p in range(l):
            ph.setdefault(s[p:p + r], set()).add(p)
    return ph


def main(name, rp):
    W, nd, l, rd, G = setup(name)
    Fph = factors(W, l, rp)
    F = set(Fph)
    out = dict(name=name, rp=rp, l=l, rd=rd, nF=len(F))
    # PHASE
    multi = [f for f, s in Fph.items() if len(s) > 1]
    bad_step = 0
    for t in range(2 ** (rp + 1)):
        s = format(t, '0%db' % (rp + 1))
        u, v = s[:rp], s[1:]
        if u in F and v in F:
            pu, = Fph[u] if len(Fph[u]) == 1 else (None,)
            pv, = Fph[v] if len(Fph[v]) == 1 else (None,)
            if pu is None or pv is None or (pu + 1) % l != pv:
                bad_step += 1
    out['PHASE'] = (len(multi) == 0 and bad_step == 0 and rp >= l)
    out['phase_multi'] = len(multi); out['phase_badstep'] = bad_step
    # LOCAL: all M-strings whose rp-windows are all in F (built by extension), gate at offset rp-1
    M = rd + 2 * (rp - 1)
    cur = list(F)
    for _ in range(M - rp):
        nxt = []
        for s in cur:
            for c in '01':
                t = s + c
                if t[-rp:] in F:
                    nxt.append(t)
        cur = nxt
    nloc = len(cur); local_fail = 0; unaligned = 0; fired = 0
    g0 = rp - 1
    for s in cur:
        gw = s[g0:g0 + rd]
        if gw not in G:
            continue
        fired += 1
        if Fph[s[g0:g0 + rp]] != {0}:
            unaligned += 1
        for y in G:
            t = s[:g0] + y + s[g0 + rd:]
            if any(t[j:j + rp] not in F for j in range(M - rp + 1)):
                local_fail += 1
                break
    out.update(LOCAL=(local_fail == 0 and unaligned == 0), M=M, n_allgood_M=nloc, fired=fired,
               unaligned=unaligned, local_fail=local_fail)
    # C: max #firing gate windows meeting a fixed bad rp-window. Brute force over the bad window content and
    # DP on each side (left part and right part interact only through gates straddling; so do full DP).
    # String positions: gates start at g in [-(rd-1), rp-1]; total span [-(rd-1), rp-1+rd-1].
    Gset = set(G)
    best = 0; arg = None
    span = rp + 2 * (rd - 1)
    off = rd - 1  # index of bad window start
    # DP over bits left to right, state = last (rd-1) bits string, value = max gates completed, with argmax string.
    for wbad in (format(x, '0%db' % rp) for x in range(2 ** rp)):
        if wbad in F:
            continue
        # states: dict last<=rd-1 bits -> (count, string)
        dp = {'': (0, '')}
        for pos in range(span):
            nd_ = {}
            choices = wbad[pos - off] if off <= pos < off + rp else '01'
            for st, (cnt, full) in dp.items():
                for c in choices:
                    s2 = st + c
                    add = 0
                    if len(s2) == rd:
                        add = 1 if s2 in Gset else 0
                    s3 = s2[-(rd - 1):]
                    v = (cnt + add, full + c)
                    if s3 not in nd_ or nd_[s3][0] < v[0]:
                        nd_[s3] = v
            dp = nd_
        for st, (cnt, full) in dp.items():
            if cnt > best:
                best, arg = cnt, full
    out['C'] = best; out['C_witness'] = arg
    print(json.dumps(out)); sys.stdout.flush()
    return out


if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]))
