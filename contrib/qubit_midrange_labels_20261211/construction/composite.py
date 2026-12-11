"""(a) COMPOSITE constructions: seed jets of range <= R at orders < 6, direct counter-jets (range <= R) that cancel
every order-4/5 change on P4, then the order-6 change split by span.  Success = the only connected order-6 elements
of span > R are label exchanges (everything of span <= R can be removed by a direct range-R order-6 jet)."""
import sys, json, time
import numpy as np
from rmicro import *
from counter import fit_counter, span_report
from analyze import classify_matrix


def run(q, L, seeds, R, verbose=True, fit_orders=(4, 5)):
    m = 4 if q == 1 else 3
    Jd = default_jets(q)
    def hier(H):
        o = staged_H(H)
        info = {k: o[k] for k in ('order1_on_P', 'order3_on_P2', 'min_gap2', 'min_gap4')}
        info['P2_dim'] = len(o['P2']); info['P4_dim'] = len(o['P4'])
        info['order4_on_P4'] = maxabs(o['F'][0]); info['order5_on_P4'] = maxabs(o['F'][1])
        return o['P4'], o['F'], info
    w0, F0, i0 = hier(build(L, Jd, {}, 6))
    extra = {k: list(v) for k, v in seeds.items()}
    rep = {}
    if min(seeds) <= 3:
        # P2-level order-3 counter-jet (gaps >= 3 patterns): the hierarchy needs the order-3 operator on P2 to vanish
        o0 = staged_H(build(L, Jd, {}, 4), stop2=True)
        o = staged_H(build(L, Jd, extra, 4), stop2=True)
        assert (o['P2'] == o0['P2']).all(), 'P2 changed'
        T = o['K'][1] - o0['K'][1]
        rep['order3_on_P2_change_before_ct'] = maxabs(T)
        if maxabs(T) > 1e-10:
            c, res = fit_counter(L, q, o['P2'], T, R, parity=1, ok=lambda g: g >= 3)
            rep['ct3_P2_residual'] = res
            extra.setdefault(3, []).append(c)
    if min(seeds) <= 4:
        # P2-level order-4 counter-jet (gaps >= 3 patterns): keeps the order-4 operator on P2, hence P4, unchanged
        o0 = staged_H(build(L, Jd, {}, 4), stop2=True)
        o = staged_H(build(L, Jd, extra, 4), stop2=True)
        assert (o['P2'] == o0['P2']).all(), 'P2 changed'
        rep['order3_on_P2_seed'] = maxabs(o['K'][1])
        T = o['K'][2] - o0['K'][2]
        rep['order4_on_P2_change_before_ct'] = maxabs(T)
        if maxabs(T) > 1e-10:
            c, res = fit_counter(L, q, o['P2'], T, R, parity=0, ok=lambda g: g >= 3)
            rep['ct4_P2_residual'] = res
            extra.setdefault(4, []).append(c)
            if verbose:
                print(f'P2-level order 4: change {maxabs(T):.3g}, counter-jet residual {res:.2e}', flush=True)
    for k in fit_orders:
        w, F, info = hier(build(L, Jd, extra, 6))
        assert (w == w0).all(), 'P4 changed'
        rep[f'info_before_ct{k}'] = dict(info)
        T = F[k - 4] - F0[k - 4]
        T = T.toarray() if hasattr(T, 'toarray') else T
        rep[f'order{k}_change_before_ct'] = maxabs(T)
        if maxabs(T) > 1e-10:
            c, res = fit_counter(L, q, w, T, R, parity=k % 2)
            rep[f'ct{k}_residual'] = res
            extra.setdefault(k, []).append(c)
            if verbose:
                print(f'order {k}: change {maxabs(T):.3g}, counter-jet residual {res:.2e}', flush=True)
    w, F, info = hier(build(L, Jd, extra, 6))
    rep['info_final'] = dict(info)
    rep['order4_change'] = maxabs(F[0] - F0[0]); rep['order5_change'] = maxabs(F[1] - F0[1])
    D = F[2] - F0[2]; D = D.toarray() if hasattr(D, 'toarray') else np.asarray(D)
    els, one = span_report(w, D, L, m)
    rep['onebody6'] = {str(k): [v.real, v.imag] for k, v in one.items()}
    big = [e for e in els if e['span'] > R and (e['inp'] or e['out'])]
    from collections import defaultdict
    groups = defaultdict(list)
    for e in big:
        I, Fo = e['inp'], e['out']
        x0 = I[0] if I else Fo[0]
        # translation-reduce relative to the leftmost point of the arc
        pts = sorted(set(I) | set(Fo)); best = None
        for p in pts:
            rel = sorted((y - p) % L for y in pts)
            if best is None or rel[-1] < best[0]:
                best = (rel[-1], p)
        p = best[1]
        key = (tuple(sorted((y - p) % L for y in I)), tuple(sorted((y - p) % L for y in Fo)))
        groups[key].append(e['amp'])
    def kindof(I, Fo):
        if len(I) != len(Fo):
            return 'N-changing'
        if I == Fo:
            return 'diagonal'
        if sorted(y % m for y in I) == sorted(y % m for y in Fo):
            # same residue multiset: exchange if order of residues changes
            return 'residue_conserving' if [y % m for y in I] == [y % m for y in Fo] else 'EXCHANGE'
        return 'Na_changing'
    rep['span_gt_R'] = [dict(inp=k[0], out=k[1], kind=kindof(list(k[0]), list(k[1])),
                             amp=[float(np.mean(v).real), float(np.mean(v).imag)], spread=float(np.ptp(np.abs(v))) if v else 0.,
                             count=len(v)) for k, v in sorted(groups.items())]
    rep['n_elements_span_le_R'] = len(els) - len(big)
    if verbose:
        print('final: order4 change', rep['order4_change'], 'order5 change', rep['order5_change'], 'info', rep['info_final'])
        print('order-6 one-body change', rep['onebody6'])
        for e in rep['span_gt_R']:
            print('  span>R', e)
    return rep, extra
