"""Exact check of Theorem R1 (per-family parity-sector fermionic identity) on small rings.
Writes check_families.json.  Runtime ~1-2 min.  numpy/scipy only."""
import json, sys, time
import numpy as np
sys.path.insert(0, '.')
from fring import Ring, Family, terms_spin, SP, SM, rand_op

BETA = 3.0
XXZ = dict(t=1.0, V=0.7, mu=0.3, t2=0.4)
XX = dict(t=1.0, V=0.0, mu=0.3, t2=0.0)


def comp(defects, strands, events, rng):
    """events: (time, X, parity[, op]); random op of that parity if none given."""
    ev = []
    for e in events:
        op = e[3] if len(e) > 3 and e[3] is not None else rand_op(len(e[1]), e[2], rng)
        ev.append((e[0], list(e[1]), e[2], op) + ((e[4],) if len(e) > 4 else ()))
    return dict(defects=defects, strands=strands, events=ev)


def scenarios(rng):
    S = []
    # S1 auditor's configuration (XX ring L=5, defect at x=2, sigma^+ at t1, sigma^- at t2)
    S.append(('S1 auditor XX L=5', 5, XX, False, lambda: [
        comp([(2, 0.7, 2.2)], [(2, 0.7, 2.2)], [(0.7, [2], 1, SP.astype(complex)), (2.2, [2], 1, SM.astype(complex))], rng)]))
    # S2 same excursion straddling imaginary time 0
    S.append(('S2 excursion across tau=0', 5, XX, False, lambda: [
        comp([(2, 2.2, 0.7)], [(2, 2.2, 0.7)], [(0.7, [2], 1, SM.astype(complex)), (2.2, [2], 1, SP.astype(complex))], rng)]))
    # S3 defects on the two cut-adjacent sites, interacting code with NNN hops crossing the cut
    for L in (4, 6):
        S.append((f'S3 cut-adjacent defects L={L}', L, XXZ, False, lambda L=L: [
            comp([(0, 0.4, 1.9)], [(0, 0.4, 1.9)], [(0.4, [0], 1), (1.9, [0], 1)], rng),
            comp([(L - 1, 1.1, 2.6)], [(L - 1, 1.1, 2.6)], [(1.1, [L - 1], 1), (2.6, [L - 1], 1)], rng)]))
    # S4 moving defect (string moves inside the hop slice)
    S.append(('S4 hopping defect L=6', 6, XXZ, False, lambda: [
        comp([(2, 0.5, 1.2), (3, 1.2, 2.0)], [(2, 0.5, 1.2), (3, 1.2, 2.0)],
             [(0.5, [2], 1), (1.2, [2, 3], 0), (2.0, [3], 1)], rng)]))
    # S5 cut-crossing odd event; the string net crosses the JW cut inside the slice
    S.append(('S5 cut-crossing event + string across cut L=6', 6, XXZ, False, lambda: [
        comp([(5, 0.4, 1.3), (4, 1.3, 2.5)], [(5, 0.4, 1.3), (4, 1.3, 2.5)],
             [(0.4, [0, 5], 1), (1.3, [4, 5], 0), (2.5, [4], 1)], rng)]))
    # S6-S8 two components: interleaved (both spatial orders), nested
    S.append(('S6 interleaved y<y\' L=6', 6, XXZ, False, lambda: [
        comp([(1, 0.3, 1.8)], [(1, 0.3, 1.8)], [(0.3, [1], 1), (1.8, [1], 1)], rng),
        comp([(4, 1.0, 2.5)], [(4, 1.0, 2.5)], [(1.0, [4], 1), (2.5, [4], 1)], rng)]))
    S.append(('S7 interleaved y>y\' L=6', 6, XXZ, False, lambda: [
        comp([(4, 0.3, 1.8)], [(4, 0.3, 1.8)], [(0.3, [4], 1), (1.8, [4], 1)], rng),
        comp([(1, 1.0, 2.5)], [(1, 1.0, 2.5)], [(1.0, [1], 1), (2.5, [1], 1)], rng)]))
    S.append(('S8 nested L=6', 6, XXZ, False, lambda: [
        comp([(4, 0.3, 2.7)], [(4, 0.3, 2.7)], [(0.3, [3, 4], 1), (2.7, [4], 1)], rng),
        comp([(1, 1.0, 2.0)], [(1, 1.0, 2.0)], [(1.0, [1, 2], 1), (2.0, [0, 1], 1)], rng)]))
    S.append(('S9 interleaved, one across tau=0 and across the cut L=7', 7, XXZ, False, lambda: [
        comp([(6, 2.4, 0.9)], [(6, 2.4, 0.9)], [(0.9, [0, 6], 1), (2.4, [5, 6], 1)], rng),
        comp([(3, 0.5, 1.6)], [(3, 0.5, 1.6)], [(0.5, [3], 1), (1.6, [3, 4], 1)], rng),
        comp([(1, 1.2, 2.8)], [(1, 1.2, 2.8)], [(1.2, [1], 1), (2.8, [1], 1)], rng)]))
    # S10 'semion split': fermion parity of c shared by two separated defects; c' sits between them
    c_split = lambda strands: comp([(1, 0.3, 2.0), (2, 0.6, 0.9), (3, 0.9, 2.6)], strands,
                                   [(0.3, [1], 1), (0.6, [1, 2], 0), (0.9, [2, 3], 0), (2.0, [1], 0), (2.6, [3], 1)], rng)
    c_mid = lambda: comp([(2, 1.7, 2.3)], [(2, 1.7, 2.3)], [(1.7, [2], 1), (2.3, [2], 1)], rng)
    S.append(('S10 split defects, other polymer in between L=7', 7, XXZ, False, lambda: [
        c_split([(1, 0.3, 0.6), (2, 0.6, 0.9), (3, 0.9, 2.6)]), c_mid()]))
    S.append(('S10b same family, other admissible string net (stay on 1 until 0.6... via 1->2->3)', 7, XXZ, False, lambda: [
        c_split([(1, 0.3, 0.6), (2, 0.6, 0.9), (3, 0.9, 2.6), (1, 0.6, 2.0), (1, 0.6, 2.0)]), c_mid()]))
    S.append(('NEG S10bad string jumps outside its slice (1 -> 3 at t=2.0)', 7, XXZ, True, lambda: [
        c_split([(1, 0.3, 2.0), (3, 2.0, 2.6)]), c_mid()]))
    # same, but the jumped operator is allowed the wider support [1,2,3]: it is then local, yet the
    # identity fails by a sign -- the other polymer sits under the jump (non-local statistics)
    c_split_wide = lambda strands: comp([(1, 0.3, 2.0), (2, 0.6, 0.9), (3, 0.9, 2.6)], strands,
                                   [(0.3, [1], 1), (0.6, [1, 2], 0), (0.9, [2, 3], 0), (2.0, [1], 0, None, [1, 2, 3]), (2.6, [3], 1)], rng)
    S.append(('NEG S10bad-wide same jump, operator fitted on [1,2,3]', 7, XXZ, 'sign', lambda: [
        c_split_wide([(1, 0.3, 2.0), (3, 2.0, 2.6)]), c_mid()]))
    S.append(('NEG S6 without the Koszul sign', 6, XXZ, 'nokoszul', lambda: [
        comp([(1, 0.3, 1.8)], [(1, 0.3, 1.8)], [(0.3, [1], 1), (1.8, [1], 1)], rng),
        comp([(4, 1.0, 2.5)], [(4, 1.0, 2.5)], [(1.0, [4], 1), (2.5, [4], 1)], rng)]))
    # S11 U-turn: three strands at once
    S.append(('S11 U-turn string net (3 strands) + two others L=7', 7, XXZ, False, lambda: [
        comp([(4, 0.3, 1.5), (2, 0.8, 2.4), (3, 0.8, 1.5)], [(4, 0.3, 1.5), (3, 0.8, 1.5), (2, 0.8, 2.4)],
             [(0.3, [4], 1), (0.8, [2, 3], 0), (1.5, [3, 4], 0), (2.4, [2], 1)], rng),
        comp([(6, 0.5, 1.0)], [(6, 0.5, 1.0)], [(0.5, [6], 1), (1.0, [6], 1)], rng),
        comp([(0, 1.2, 2.0)], [(0, 1.2, 2.0)], [(1.2, [0], 1), (2.0, [0], 1)], rng)]))
    # S12 winding cell (defect at all times, frozen code copy acted on by events); two string choices
    wind = lambda strands: comp([(3, None, None)], strands, [(0.6, [3, 4], 1), (1.9, [2, 3], 1)], rng)
    S.append(('S12 winding defect, string inside [0.6,1.9] L=6', 6, XXZ, False, lambda: [wind([(3, 0.6, 1.9)])]))
    S.append(('S12b winding defect, complementary string (wraps tau=0) L=6', 6, XXZ, False, lambda: [wind([(3, 1.9, 0.6)])]))
    # S13 time-wrapping non-winding polymer with a closed winding string cycle (pure gauge choice)
    S.append(('S13 hopping defect alive at all times, winding string cycle L=5', 5, XXZ, False, lambda: [
        comp([(1, 0.4, 2.0), (2, 2.0, 0.4)], [(1, 0.4, 2.0), (2, 2.0, 0.4)], [(0.4, [1, 2], 0), (2.0, [1, 2], 0)], rng),
        comp([(4, 1.0, 1.5)], [(4, 1.0, 1.5)], [(1.0, [4], 1), (1.5, [4], 1)], rng)]))
    # S14 everything at once on L=7
    S.append(('S14 mixed: cut-crossing slices, U-turn, across tau=0 L=7', 7, XXZ, False, lambda: [
        comp([(6, 0.2, 1.1), (5, 1.1, 2.9)], [(6, 0.2, 1.1), (5, 1.1, 2.9)], [(0.2, [0, 6], 1), (1.1, [5, 6], 0), (2.9, [4, 5], 1)], rng),
        comp([(1, 2.5, 0.6), (2, 0.6, 1.4)], [(1, 2.5, 0.6), (2, 0.6, 1.4)], [(0.6, [1, 2], 0), (1.4, [2, 3], 1), (2.5, [0, 1], 1)], rng),
        comp([(3, 1.6, 2.2)], [(3, 1.6, 2.2)], [(1.6, [3], 1), (2.2, [2, 3], 1)], rng)]))
    return S


def main():
    t0 = time.time(); out = []; ok = True
    for seed in (1, 2, 3):
        rng = np.random.default_rng(seed)
        for (name, L, model, neg, build) in scenarios(rng):
            R = Ring(L); F = Family(R, build(), BETA)
            F.drop_koszul = (neg == 'nokoszul')
            msgs = F.validate()
            sp = F.spin_trace(terms_spin(R, **model))
            fe, fitres, parts, sgnK, n0 = F.fermion_formula(model)
            err = abs(sp - fe) / abs(sp)
            rec = dict(seed=seed, name=name, L=L, model=model, valid=not msgs, validate_msgs=msgs,
                       spin=[sp.real, sp.imag], fermion=[fe.real, fe.imag], rel_err=err,
                       max_fit_residual=fitres, negative_control=str(neg), koszul=sgnK, n_strings_at_0=n0)
            out.append(rec)
            if not neg:
                passed = err < 1e-12 and fitres < 1e-12
            elif neg is True:      # non-local: the fit itself fails
                passed = fitres > 1e-3
            else:                  # local but wrong sign / missing Koszul sign
                passed = err > 1e-3 and fitres < 1e-12
            ok &= passed
            print(f'seed {seed} {name:70s} valid={not msgs!s:5s} rel_err={err:.2e} fit={fitres:.1e} '
                  f'{"PASS" if passed else "FAIL"}')
    json.dump(dict(beta=BETA, all_pass=bool(ok), runtime_s=time.time() - t0, results=out),
              open('check_families.json', 'w'), indent=1, default=float)
    print('ALL PASS' if ok else 'SOME FAIL', f'{time.time() - t0:.0f}s')


if __name__ == '__main__':
    main()
