"""[exact->float] Complete order-g^4 two-cell junction H4 for a member, decomposed into
normal-ordered fermion monomials; writes model_<member>.json (and model_n{n}.json alias).

usage: python3 extract.py MEMBER [--nocheck]     (MEMBER in junction.MEMBERS)
Units: every coefficient is divided by |T00| (band units: physical energy = t^12 |T00| x number,
with the g^4 terms entering as t^2 x number; i.e. H/(t^12|T00|) = band + t^2 * sum_x H4(x,x+1)).
"""
import json, sys, time
from fractions import Fraction
from pathlib import Path

from flint import fmpq

from junction import MEMBERS, Member
from decompose import decompose

HERE = Path(__file__).resolve().parent


def qf(q):
    if not isinstance(q, fmpq):
        return float(q)
    return float(Fraction(int(q.numerator), int(q.denominator)))


def qs(q, digits=25):
    """high-precision decimal string of a rational"""
    import mpmath
    if not isinstance(q, fmpq):
        return mpmath.nstr(q, digits)
    old = mpmath.mp.dps
    mpmath.mp.dps = digits + 5
    r = mpmath.nstr(mpmath.mpf(int(q.numerator)) / int(q.denominator), digits)
    mpmath.mp.dps = old
    return r


def main(name, check=True, prec=None, sectors=False):
    p = MEMBERS[name]
    t0 = time.time()
    mem = Member(**p, prec=prec)
    if prec:
        check = False
    n = mem.N
    print(f"{name}: n={n} words/cell={len(mem.lookup)} distinct blocks={len(mem.block)}", flush=True)
    if sectors:
        import mpmath
        r = {}
        h4 = None
    else:
        r = mem.run(check=check, log=lambda s: print(s, flush=True))
        h4 = r["h4"]
    if "T" not in r:
        r["T"], r["k0"], r["k2"] = mem.tree_prediction()
    T, k0, k2 = r["T"], r["k0"], r["k2"]
    D = mem.DIM
    m = 2 * n
    ent = {}
    if sectors:
        import mpmath
        mpmath.mp.dps = int(prec * 0.30103) + 10
        maxrad = mpmath.mpf(0)
        for f in sorted((HERE / f"sectors_{name}").glob("N*.json")):
            dd = json.loads(f.read_text())
            for key, v in dd["entries"].items():
                i, j = map(int, key.split(","))
                ent[i, j] = mpmath.mpf(v)
            mr = dd["max_radius"]
            if mr not in ("None", "0"):
                maxrad = max(maxrad, mpmath.mpf(mr.split("+/-")[0].strip("[] ")) * 2)
        assert len(list((HERE / f"sectors_{name}").glob("N*.json"))) == m + 1, "missing sectors"
        big = max(abs(v) for v in ent.values())
        sym = all(abs(ent.get((i, j), 0) - ent.get((j, i), 0)) <= big * mpmath.mpf(10) ** (-mpmath.mp.dps + 20) + maxrad
                  for (i, j) in ent)
        t1 = time.time()
        co = decompose(ent, m, mpmath.mpf(0), tol=(4 ** n) * (maxrad + big * mpmath.mpf(10) ** (-mpmath.mp.dps + 20)))
        rad_note = f"arb ball arithmetic at {prec} bits, sector by sector (sector_run.py); max entry radius bound {mpmath.nstr(maxrad, 3)}"
    elif prec:
        import mpmath
        mpmath.mp.dps = int(prec * 0.30103) + 10
        maxrad = mpmath.mpf(0)
        for i in range(D):
            for j in range(D):
                v = h4[i, j]
                if not v.is_zero():
                    assert bin(i).count("1") == bin(j).count("1"), "H4 not number conserving"
                    ent[i, j] = mpmath.mpf(v.mid().str(int(prec * 0.30103), radius=False))
                    maxrad = max(maxrad, mpmath.mpf(v.rad().str(5, radius=False)))
        big = max(abs(v) for v in ent.values())
        sym = all(abs(ent.get((i, j), 0) - ent.get((j, i), 0)) <= 1e-6 * maxrad + mpmath.mpf(10) ** (-mpmath.mp.dps + 20) * big
                  for i in range(D) for j in range(i))
        t1 = time.time()
        co = decompose(ent, m, mpmath.mpf(0), tol=(4 ** n) * (maxrad + big * mpmath.mpf(10) ** (-mpmath.mp.dps + 20)))
        to_f = float
        rad_note = f"arb ball arithmetic at {prec} bits; max entry radius {mpmath.nstr(maxrad, 3)} (lambda^2 units), |coef| error <= 4^n x that"
    else:
        sym = all(h4[i, j] == h4[j, i] for i in range(D) for j in range(i))
        for i in range(D):
            for j in range(D):
                v = h4[i, j]
                if v:
                    assert bin(i).count("1") == bin(j).count("1"), "H4 not number conserving"
                    ent[i, j] = v
        t1 = time.time()
        co = decompose(ent, m, fmpq(0))
        rad_note = "exact rationals" 
    print(f"  decomposed into {len(co)} monomials in {time.time()-t1:.1f}s", flush=True)
    s = abs(T[0, 0])
    body = {}
    for (S, Sp), c in co.items():
        body.setdefault(len(S), 0)
        body[len(S)] += 1
    # controls (u, chi) in |T00| units
    if name == "coef_n2":
        u, chi, note = fmpq(1, 10**6), fmpq(101, 10**8), "COEFFICIENT.md: u=1e-6|T00|, chi=1.01u, h(k)=e^{ik}T+e^{-ik}T^T+uI+i chi(E-E^T)"
    else:
        e = fmpq(1, mem.D**(2*(n+2)) * 10**(7*n+6))
        u, chi, note = -e / s, fmpq(0), "check_finite.py: field -e per occupied site, e=D^{-2(n+2)}10^{-(7n+6)} lambda^2g^2; h(k)=e^{ik}T+e^{-ik}T^T+uI, u=-e/|T00|"
    if prec or sectors:
        sm = mpmath.mpf(int(s.numerator)) / int(s.denominator)
        co = {k: v / sm for k, v in co.items()}
    else:
        co = {k: v / s for k, v in co.items()}
    mono = sorted(co.items(), key=lambda kv: (len(kv[0][0]), kv[0]))
    out = {
        "status": "[exact->float] complete order lambda^2 g^4 = t^14 two-cell junction H4 = -(VRVRS)^dag R (VRVRS), "
                  "from the literal bond, rational arithmetic; g^0,g^1,g^2,g^3 checked against the scalar-tree formula"
                  + ("" if check else " (checks skipped)"),
        "member": name, "controls": {k: str(v) for k, v in p.items()},
        "n": n, "modes": [f"L{i}" for i in range(n)] + [f"R{i}" for i in range(n)],
        "jw_order": "L0..L_{n-1} R0..R_{n-1}; basis index bits b0 most significant; c_p sign (-1)^{#occupied q<p}",
        "monomial_convention": "[S, Sp, coef] = coef * c^dag_{S0}..c^dag_{S_{k-1}} c_{Sp_{k-1}}..c_{Sp_0}, "
                               "mode p<n is cell x orbital p, p>=n is cell x+1 orbital p-n",
        "units": "all *_over_absT00 numbers divided by |T00|; H/(t^12|T00|) = sum_x[c_x^dag T c_{x+1}+h.c.] + u N "
                 "+ i chi sum_x sum_j (c_{x,j}^dag c_{x,j+1} - h.c.) + t^2 sum_x H4(x,x+1)  (g=t)",
        "abs_T00_in_lambda2g2_units": qf(s), "abs_T00_str": qs(s),
        "T_over_absT00": [[qf(T[i, j] / s) for j in range(n)] for i in range(n)],
        "T_over_absT00_str": [[qs(T[i, j] / s) for j in range(n)] for i in range(n)],
        "u_over_absT00": qf(u), "chi_over_absT00": qf(chi), "controls_note": note,
        "scalar_g0": qf(k0), "scalar_g2_over_absT00": qf(k2 / s),
        "H4_symmetric": sym,
        "body_counts": {str(k): v for k, v in sorted(body.items())},
        "H4_normal_ordered_over_absT00": [[list(S), list(Sp), qf(c)] for (S, Sp), c in mono],
        "H4_normal_ordered_over_absT00_str": [[list(S), list(Sp), qs(c)] for (S, Sp), c in mono],
        "runtime_s": time.time() - t0,
    }
    out["precision"] = rad_note
    if D <= 64 and not prec:
        out["H4_over_absT00"] = [[qf(h4[i, j] / s) for j in range(D)] for i in range(D)]
    path = HERE / (f"model_{name}.json" if not prec else f"model_{name}_arb.json")
    if sectors:
        path = HERE / f"model_{name}.json"
    path.write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({k: v for k, v in out.items() if not k.startswith("H4_n") and k != "H4_over_absT00"}, indent=1))
    big = sorted(mono, key=lambda kv: -abs(qf(kv[1])))[:12]
    for (S, Sp), c in big:
        print(f"   {S} {Sp}  {qf(c): .6e}")
    return out


if __name__ == "__main__":
    prec = next((int(a.split("=")[1]) for a in sys.argv if a.startswith("--prec=")), None)
    main(sys.argv[1], check="--nocheck" not in sys.argv, prec=prec, sectors="--sectors" in sys.argv)
