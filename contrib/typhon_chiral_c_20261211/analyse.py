#!/usr/bin/env python3
"""Analyse the chiral d = 8 leg-proxy DMRG ladders (pure Python, no numpy).

Reads runs/typhon/chiralc-*-v2-20261211T163749Z/results/*.jsonl and prints, per member, a markdown table of
dc and dc - dc_control(L, chi) against lambda, L and chi, with convergence flags, leg densities and the one-loop
verdicts, followed by the README classification of each (member, lambda).

Criteria (README "Observable and convergence criteria"):
  converged in chi : trunc_err(chi_max) < 1e-6, |dc(chi_max) - dc(chi_prev)| < 0.05, |S_mid(chi_max) - S_mid(chi_prev)| < 0.01
  keeps c = F      : |dc - dc_control| < 0.25, converged, no downward trend L -> 2L
  loses modes      : dc <~ -0.7, converged, deficit growing in L
  otherwise        : undecided
Here the control is the lambda = 0 run at the same (L, chi).  The script also reports the same criteria applied to
the control-subtracted quantity (ddc, dS_mid - dS_mid_control), which is the only comparison possible when the
control itself is not converged.

Usage: python3 contrib/typhon_chiral_c_20261211/analyse.py [runs_dir] [--compact]
(--compact prints only the README results table: the two largest chi of each (member, lambda, L).)
"""
import glob
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
STAMP = "v2-20261211T163749Z"
MEMBERS = ["n2e4", "n2e6", "n3e9", "n3e10"]
LAM_HF = {"n2e4": 0.013, "n2e6": 0.073, "n3e9": 5.5e-3, "n3e10": 2.5e-3}
LAM_C1L = {"n2e4": 0.679, "n2e6": 0.075, "n3e9": 0.117, "n3e10": 0.071}


def load(runs):
    out = {}
    for f in sorted(glob.glob(os.path.join(runs, "chiralc-*-%s" % STAMP, "results", "*.jsonl"))):
        run = f.split(os.sep)[-3]
        with open(f) as fh:
            lines = [json.loads(x) for x in fh if x.strip()]
        meta = lines[0]
        recs = {}
        for r in lines[1:]:
            if "lam" in r:
                recs[(r["lam"], r["chi"])] = r  # a replayed checkpoint line duplicates; keep the last
        tag = meta["args"]["member"]
        out[(tag, meta["args"]["L"])] = dict(run=run, meta=meta, recs=recs)
    return out


def ol(r):
    o = r.get("oneloop") or {}
    if not o:
        return "-"
    return "/".join("%s@%.2f" % (o[k]["reason"], o[k]["l_end"]) for k in ("size_L", "infinite") if k in o)


def analyse(data, tag):
    Ls = sorted(L for (t, L) in data if t == tag)
    rows, summ = [], {}
    for L in Ls:
        recs = data[(tag, L)]["recs"]
        chis = sorted({c for (_, c) in recs})
        lams = sorted({l for (l, _) in recs})
        for lam in lams:
            for i, chi in enumerate(chis):
                r = recs.get((lam, chi))
                if r is None:
                    continue
                c0 = recs.get((0.0, chi))
                ddc = r["dc"] - c0["dc"] if c0 else None
                ddS = r["dS_mid"] - c0["dS_mid"] if c0 else None
                prev = recs.get((lam, chis[i - 1])) if i else None
                flag = ""
                if prev:
                    ok_t = r["trunc_err"] is not None and r["trunc_err"] < 1e-6
                    ok_c = abs(r["dc"] - prev["dc"]) < 0.05
                    ok_s = abs(r["S_mid"] - prev["S_mid"]) < 0.01
                    flag = "".join(x if ok else "!" + x for x, ok in (("t", ok_t), ("c", ok_c), ("S", ok_s)))
                    # control-subtracted chi convergence
                    p0 = recs.get((0.0, chis[i - 1]))
                    if c0 and p0 and lam > 0:
                        sub_c = abs(ddc - (prev["dc"] - p0["dc"])) < 0.05
                        sub_s = abs(ddS - (prev["dS_mid"] - p0["dS_mid"])) < 0.01
                        flag += " sub:" + ("c" if sub_c else "!c") + ("S" if sub_s else "!S")
                rows.append((L, lam, chi, r, ddc, ddS, flag))
                if chi == chis[-1]:
                    summ[(L, lam)] = dict(r=r, ddc=ddc, ddS=ddS, flag=flag, chi=chi)
    return Ls, rows, summ


def mid2L(data, tag, Ls, lam, k=1):
    """Two-size midpoint estimator 6 [dS_mid(2L) - dS_mid(L)] / ln 2 at the k-th largest chi of each L, raw and
    control-subtracted.  An L-independent shift of dS (e.g. from moved Fermi points) cancels in it."""
    if len(Ls) != 2:
        return None
    a, b = (data[(tag, L)]["recs"] for L in Ls)
    ca, cb = (sorted({c for (_, c) in r})[-k] for r in (a, b))
    if (lam, ca) not in a or (lam, cb) not in b:
        return None
    raw = 6 * (b[(lam, cb)]["dS_mid"] - a[(lam, ca)]["dS_mid"]) / math.log(2)
    ctl = 6 * (b[(0.0, cb)]["dS_mid"] - a[(0.0, ca)]["dS_mid"]) / math.log(2)
    return dict(chis=(ca, cb), raw=raw, sub=raw - ctl)


def e_boundary(data, tag, Ls, lam):
    """E(2L) - 2 E(L) at the largest chi: about minus the boundary energy, about -0.3 for every weak-coupling
    ladder.  A positive value flags a 2L state that is not the continuation of the L state (domain wall or
    metastable state)."""
    a, b = (data[(tag, L)]["recs"] for L in Ls)
    ca, cb = (max(c for (_, c) in r) for r in (a, b))
    return b[(lam, cb)]["E"] - 2 * a[(lam, ca)]["E"]


TOL = 0.05  # "dc <~ -0.7" is read as dc <= -0.7 + TOL


def classify(data, tag, Ls, summ):
    """README verdict from the raw slope estimator at the largest chi of each L, plus diagnostics."""
    out = {}
    lams = sorted({lam for (_, lam) in summ if lam > 0})
    for lam in lams:
        s = [summ.get((L, lam)) for L in Ls]
        if any(x is None for x in s):
            out[lam] = ("undecided", "missing L")
            continue
        conv_raw = all(x["flag"].startswith("tcS") for x in s)
        conv_sub = all(x["flag"].endswith("sub:cS") for x in s)
        ddc = [x["ddc"] for x in s]
        dc = [x["r"]["dc"] for x in s]
        trend_down = ddc[-1] < ddc[0] - 0.05
        if conv_raw and all(abs(d) < 0.25 for d in ddc) and not trend_down:
            v = "keeps c = F"
        elif conv_raw and all(d <= -0.7 + TOL for d in dc) and dc[-1] < dc[0]:
            v = "loses modes"
        else:
            v = "undecided"
        why = ["raw %s" % ("chi-converged at both L" if conv_raw else "not chi-converged"),
               "dc " + " -> ".join("%+.2f" % d for d in dc),
               "ddc " + " -> ".join("%+.2f" % d for d in ddc),
               "ddc %s" % ("chi-stable" if conv_sub else "not chi-stable")]
        m1, m2 = mid2L(data, tag, Ls, lam, 1), mid2L(data, tag, Ls, lam, 2)
        if m1 and m2:
            why.append("mid2L raw %+.2f/%+.2f sub %+.2f/%+.2f (chi max/prev)" % (m1["raw"], m2["raw"], m1["sub"], m2["sub"]))
        eb, eb0 = e_boundary(data, tag, Ls, lam), e_boundary(data, tag, Ls, 0.0)
        why.append("E(2L)-2E(L) %+.2f (control %+.2f)%s" % (eb, eb0, " FLAG" if eb > 0 else ""))
        out[lam] = (v, "; ".join(why))
    return out


def v1_check(runs, data):
    """Superseded v1 runs (cancelled) vs v2 at common (L, lam, chi): reproducibility of E and dc."""
    lines = []
    for f in sorted(glob.glob(os.path.join(runs, "chiralc-*_L*-20261211T151715Z", "results", "*.jsonl"))):
        with open(f) as fh:
            recs = [json.loads(x) for x in fh if x.strip()][1:]
        tag, L = os.path.basename(f)[:-6].split("_L")
        v2 = data.get((tag, int(L)))
        if not v2:
            continue
        for r in recs:
            q = v2["recs"].get((r.get("lam"), r.get("chi")))
            if q:
                lines.append((tag, int(L), r["lam"], r["chi"], r["E"] - q["E"], r["dc"] - q["dc"]))
    return lines


def compact(data):
    """README table: per (member, lambda, L) the two largest chi."""
    print("| member | λ | λ/λ_HF | λ/λ_c^1L | L | χ | Δc | Δc−Δc₀ | ΔS_mid−ΔS₀ (χ_max) | trunc (χ_max) | flags | leg densities | one loop size_L / ∞ |")
    print("|---|---:|---:|---:|---:|---|---|---|---:|---:|---|---|---|")
    for tag in MEMBERS:
        Ls, rows, summ = analyse(data, tag)
        for lam in sorted({lam for (_, lam) in summ}):
            for L in Ls:
                recs = data[(tag, L)]["recs"]
                c1, c2 = sorted({c for (_, c) in recs})[-2:]
                r1, r2, z1, z2 = recs[(lam, c1)], recs[(lam, c2)], recs[(0.0, c1)], recs[(0.0, c2)]
                fl = summ[(L, lam)]["flag"] if lam > 0 else summ[(L, lam)]["flag"]
                print("| %s | %g | %.2g | %.2g | %d | %d→%d | %+.2f→%+.2f (±%.2f) | %s | %s | %.1e | %s | %s | %s |" % (
                    tag, lam, lam / LAM_HF[tag], lam / LAM_C1L[tag], L, c1, c2, r1["dc"], r2["dc"], r2["dc_spread"],
                    "%+.2f→%+.2f" % (r1["dc"] - z1["dc"], r2["dc"] - z2["dc"]) if lam > 0 else "control",
                    "%+.3f" % (r2["dS_mid"] - z2["dS_mid"]) if lam > 0 else "%+.3f (ΔS_mid)" % r2["dS_mid"],
                    r2["trunc_err"], fl.replace("!", "¬") or "-",
                    "/".join("%.3f" % x for x in r2["leg_density"]), ol(r2)))


def main():
    runs = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith("-") else os.path.join(ROOT, "runs", "typhon")
    data = load(runs)
    if "--compact" in sys.argv:
        compact(data)
        return
    for tag in MEMBERS:
        Ls, rows, summ = analyse(data, tag)
        if not Ls:
            continue
        print("\n### %s  (lambda_HF = %g, lambda_c^1L = %g)\n" % (tag, LAM_HF[tag], LAM_C1L[tag]))
        for L in Ls:
            print("- L = %d: `%s`" % (L, data[(tag, L)]["run"]))
        print("\n| L | λ | χ | trunc | sweeps | Δc | spread | Δc−Δc₀ | ΔS_mid | ΔS_mid−ΔS₀ | legs | flags | one-loop size_L/inf |")
        print("|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|---|")
        for (L, lam, chi, r, ddc, ddS, flag) in rows:
            print("| %d | %g | %d | %.1e | %s | %+.2f | %.2f | %s | %+.3f | %s | %s | %s | %s |" % (
                L, lam, chi, r["trunc_err"], r["sweeps"], r["dc"], r["dc_spread"],
                "%+.2f" % ddc if ddc is not None else "-", r["dS_mid"],
                "%+.3f" % ddS if ddS is not None else "-",
                "/".join("%.3f" % x for x in r["leg_density"]), flag or "-", ol(r)))
        print()
        for lam, (v, why) in sorted(classify(data, tag, Ls, summ).items()):
            rel = "λ/λ_HF = %.2g, λ/λ_c^1L = %.2g" % (lam / LAM_HF[tag], lam / LAM_C1L[tag])
            print("- λ = %g (%s): **%s** — %s" % (lam, rel, v, why))
    _v1(runs, data)


def _v1(runs, data):
    print("\n### superseded v1 vs v2 (same lam, chi)\n")
    for (tag, L, lam, chi, dE, ddc) in v1_check(runs, data):
        print("- %s L=%d lam=%g chi=%d: dE = %+.1e, d(dc) = %+.3f" % (tag, L, lam, chi, dE, ddc))


if __name__ == "__main__":
    main()
