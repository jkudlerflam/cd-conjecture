"""Numerical UV reference for the reciprocal lowest band in cell energy units."""

import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path

import mpmath as mp


CERT = Path(__file__).resolve().parents[1] / "d7_larger_n_20261129/audit/certificate_n6_pilot.json"


def rational(q):
    r = Fraction(q)
    return mp.mpf(r.numerator) / r.denominator


def calculate(digits):
    cert = json.loads(CERT.read_text())
    c = cert["controls"]
    n = c["n"]
    with mp.workdps(digits):
        hop = mp.matrix([[rational(x) for x in row] for row in cert["T_dyadic_centre"]])
        w = [2*mp.sin(mp.pi*(j+1)/(n+2))**2/(n+2) for j in range(n+1)]
        m = mp.matrix(n)
        for i in range(n):
            m[i, i] = rational(c["mu"]) + rational(c["eta"])*sum(w[i+1:])
            if i < n-1:
                m[i, i+1] = m[i+1, i] = rational(c["kappaL"][0])*sum(w[i+2:]) + rational(c["kappaR"][0])*sum(w[:i+1])
        width = mp.mpf("0.00001")
        rows = []
        for r in sorted((r for r in cert["roots"] if r["k"]>0), key=lambda x: x["k"]):
            lo, hi = map(rational, r["bracket"])
            t = (lo+hi)/2
            if r["chart"] == "cot":
                t = 1/t
            k = 2*mp.atan(t)
            z0 = mp.exp(mp.j*k)
            eig, vec = mp.eighe(m + z0*hop + z0.conjugate()*hop.T)
            slope = mp.re((vec[:, 0].H * (mp.j*(z0*hop-z0.conjugate()*hop.T))*vec[:, 0])[0])
            assert eig[1] > mp.mpf(".04") and abs(eig[0]) < mp.mpf("1e-34")
            energies, rel_errors = [], []
            for x in (-1, -.5, .5, 1):
                z = z0 * mp.exp(mp.j*x*width)
                at_offset = mp.eighe(m + z*hop + z.conjugate()*hop.T, eigvals_only=True)[0]
                delta = at_offset-eig[0]
                rel_errors.append(float(abs(delta/(slope*x*width) - 1)))
                energies.append(float(delta))
            rows.append(dict(positive_k=float(k), slope_tau=float(slope),
                             delta_energy_tau=energies, maximum_sampled_relative_linear_error=max(rel_errors)))
    return dict(decimal_digits=digits, patch_half_width_cell_k=float(width), sampled_patch_fractions=[-1,-.5,.5,1],
                rows=rows, smallest_absolute_outer_energy_tau=min(min(abs(r["delta_energy_tau"][x]) for x in [0,3]) for r in rows))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output", type=Path, required=True)
    dest = ap.parse_args().output
    a, b = calculate(55), calculate(80)
    assert a["rows"] == b["rows"]
    b.update(repeat_decimal_digits=55, repeat_binary_outputs_equal=True,
             source_sha256=hashlib.sha256(CERT.read_bytes()).hexdigest(),
             energy_unit="tau. Only the isolated leading one-body band is sampled.")
    dest.write_text(json.dumps(b, indent=2, allow_nan=False) + "\n")
