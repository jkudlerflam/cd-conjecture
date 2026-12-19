"""Aggregate the full inverse response, projecting separately in each channel."""
from collections import defaultdict
import csv
import math
from pathlib import Path
from statistics import mean

HERE = Path(__file__).resolve().parent


def summary():
    residual = imag = 0.
    rows = defaultdict(list)
    for path in sorted((HERE/"stress").glob("stress_*.csv")):
        with path.open() as f:
            data = [dict((k, float(x)) for k, x in row.items())
                    for row in csv.DictReader(f)]
        keys = set()
        for d in data:
            L, h, n = int(d["L"]), d["h"], int(d["n"])
            assert path.stem == f"stress_{L}_{round(1000*h)}"
            c = math.cos(math.pi*n/L)
            a, b, x, y = [d[k] for k in ("BB", "FF", "ReBF", "ImBF")]
            assert math.isfinite(a+b+x+y) and a >= 0 and b >= 0
            assert a*b-x*x-y*y >= -1.e-13*max(a*b, 1.)
            assert abs(d["raw"]-(a+2*c*x+b*c*c)) < 2.e-14*max(1., a+b)
            assert abs(d["site"]-(a*c*c+2*c*x+b)) < 2.e-14*max(1., a+b)
            residual = max(residual, d["residual"])
            imag = max(imag, abs(y)/max(1., math.sqrt(a*b)))
            if math.isfinite(d["vmax"]):
                assert d["edge"] > 2*math.pi*abs(n)/L*d["vmax"]
                continue
            k = (d["parity"],d["m0"],n)
            assert k not in keys and b > 0
            keys.add(k)
            d["proj"] = a-(x*x+y*y)/b
            rows[L,h,abs(n)].append(d)
        assert len(keys) == 6*len({k[:2] for k in keys})
        assert {k[2] for k in keys} == {-3,-2,-1,1,2,3}
    print("max residual %.3g, max scaled imaginary part %.3g" % (residual, imag))
    assert residual < 1.e-8 and imag < 1.e-8
    print("L h parity:momentum | raw(1..3) | site(1..3) | projected(1..3) | C(2,3)")
    for L,h in sorted({k[:2] for k in rows}):
        assert all((L,field,1) in rows for field in (1.772,1.783))
        group = rows[L,h,1]
        labels = sorted({(int(d["parity"]),int(d["m0"])) for d in group})
        def column(name):
            return [mean(d[name] for d in rows[L,h,n]) for n in (1,2,3)]
        s = column("proj")
        estimate = [(n*n*s[n-1]-s[0])/(n*n-1) for n in (2,3)]
        print(L,h,",".join(f"{p}:{m}" for p,m in labels),end="")
        for col in [column("raw"),column("site"),s,estimate]:
            print(" |", " ".join("%.6g" % v for v in col), end="")
        print()


if __name__ == "__main__":
    summary()
