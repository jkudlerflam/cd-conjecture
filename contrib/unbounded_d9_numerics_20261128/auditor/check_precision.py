"""Check mpmath precision-repeat files using independent stdlib Decimal math."""
import argparse
from decimal import Decimal as D, getcontext
import hashlib
import json
from pathlib import Path


def compare(a, b):
    maximum, scale = D(0), D(0)
    for ar, ai, br, bi in zip(a["real"], a["imaginary"], b["real"], b["imaginary"]):
        for x, y, z, w in zip(ar, ai, br, bi):
            re, im = D(str(x))-D(str(z)), D(str(y))-D(str(w))
            maximum = max(maximum, (re*re+im*im).sqrt())
            scale = max(scale, (D(str(z))**2+D(str(w))**2).sqrt())
    return dict(maximum_entry_difference=str(maximum), maximum_entry_scale=str(scale),
                relative_to_largest_entry=str(maximum/scale) if scale else None)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    getcontext().prec = 120
    out = dict(method="Python Decimal, 120 digits; independent comparison arithmetic", points={})
    for point in ("resolvable", "team_c"):
        paths = [args.input_dir/f"{point}_{digits}.json" for digits in (60, 80)]
        a, b = [json.loads(p.read_text()) for p in paths]
        out["points"][point] = dict(hashes={str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},
                                     coefficients={key: compare(a[key], b[key])
                                                   for key in ("matrix_K2", "quadratic", "quartic", "higher")})
    args.output.write_text(json.dumps(out, indent=2)+"\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
