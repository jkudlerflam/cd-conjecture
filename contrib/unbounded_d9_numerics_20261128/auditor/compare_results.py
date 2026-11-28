"""Dependency-free comparison of independently assembled finite-cluster outputs."""
import argparse
import hashlib
import json
import math
from pathlib import Path


def matrix_difference(a, b):
    real_a, imag_a = a["real"], a["imaginary"]
    real_b, imag_b = b["real"], b["imaginary"]
    values = []
    assert len(real_a) == len(real_b)
    for i in range(len(real_a)):
        assert len(real_a[i]) == len(real_b[i])
        for j in range(len(real_a[i])):
            values.append(abs(complex(real_a[i][j]-real_b[i][j],
                                      imag_a[i][j]-imag_b[i][j])))
    return dict(max_entry=max(values), frobenius_upper_bound=math.sqrt(sum(x*x for x in values)))


def compare(author_path, independent_path):
    author = json.loads(author_path.read_text())
    independent = json.loads(independent_path.read_text())["cluster"]
    assert author["n"] == independent["n"] and author["cells"] == independent["cells"]
    assert author["literal_states"] == independent["literal_states"]
    out = dict(author=str(author_path), independent=str(independent_path),
               hashes={str(p): hashlib.sha256(p.read_bytes()).hexdigest()
                       for p in (author_path, independent_path)}, rows=[])
    if "coefficients" in author:
        out["K2"] = matrix_difference(author["coefficients"]["K2"], independent["K2"])
        out["K4"] = matrix_difference(author["coefficients"]["K4"], independent["K4"])
    for a in author["rows"]:
        b = next(x for x in independent["rows"] if x["lam"] == a["lam"])
        energies_a, energies_b = a["energies"], b["low_energies"]
        errors = [abs(x-y) for x, y in zip(energies_a, energies_b)]
        assert len(energies_a) == len(energies_b)
        comparison = matrix_difference(a["exact_polar_frame"], b["exact_effective"])
        out["rows"].append(dict(lam=a["lam"], full_band_eigenvalue_max_error=max(errors),
                                exact_polar_comparison=comparison,
                                author_residual=a["max_eigenpair_residual"],
                                independent_residual=b["eigensolver_residual_max"],
                                independent_excluded_band_gap=b["band_gap"],
                                bandwidth=energies_a[-1]-energies_a[0],
                                scalar_shifted_energy=a["energies"][0]))
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("author", type=Path)
    parser.add_argument("independent", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    out = compare(args.author, args.independent)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(out, indent=2)+"\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
