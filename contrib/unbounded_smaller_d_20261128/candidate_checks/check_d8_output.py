"""Check fetched d8 matrices without relying on ill-conditioned roots."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from full_fock8 import roots


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('input', type=Path)
    ap.add_argument('--output', type=Path, default=Path(__file__).with_name('d8_nozero_bound.json'))
    args = ap.parse_args()
    rows = []
    for record in json.loads(args.input.read_text()):
        r = record['two_cell']
        def unpack(key):
            return np.asarray(r[key]['real'])+1j*np.asarray(r[key]['imag'])
        mu, T = unpack('mu'), unpack('T')
        ev = np.linalg.eigvalsh(mu)
        minimum = min(abs(ev))
        perturbation = 2*np.linalg.norm(T, 2)
        z = roots(mu, T)
        rows.append(dict(n=r['n'], mu_eigenvalues=ev.tolist(),
                         minimum_abs_mu_eigenvalue=float(minimum),
                         twice_T_operator_norm=float(perturbation),
                         no_zero_gap_lower_bound=float(minimum-perturbation),
                         relative_margin=float(minimum/perturbation),
                         scaled_generalized_root_moduli=[float(x) if np.isfinite(x) else None
                                                        for x in sorted(abs(z))],
                         finite_scaled_roots=bool(np.isfinite(z).all()),
                         root_diagnostic='Very small and very large generalized roots remain ill-conditioned; exclusion uses the Hermitian norm bound only.',
                         scope='Floating checks of a fixed formal lambda²g² symbol, not a family-wide no-go.'))
    out = dict(input_path=str(args.input), input_sha256=hashlib.sha256(args.input.read_bytes()).hexdigest(),
               bound='dist(0,spec(mu+T exp(ik)+T† exp(-ik))) >= min|eig(mu)|-2||T||_2',
               records=rows)
    args.output.write_text(json.dumps(out, indent=2, allow_nan=False)+'\n')
    print(json.dumps(out, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
