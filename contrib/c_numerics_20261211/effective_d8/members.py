"""Exact transfers T and on-site matrices M of the certified eight-state members.

Bloch symbol (cell momentum k, in units of |T00|, i.e. divided by |T_00|):
    h(k) = e^{ik} T + e^{-ik} T^T + M,   M = s*u*I + i*chi*(E - E^T),  E_{j,j+1} = 1.
Each member reproduces the controls of the repository's certified script named in `source`.
"""
import sys
from pathlib import Path
from flint import fmpq

C = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(C / "d8_wall_band_20261204"))
sys.path.insert(0, str(C / "d8_arbitrary_chirality_20261207"))
sys.path.insert(0, str(C / "small_d_campaign_20261207"))
from check_finite import transfer  # noqa: E402


def wall(n):
    """check_finite.py: a=4, w=1/8, D=4096, field -e, e = D^{-2(n+2)} 10^{-(7n+6)} (lambda^2 g^2 units)."""
    D = 4096
    T = transfer(n, D, walk=fmpq(1, 8))
    e = fmpq(1, D**(2*(n+2)) * 10**(7*n+6))
    s = abs(T[0, 0])
    return dict(name=f"wall_n{n}", n=n, T=T/s, u=-e/s, chi=fmpq(0), abs_T00=s,
                expected_points=dict(zip((2, 3, 4, 5, 6, 10), (4, 6, 4, 6, 8, 12)))[n],
                source="d8_wall_band_20261204/check_finite.py")


def coefficient_n2():
    """COEFFICIENT.md member: n=2, a=4, w=1/2, D=64, termination 1, u=1e-6|T00|, chi=1.01u."""
    T = transfer(2, 64, mass=4, walk=fmpq(1, 2), termination=1)
    s = abs(T[0, 0])
    u = fmpq(1, 10**6)
    return dict(name="coef_n2", n=2, T=T/s, u=u, chi=fmpq(101, 100)*u, abs_T00=s,
                expected_points=4, source="d8_microscopic_matching_20261207/coefficient_check.py")


def chiral(n=11, exponent=41, expected=18, termination=1, extra=0):
    """chirality/certify_chiral.py case (n, exponent, expected, termination)."""
    D = 4**(n+4) if termination else 4096
    T = transfer(n, D, mass=4, walk=fmpq(1, 2), termination=termination)
    s = abs(T[0, 0])
    eps = fmpq(1, 10**exponent)
    return dict(name=f"chiral_n{n}_V{termination}", n=n, T=T/s, u=eps, chi=eps/10**extra, abs_T00=s,
                expected_points=expected, source="d8_wall_band_20261204/chirality/certify_chiral.py")


def equal_walk(n=32, D=4096, expected_min=28):
    """small_d_campaign equal_walk.py: walks 1, termination 1, u=chi=D^{-3(n+2)} (lambda^2 g^2 units)."""
    from equal_walk import exact_transfer
    T = exact_transfer(n, D)
    s = abs(T[0, 0])
    f = fmpq(1, D**(3*(n+2)))
    return dict(name=f"equal_n{n}", n=n, T=T/s, u=f/s, chi=f/s, abs_T00=s,
                expected_points=expected_min, source="small_d_campaign_20261207/equal_walk.py (lower bound)")


def dyadic_n11():
    """bands.json first case: n=11, D=64, walk 1, termination 1, u=chi=1e-17|T00| (10 points)."""
    T = transfer(11, 64, mass=4, walk=fmpq(1), termination=1)
    s = abs(T[0, 0])
    eps = fmpq(1, 10**17)
    return dict(name="bands_n11_D64", n=11, T=T/s, u=eps, chi=eps, abs_T00=s,
                expected_points=10, source="small_d_campaign_20261207/bands.json case 0")


def chiral_arb(n=32, exponent=120, expected=30):
    """d8_arbitrary_chirality_20261207/audit_intervals.py member: V=1, a=4, w=1/2, D=4^(n+4),
    u=chi=10^-exponent |T00|. Transfer from its Arb block elimination at 3584 bits (midpoints kept)."""
    from flint import ctx
    from audit_intervals import physical_transfer
    old = ctx.prec
    ctx.prec = 3584
    t = physical_transfer(n, 4**(n+4))
    s = abs(t[0, 0])
    Tn = [[(t[i, j]/s).mid().man_exp() for j in range(n)] for i in range(n)]
    ctx.prec = old
    eps = fmpq(1, 10**exponent)
    return dict(name=f"chiral_n{n}_V1", n=n, T=Tn, T_is_manexp=True, u=eps, chi=eps, abs_T00=s.mid().man_exp(),
                expected_points=expected, source="d8_arbitrary_chirality_20261207/audit_intervals.py")
