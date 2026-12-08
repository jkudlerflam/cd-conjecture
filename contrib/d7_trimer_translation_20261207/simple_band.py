"""Exact and interval certificates for tied controls on the physical seven-state trimer."""
import json
from pathlib import Path
import sys

from flint import arb, arb_mat, ctx, fmpq, fmpq_mat, fmpq_poly, nmod_mat

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "d7_fixed_coupling_20261207"))
sys.path.insert(0, str(ROOT / "d8_arbitrary_chirality_20261207"))
from modular import PRIME, band_polynomial, fingerprint, symmetric_square


def path_determinants(size, mass, hop):
    diagonal = fmpq_poly([mass, 1])
    values = [fmpq_poly([1]), diagonal]
    for _ in range(2, size+1):
        values.append(diagonal*values[-1] - hop**2*values[-2])
    return values


def reflect(polynomial):
    return fmpq_poly([(-1)**i*c for i, c in enumerate(polynomial)])


def inverse_at_reflected_poles(denominator):
    gcd, inverse, _ = reflect(denominator).xgcd(denominator)
    assert gcd == 1
    return inverse


def rail_returns(n, penalty):
    """Algebraic residues of the two physical finite-rail resolvents."""
    hop = fmpq(1, 2)
    ordinary = path_determinants(n, 4, hop)
    high = path_determinants(n+1, 4+penalty, 1)
    terminated = high[n+1] + high[n]
    rail = terminated*ordinary[n] - high[n]*ordinary[n-1]

    # Removing each endpoint in turn gives its diagonal resolvent cofactor.
    left_diagonal = (high[n]+high[n-1])*ordinary[n] - high[n-1]*ordinary[n-1]
    right_diagonal = terminated*ordinary[n-1]
    numerator = left_diagonal*reflect(right_diagonal)*inverse_at_reflected_poles(rail)
    junction = (numerator % rail)[rail.degree()-1]

    denominator = rail**2
    degree = denominator.degree()
    inverse = inverse_at_reflected_poles(denominator)
    width = 2*n-1
    # Reciprocal of x^degree * denominator(1/x), to the degree of a left filter.
    coefficients = [fmpq(1)]
    for k in range(1, width):
        coefficients.append(-sum(denominator[degree-j]*coefficients[k-j]
                                 for j in range(1, k+1)))
    series = fmpq_poly(coefficients)
    left_rows, right_rows = [], []
    for i in range(n):
        cofactor = hop**i*ordinary[n-1-i]
        left = cofactor**2
        reduced = reflect(terminated*cofactor)**2 * inverse % denominator
        reverse = fmpq_poly([reduced[degree-1-j] for j in range(width)])
        right = reverse.mul_low(series, width)
        left_rows.extend(left[j] for j in range(width))
        right_rows.extend(right[j] for j in range(width))
    left = fmpq_mat(n, width, left_rows)
    right = fmpq_mat(n, width, right_rows)
    return -(left*right.transpose()), junction


def check_endpoints(transfer, field):
    """The data field plus current has operator norm at most three times the field."""
    n = transfer.nrows()
    symmetric = arb_mat(-(transfer+transfer.transpose()))
    for i in range(n):
        symmetric[i, i] -= arb(3*field)
    for i in range(n):
        pivot = symmetric[i, i]
        assert pivot > 0
        for k in range(i+1, n):
            factor = symmetric[k, i]/pivot
            for j in range(k, n):
                symmetric[j, k] -= symmetric[j, i]*factor


def residue(value):
    return int(value.p)*pow(int(value.q), -1, PRIME) % PRIME


def finite_right_return(n, penalty, energy):
    """Direct continued fractions at D_0 of the right one-carrier arm."""
    def open_end(size, diagonal, hop):
        value = fmpq(0)
        for _ in range(size):
            value = 1/(diagonal - hop**2*value)
        return value

    low = open_end(n-1, 4+energy, fmpq(1, 2))
    high = open_end(n, 4+penalty+energy, 1)
    terminated = 1/(5+penalty+energy-high)
    return 1/(4+energy-low/4-terminated)


def right_bound(n, penalty):
    step = fmpq(1, penalty+5)
    return step**(2*n+1)/4**n + step**(2*n+5)


def spacing_check(n, penalty, junction):
    """Use the rational first-visit bound on both omitted arms."""
    upper = fmpq(2, penalty**(2*n+2)) + right_bound(n, penalty)
    short = fmpq(2, 3*(penalty+9)**(2*n))
    kappa = 5*upper
    nu = (2*junction-(n+3)*kappa)/3
    rho = nu+kappa
    margins = [kappa-4*upper, 2*short-n*kappa-4*upper,
               rho-n*kappa-4*upper, 2*junction-rho-n*kappa-2*upper]
    assert junction >= fmpq(1, penalty+8) and nu > 0 and min(margins) > 0


def certify(n):
    penalty = (n+1)**2
    field = fmpq(1, penalty**(4*(n+1)))
    transfer, junction = rail_returns(n, penalty)
    spacing_check(n, penalty, junction)
    check_endpoints(transfer, field)
    reduced = nmod_mat(n, n, [residue(x) for x in transfer.entries()], PRIME)
    determinant = band_polynomial(reduced, -residue(field), residue(field), PRIME)
    products = symmetric_square(determinant)
    assert determinant.degree() == 2*n and products.gcd(products.derivative()).is_one()
    return dict(n=n, period=n+3, D=penalty, field_denominator_power=4*(n+1),
                right_movers=n, left_movers=n, distinct_pair_sums=products.degree(),
                band_sha256=fingerprint(determinant), pair_sha256=fingerprint(products),
                scalar_defect_check_passed=True, junction_mod_prime=residue(junction))


if __name__ == "__main__":
    from chiral_certify import trimer_transfer as grid_transfer

    ctx.prec = 2048
    small = (2, 3, 4)
    for n in small:
        penalty = (n+1)**2
        assert rail_returns(n, penalty) == grid_transfer(n, penalty)
        for energy in (penalty+2, penalty+4, penalty+6):
            increase = finite_right_return(n+4, penalty, energy)-finite_right_return(n, penalty, energy)
            assert 0 < increase <= right_bound(n, penalty)
    print(json.dumps(dict(ordinary_walk="1/2", express_walk=1, mass=4, termination=1,
                          data_rule="e = chi = D^(-4(n+1)), D = (n+1)^2",
                          rational_grid_checks=small, exact_right_arm_comparisons=9,
                          arb_bits=ctx.prec, prime=PRIME,
                          cases=[certify(n) for n in (8, 10, 12, 16, 20, 24, 32)]), indent=2))
