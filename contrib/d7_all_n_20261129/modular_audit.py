"""Independent finite-field cross-check of pair-product separation at small n.

Reduce the exact rational path transfer, linearize its quadratic pencil,
and take the determinant of a Hankel matrix of symmetric-square traces.
This computes the discriminant without root finding or a product polynomial.
"""
import json
from math import isqrt

from path_transfer import hopping_matrix


def is_prime(number):
    return number >= 2 and all(number % j for j in range(2, isqrt(number) + 1))


def generator(prime):
    factors = [q for q in range(2, prime) if is_prime(q) and (prime-1) % q == 0]
    return next(g for g in range(2, prime)
                if all(pow(g, (prime-1)//q, prime) != 1 for q in factors))


def multiply(left, right, p):
    columns = list(zip(*right))
    return [[sum(x*y for x, y in zip(row, col)) % p for col in columns] for row in left]


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def eliminate(matrix, p, inverse=False):
    size = len(matrix)
    right = identity(size) if inverse else [[] for _ in range(size)]
    rows = [list(a) + b for a, b in zip(matrix, right)]
    det = 1
    for j in range(size):
        pivot_row = next((i for i in range(j, size) if rows[i][j]), None)
        if pivot_row is None:
            if inverse:
                raise ZeroDivisionError('Singular transfer modulo chosen prime')
            return 0, None
        if j != pivot_row:
            rows[j], rows[pivot_row] = rows[pivot_row], rows[j]
            det = -det
        pivot = rows[j][j]
        det = det * pivot % p
        reciprocal = pow(pivot, -1, p)
        row = [v * reciprocal % p for v in rows[j]]
        rows[j] = row
        for i in (range(size) if inverse else range(j+1, size)):
            if i != j and rows[i][j]:
                scale = rows[i][j]
                rows[i] = [(a - scale*b) % p for a, b in zip(rows[i], row)]
    return det, [row[size:] for row in rows] if inverse else None


def reduce_transfer(n, prime):
    return [[v.numerator * pow(v.denominator, -1, prime) % prime for v in row]
            for row in hopping_matrix(n, mass=2, hopping=1)]


def swap_matrix(n, prime, primitive, left, right):
    period = n+2
    assert (prime-1) % period == (prime-1) % 4 == 0
    root = pow(primitive, (prime-1)//period, prime)
    imag = pow(primitive, (prime-1)//4, prime)
    assert imag**2 % prime == prime-1
    weights = [(2 - pow(root,j,prime) - pow(root,-j,prime))*pow(2*period,-1,prime) % prime
               for j in range(1, n+2)]
    assert sum(weights) % prime == 1
    matrix = [[0]*n for _ in range(n)]
    for i in range(n-1):
        ell, r = sum(weights[i+2:]), sum(weights[:i+1])
        real = left[0]*ell + right[0]*r
        imaginary = (left[1]*ell + right[1]*r)*imag
        matrix[i][i+1] = (real+imaginary) % prime
        matrix[i+1][i] = (real-imaginary) % prime
    return matrix


def pencil_discriminant(t, m, inverse_t, p):
    """Vandermonde square of the unordered Bloch-root products modulo p."""
    n = len(t)
    size = 2*n
    pair_count = size*(size+1)//2
    a = [[0]*n + row for row in identity(n)]
    tt, mm = multiply(inverse_t, list(zip(*t)), p), multiply(inverse_t, m, p)
    a.extend([(-v) % p for v in row1+row2] for row1,row2 in zip(tt,mm))
    # For A=[[0,I],[-T^{-1}T^t,-T^{-1}M]], det(zI-A)
    # equals det(T z^2+M z+T^t)/det T.
    powers = identity(size)
    traces = [size]
    for _ in range(4*pair_count-4):
        powers = multiply(powers, a, p)
        traces.append(sum(powers[i][i] for i in range(size)) % p)
    half = pow(2, -1, p)
    pair_traces = [(traces[j]**2+traces[2*j])*half % p for j in range(2*pair_count-1)]
    hankel = [[pair_traces[i+j] for j in range(pair_count)] for i in range(pair_count)]
    discriminant, _ = eliminate(hankel, p)
    return discriminant


def case(n, p, prim):
    t = reduce_transfer(n, p)
    det_t, inverse_t = eliminate(t, p, inverse=True)
    assert multiply(inverse_t,t,p) == identity(n)
    tests = {}
    for key, left, right in [('one_complex_LL_swap', (1,1), (0,0)),
                             ('two_swaps_and_no_fields', (1,0), (0,1)),
                             ('pure_imaginary_swaps_control', (0,1), (0,-1))]:
        m = swap_matrix(n, p, prim, left, right)
        tests[key] = pencil_discriminant(t, m, inverse_t, p)
    assert tests['one_complex_LL_swap'] and tests['two_swaps_and_no_fields']
    assert tests['pure_imaginary_swaps_control'] == 0
    return {'n': n, 'degree_of_quadratic_pencil': 2*n, 'unordered_products': n*(2*n+1),
            'det_T_mod_p': det_t, 'hankel_determinants_mod_p': tests}


def main():
    prime = 2521
    assert is_prime(prime)
    prim = generator(prime)
    rows = [case(n,prime,prim) for n in range(2,7)]
    result = {'prime': prime, 'multiplicative_generator': prim, 'mass': 2, 'walk': 1,
              'method': 'Exact rational transfer reduced modulo p; quadratic pencil linearization; Hankel determinant of pair traces.',
              'cases': rows}
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
