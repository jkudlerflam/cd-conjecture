"""Certify whether the fully occupied payload attains the quartic operator norm."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path

from fock_enclosure import Carrier, integer_blocks, normal_order_lift, remove_quadratic


def positive_semidefinite(matrix):
    """Symmetric fraction-free elimination with explicit handling of zero rows."""
    a = [row.copy() for row in matrix]
    previous = 1
    rank = 0
    for k in range(len(a)):
        pivot = a[k][k]
        if pivot < 0:
            return False, rank
        if pivot == 0:
            if any(a[k][k+1:]):
                return False, rank
            continue
        for i in range(k+1,len(a)):
            for j in range(i,len(a)):
                quotient, remainder = divmod(pivot*a[i][j]-a[i][k]*a[k][j],previous)
                assert remainder == 0
                a[i][j] = a[j][i] = quotient
        previous = pivot
        rank += 1
    return True, rank


def check(case):
    n = case["n"]
    modes = 2*n
    carrier = Carrier(n)
    masks = [[m for m in range(1 << modes) if m.bit_count() == q] for q in range(modes+1)]
    c = integer_blocks(carrier,masks[0])[1][0][0]
    one = integer_blocks(carrier,masks[1])[1]
    h = [[x-c*(i==j) for j,x in enumerate(row)] for i,row in enumerate(one)]
    pair = remove_quadratic(integer_blocks(carrier,masks[2])[1],c,h,masks[2])
    orbitals = [tuple(i for i in range(modes) if m & (1<<i)) for m in masks[2]]
    denom = carrier.den**5
    full, = normal_order_lift(pair,orbitals,masks[modes])[0]
    bound = abs(full)
    assert F(bound,denom) == F(case["quartic_norm_bounds"][0])
    sectors = []
    for q,states in enumerate(masks):
        interaction = normal_order_lift(pair,orbitals,states)
        ranks = []
        for sign in (-1,1):
            test = [[bound*(i==j)+sign*x for j,x in enumerate(row)]
                    for i,row in enumerate(interaction)]
            passed, rank = positive_semidefinite(test)
            assert passed, (n,q,sign)
            ranks.append(rank)
        sectors.append(dict(occupation=q,dimension=len(states),rank_minus=ranks[0],rank_plus=ranks[1]))
    norm = F(bound,denom)
    results = []
    gap = F(3,4) if n==3 else F(1,2)
    for row in case["finite_g_full_nonquadratic_bounds"]:
        g = F(row["g"])
        tail = 2*g**4*(2/gap)**6/(gap-2*abs(g))
        low,high = max(F(0),g*g*norm-modes*tail),g*g*norm+modes*tail
        results.append(dict(g=str(g),low=str(low),high=str(high),
                            lower_decimal=float(low),upper_decimal=float(high)))
    return dict(n=n,exact_quartic_norm=str(norm),decimal=float(norm),
                signed_full_occupation=str(F(full,denom)),
                exact_psd_sector_ranks=sectors,finite_conversion_bounds=results)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input",type=Path)
    p.add_argument("--output",required=True,type=Path)
    args = p.parse_args()
    results = [check(row) for row in json.loads(args.input.read_text())]
    args.output.write_text(json.dumps(results,indent=2)+"\n")
    print("Exact full-Fock quartic norms", [case["exact_quartic_norm"] for case in results])
