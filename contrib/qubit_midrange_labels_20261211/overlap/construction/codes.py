"""Word codes for the direct-swap (t-J-type) native scheme G(l,g), and the range table vs the interleaved baseline.

Word = marker '1' + label c, c in {0,1}^l, c ends in 1, c has no 0^g; words separated by >= g zeros.
  hop   : 0^g 1c 0^(g+1)  <->  0^(g+1) 1c 0^g          range l+2g+2   (amplitude -t, label-blind)
  swap  : 1c 0^g 1c'      <->  1c' 0^g 1c             range 2l+g+2   (amplitude +J, i.e. J*P at contact)
n(l,g) = #codes.  Baseline (interleaved / sublattice JW fermions, free): c = R-1 at range R.
Window-lemma lower bound for a first-order SU(n) swap: R >= 2*ceil(log2 n).  Usage: python3 codes.py
"""
import itertools, math

def code(l, g):
    return [''.join(b) for b in itertools.product('01', repeat=l) if b[-1] == '1' and '0' * g not in ''.join(b)]

def R_of(l, g):
    return max(l + 2 * g + 2, 2 * l + g + 2)

if __name__ == '__main__':
    best = {}
    for g in range(2, 8):
        for l in range(1, 16):
            n = len(code(l, g)) if l <= 14 else None
            if n is None: continue
            R = R_of(l, g)
            if n > best.get(R, (0,))[0]: best[R] = (n, l, g)
    print(' R | native n (l,g) | best native n at range <= R | baseline c=R-1 | upper bound 2^floor(R/2)')
    run = (0, None, None)
    for R in range(4, 31):
        if R in best and best[R][0] > run[0]: run = best[R]
        print(f'{R:2d} | {str(best.get(R, "-")):14s} | {run[0]:5d} (l={run[1]},g={run[2]}) | {R-1:3d} | {2**(R//2)}'
              + ('   <- native beats baseline' if run[0] > R - 1 else ''))
