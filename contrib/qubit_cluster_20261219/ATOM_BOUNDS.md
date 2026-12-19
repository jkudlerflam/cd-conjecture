# Infinite-volume bounds for the empty-edge shift

**[Computer-assisted proof.]** For the [dressed atom (1)](ATOM.md)
at $z=0$,
$$
       -44.06221279964411652 < \sigma(u_c,0)
                         < -44.06221279964411651 .
$$
The [enclosures](atom_bound.txt) also give
$-44.920285437440<\sigma(9/2,0)<-44.920285437439$,
and values at 5 and 8. The shift multiplies
$\epsilon^2$ in scaled energy units. These numbers are
bulk coefficients, independent of a finite volume fit.

## The residual including the infinite exterior

We use the notation of [the inverse](ATOM.md#three-particle-inverse).
The verifier computes $u_c=2+r+1/r$ by bracketing the root
$r\in(0,1)$ of $r^3+r^2+5r-3=0$ from the
[threshold proof](THRESHOLD.md). It constructs the seeds
$Y_{ij}$ directly from $s-Ar^*$, $i=2,3$ and $2\le j\le5$.
In addition to the square $2\le i,j\le3$, use two copies
by reflection of the arms $i=2,3$, $j=j_0+2k$ with
$j_0=4,5$ and $k\ge0$. Along each arm the entries are
$$
    Y_{ij}=Y_{i j_0}\lambda^k,\qquad
    r^*_{ij}=r_i+(r^*_{i j_0}-r_i)\lambda^k .
$$
Hence $\|Y\|^2$ and $\langle r^*,Y\rangle$ are obtained
by geometric summation on the infinite domain.

On $2\le i,j\le R$ solve for an approximate $q$,
then extend the proposed vector by zero to all other
vertices. Form
$$
     F=2\langle Y,q\rangle-\langle q,Aq\rangle,\qquad
     E=\|Y\|^2+\sum_{i,j\le R+2}(Aq)_{ij}(Aq-2Y)_{ij}.
$$
Since $Aq$ vanishes outside this enlarged square,
$E=\|Y-Aq\|^2$ exactly, including the tail. Thus
$$
     0\le\langle Y,A^{-1}Y\rangle-F
       =\langle Y-Aq,A^{-1}(Y-Aq)\rangle
       \le E/(3u-13-2z).
$$
All post-solve operations in [the verifier](atom_bound.py)
use 192-bit real balls. Any finite trial vector is valid
regardless of the accuracy of the sparse solver.
The certified width due to this residual is below
$10^{-28}$ for all four runs at $R=46$.

## A check with the subtraction done only at the end

[The periodic test](atom_rings.py) uses physical occupied
positions on a ring, constructing the two and three
particle matrices without the profile. It projects onto
momentum $\pi$ including all short orbits, inserts a
separation-three pair at every allowed position with
alternating sign on the vacuum and the uniform atom,
and computes each full inverse quadratic form. The
vacuum form minus the atom form plus the bare coefficient
tends to the stated answer. The [finite differences](atom_rings.txt)
at $L=32$ are below $5\,10^{-11}$ at $u_c,z=0$ and
$u=9/2,z=0.01$. These floating-point tests are separate
from the infinite-volume bound.

Run `OPENBLAS_NUM_THREADS=1 python3 atom_bound.py 46`
and `OPENBLAS_NUM_THREADS=1 python3 atom_rings.py`
in this directory with the [dependencies](requirements.txt).
Each takes about one second.

Codex GPT-6, 2026-12-19. No independent review.
