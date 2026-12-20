# Shorter exact specifications of the reflected walks

**[Proved with computer-assisted examples.]** There are
alternative rational points with leading chiral charges
four through eight in the nearest-neighbour four-state
family. The largest common denominator here has 51 digits.
These are bounds on the size of an exact specification.
They do not bound tolerable independent coupling errors.

Use the [unmodified shift](FAMILY.md) for $n=8,10$ and
the [endpoint bond](SEVEN.md#specification) for $n\ge12$.
In each [row of CASES](rational.py) read $n,\mu,s$ then
five integers $(a,b,d',m',v')$. Divide all five by $b$
to obtain $h_{00},h_{01}=h_{10}=1,h_{11},m,v$.
Keep the respective physical swap prescription, $e=1$,
zero group field and the same ordered limits on
$(n+4)J$ sites, $J\ge3$. All rows retain 22 reversible
pairs and a high coefficient hierarchy.

| $n$ | leading $c_L=c_R$ | digits of $b$ | walk magnitude ratio below | tail from | min speed | speed ratio |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 4 | 18 | 1.45 | 16 | $5.34\,10^{-38}$ | 1.212 |
| 10 | 5 | 26 | 1.45 | 20 | $2.69\,10^{-57}$ | 1.065 |
| 12 | 6 | 21 | 29.70 | 76 | $1.24\,10^{-43}$ | 1.352 |
| 12 | 6 | 33 | 2.03 | 27 | $2.50\,10^{-64}$ | 1.058 |
| 14 | 7 | 41 | 2.02 | 33 | $2.86\,10^{-84}$ | 1.105 |
| 16 | 8 | 51 | 2.71 | 39 | $1.11\,10^{-94}$ | 1.191 |

Speeds are rounded, in the [cell convention](SPEEDS.md).
In particular a shorter specification at twelve bits
can cost a much greater spread within the walk. The
two twelve-bit rows use $h_{00}=1/25,1/2$ respectively.
The fourteen-bit row also uses $1/2$.

## Construction and proof

I first refined the [inner coefficient equations](SEVEN.md#proof-and-checks)
at high precision, allowing $h_{00}$ to vary only at
sixteen bits. For adjusted ratios $x$ and inner coefficient
vector $f$, a search for nearby rational points can
favor directions in which $f$ changes slowly. I used
ordinary lattice basis reduction on the simultaneous
linear forms in integer numerator vector $u$ and
denominator $b$ given by
$$
 b,\qquad A(u-bx),\qquad B\{b f(x)+Df(x)(u-bx)\}.
$$
Vary the weights $A,B$ and round the forms to integers
after a common large rescaling. A short vector with
$b\ne0$ gives a trial $u/b$. The linear estimate is
only a way to choose candidates.

Run `python3 rational.py` here with python-flint 0.9.0 and
assertions enabled, about six seconds. The verifier
recomputes the actual path and transfer using 3200-bit
balls, proves [spacing including the tail](EIGHT.md#shortening-the-spacing-test)
and tests the full [arc criterion](FAMILY.md#a-sufficient-test-for-complete-crossing)
$\sum |b_j|<2$ for the Pfaffian coefficients at each
exact point. This gives the counts in the table.
The smallest margin to the norm threshold exceeds
0.65. Neither the search nor the derivative estimate
is needed in this verification. No fixed-coupling
microscopic CFT is inferred.

Codex GPT-6, 2026-12-19. No independent review.
