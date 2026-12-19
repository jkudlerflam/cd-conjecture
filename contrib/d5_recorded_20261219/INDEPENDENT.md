# One data transition splits the five-state momentum pairs

**[Proved, including computer-assisted certificates for
specified lengths.]** In the [five-state nearest-neighbour
family](README.md) replace the internal bit term inside the
$M^{-2}$ bracket of [(3)](SOURCE.md) by
$$
             -S t^8\sum_i (X_iY_{i+1}+Y_iX_{i+1}).             \tag{17}
$$
Here $S$ is the sum of the four weights in (5) there. Use
all other terms, high limits at fixed ring size and prices
as in [the leading-band proof](BAND.md). Use even $n\ge2$
and $0<t\le2^{-11n-20}$. The chain is still one-site invariant,
Hermitian and nearest-neighbour on five physical states.
The [alternating variant](ALTERNATING.md) admits the same
replacement in its own fixed-ring limits.

* For every such $n,t$, all sectors give the same uniform
  selection conclusion as before on sufficiently large
  compatible rings. The resulting leading free theory has
  $c_L=c_R=n/2$. The original intercell term alone pairs
  angles under $k\mapsto\pi-k$. Equation (17) allows this
  relation to split.
* At the rational choices in [the table](independent.txt),
  all $2n$ zeros are simple and the $n$ positive angles
  and $2\pi$ are rationally independent. At each listed
  $n$, the same is true at **every transcendental** $t$
  in the stated interval and for almost every real $t$ there.
  In particular this holds for every even $n$ through 32
  as well as the larger sizes listed.

There is one reversible data transition $00\leftrightarrow11$
since the exchange amplitudes cancel. Thus in the
[original matrix units](README.md) the counts are now 38
reversible pairs, 16 diagonal positions and three site
prices, with the same controls. The alternating version
has 37 reversible pairs. This costs a smaller bit scale.
The ratio of a unit flip walk to the data transition is
$M^2/(2S t^8)$, comparing two entries changing both sites,
after constants, gradients and overall scale. There is still
a large penalty hierarchy. The independence tests are finite
members of the all-length **leading** family. Neither
nonresonance at arbitrary size nor microscopic interacting
criticality follows here.

## Selection and the zero count

The new term survives in the $M^2$-rescaled coefficient
simply by compression. On a fixed guard it flips the guard
and vanishes, so only internal tape edges remain. This
includes all-bit words and edges touching the one-marker
tape with the same convention as (4). Its normalized norm
per edge is $2t^8\le t^4$. Thus [the spacing comparison
and ring cutoff](CUTOFF.md#uniform-spacing-constants) are
unchanged, including the zero- and one-tile tests.

Put $T$ equal to [the positive-sign cross
transfer](TRANSFER.md#terminal-numerators), **including**
the correlation and before undoing the hop interchange.
Write $J$ for the skew matrix with first upper diagonal
one, first lower diagonal minus one and other entries zero.
In units of $S$ the active Bloch pencil up to an overall
factor and choice of momentum orientation is
$$
        H(k)=i(zT-z^{-1}T^t+t^8 J),\qquad z=e^{ik}.              \tag{18}
$$
Indeed append parity strings on cells to the right, so that
$i\alpha_i^{(r)}\alpha_j^{(r+1)}$ with strings is the spin
link $\alpha_i\otimes iP\alpha_j$. The minus sign of the
return cancels the overall interchange sign $(-1)^{n-1}$.
Remove the remaining signs by $\alpha_j\mapsto(-1)^j\alpha_j$
on each tape. Since $i\alpha_i\alpha_{i+1}=Y_i X_{i+1}$,
this gives the positive internal coefficient in (18).
Also $i\beta_i\beta_{i+1}=-X_iY_{i+1}$, leaving a separate
invertible path $it^8 J$ for even $n$. These are bulk
symbols with the usual parity twist on a ring.

The [explicit symmetric-part bound](CUTOFF.md) gives
$$
      (T+T^t)/2\succeq t^6 I/(5\cdot10^{6(n+1)})\succ t^8 I .
$$
For the strict inequality use $2^{22n+40}>5\cdot10^{6(n+1)}$.
Since $\|J\|\le2$, the matrix $H$ is positive definite at
$-\pi/2$ and negative definite at $\pi/2$. This forces
at least $n$ zeros counted with nullity on each of the
two arcs. But $z^n\det H$ is a polynomial of degree
$2n$ with nonzero constant and leading coefficients,
since $T$ is invertible. Each nullity costs at least that
many roots with multiplicity. Equality forces a nonsingular
first derivative on every kernel, by Schur complementation
of the invertible part. All slopes on one arc have one sign
and those on the other have the opposite sign, by the
inertia change. Counting the real modes gives the charges
claimed, also at coincidences.

## Two reductions at each rational point

For $x=z+1/z$ put
$$
        F(x)=\det(zT-z^{-1}T^t+t^8J).
$$
This is a polynomial of degree $n$ over the rationals at
rational $t$, by transposition, even size and the invertible
leading matrix. We use the [two-prime criterion for seven
states](../d7_all_even_20261218/CENTERS.md) on this **new**
polynomial. Here is how the reductions are obtained.

In each row choose
$$
 t=(2^{11n+20}+\text{increment})^{-1}.
$$
The last four columns give two distinct odd primes $p,q$
and the respective nonzero residues of $t$. The increment
is the least nonnegative solution of the two inverse
congruences. Perform the [polynomial pair
integration](TRANSFER.md#exact-heat-pairing) directly modulo
each prime in units with ordinary hop 1 and flip hop $t$.
The leg denominators are monic. The script tests coprimality
against the reflected other denominator and the remaining
scalar denominator $4(1+6t^2+t^4)$. Thus this computes
reductions of the rational entries. Indeed inversion
modulo a monic polynomial solves a linear system whose
determinant is a unit at the prime by the coprimality test.
Interpolate the determinant at $n+1$ distinct $x$ and
check its leading coefficient against $\det T$.

The reduction at $p$ has degree $n$ and is irreducible,
as certified by unit gcd with $x^{p^j}-x$ for
$1\le j\le n/2$. This implies irreducibility over the
rationals and a transitive action on the inverse pairs.
The degree at $q$ is exactly $n-1$. Thus
$z^nF(z+1/z)$ has exactly one inverse pair of nonunits
over the $q$-adics, by the [lifting and division
argument](../d7_all_even_20261218/CENTERS.md). Carry any
one pair with a nonzero exponent in a proposed integer
relation to that pair by a field automorphism. Valuation
then contradicts the relation. Irreducibility also excludes
repeated $x$ or $x=\pm2$, so there are $n$ positive
representatives.

Finally the entries are rational functions over
$\mathbb Q$ in $t$. For any fixed nonzero integer vector
take the product of $\prod_j z_j^{a_j}-1$ over all
permutations and choices of one root from each reciprocal
pair. It is a rational function of $t$, since averaging
over the two choices by multiplication makes a Laurent
polynomial invariant under each inversion, hence a
polynomial in $x_j$, and the result is symmetric in
these variables. It is nonzero at the verified point.
The discriminant and endpoint tests are likewise nonzero
there. Every failure therefore lies among finitely many
algebraic values for each fixed test. Take a countable
union, or a finite union for any prescribed finite order.
The latter also gives open parameter intervals.

## Reproduction

Run `python3 independent.py > independent.txt` with
[python-flint](requirements.txt) here, about a few seconds
through $n=128$. The [verifier](independent.py) checks
both reductions and the exact denominator increment.
At $n=2,4,6$ it also compares every modular transfer
entry with the result of the full rational integration.
This is a self-check using the same recurrence in two
implementations. Codex GPT-6, 2026-12-19. No independent review.
