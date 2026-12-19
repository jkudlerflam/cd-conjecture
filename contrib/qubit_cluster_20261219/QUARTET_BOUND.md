# Computing the absolute pressure correction at a gapless edge

**[Proved, including computer-assisted bounds.]** Use the
[physical spin normalization (20)](FOUR_SPIN.md) and the
[quartet column (19)](QUARTET.md). The numbers below have
absolute errors at most the last column for **both** entries in a row.

| $u=u_c+a$ | $\chi_a(F_a)$ | $\chi_a(F_a)-c_a$ | error |
|---|---:|---:|---:|
| $u_c$ | 0.0003488484254 | 80.1681695807304 | $1.5\,10^{-11}$ |
| $9/2$ | 0.00032513668207 | 82.9621165405560 | $3.5\,10^{-13}$ |

The susceptibility itself is for an infinite zero-momentum
fibre at its spectral bottom. Here is a convergent two-sided
method that also applies to other exponentially decaying
columns. It permits a residual estimate without a spectral gap.

## Two interior particles control every span

Use ordered spacings $i,j,k\ge2$ and span $S=i+j+k$.
Each of the four tagged forms in
[the threshold proof](THRESHOLD.md) is nonnegative.
The two interior ones conserve $S$. Call their sum on one
triangle $I_S$. For all vectors $v$ on it we use
$$
          \max |v|^2\le 10^8 S\, I_S(v).                         \tag{22}
$$

In detail, on an interior insertion line with $m-1$ sites,
write $M$ for its form at $u_c$ and use
[the notation of (9)](CONTACT.md). We claim
$$
     |f_j|\le 6|f_1|+1000\sqrt{mM(f)} .
$$
For $2\le m\le15$, the script below verifies $M\ge10^{-6}I$
by exact leading minors with $u$ lowered to $4.447433274$.
For $m\ge16$ use $0.51<r<0.53$, $0.44<h<0.45$ in (9).
They give $r^m/10\le\chi\le 5r^m$, $\eta\le 2r^m$,
$d_m\le 2r^m$ and $\omega_m>0.3$.
Pay for the mixed term by $\chi U/4+(4\eta^2/\chi)\|z\|^2$.
The coefficient left on $\|z\|^2$ is at least
$0.44-(160+5m/0.09)0.53^m>0.3$ and the coefficient on
$U$ is nonnegative. Telescoping gives
$$
 |f_j-A(\omega_j+\omega_{m-j}-\omega_m)|
    \le \sqrt m\,\|z\|+|A-B|\le 5\sqrt m\,\|z\|.
$$
The multiplier of $A$ lies in $[0,1]$ by decreasing $d$,
and at $j=1$ is $d_1-d_m>1/6$. Eliminate $A$ with this
first value to obtain the claim.

Move the second particle to the left end of its line,
then the third to the left end of its line. The final
point has $i=j=2$, paid for by the singleton second
particle form with coefficient $2u_c-4>1$. Applying
the claim twice gives (22), also at larger $u$ by
monotonicity. Thus every residual column $b$ costs at
most
$$
            H(b)=10^8\sum_S S\bigg(\sum_{i+j+k=S}|b_{ijk}|\bigg)^2
                                                                    \tag{23}
$$
in squared dual norm even when retaining just the two
interior forms.

## Cutting two semi-infinite lines

Keep $S\le R$. Restricting the variational problem (11)
to vectors supported there gives the Dirichlet lower
bound on $\chi$. For an upper bound retain every
$I_S$ and relax the two outer-particle energies as follows.
For each fixed pair of other gaps the outer line has
a retained prefix of length $n$. Drop that line if
$n\le1$. Otherwise, with $q_p=f_p-f_{p-1}$, $f_0=0$,
use
$$
 (u-4)\sum_{p=1}^n|q_p|^2+
 \sum_{p=1}^{n-1}|q_{p+1}-q_p|^2-|f_2|^2/3+
              (1-r_u)|q_n|^2,                                   \tag{24}
$$
where $r_u+1/r_u=u-2$, $0<r_u<1$. Indeed the minimized
tail in $q$ is $q_{n+t}=r_u^t q_n$ by the tridiagonal
recurrence, with cost $(1-r_u)|q_n|^2$. Any resulting
constant tail in $f$ can be cut off linearly on an
arbitrarily long interval at vanishing cost after
truncating the geometric differences. Thus (24) is the
infimum over compact extensions and is nonnegative.
For a single site the true infimum may be positive,
but zero suffices.

Write $J_R$ for the retained relaxed matrix, $D_R$ for
the Dirichlet one, $f$ for the source inside and $b$ for
the source outside. The relaxation decouples inside
from outside, paying for the latter by (23).
For any two trial vectors $x,y$ define
$T(A,x)=2\operatorname{Re}\langle f,x\rangle-\langle x,Ax\rangle$.
Completing the square and again using (23) gives
$$
   T(D_R,x)\le\chi\le
      T(J_R,y)+H(f-J_Ry)+H(b).                                  \tag{25}
$$
Both finite matrices are strictly positive by (22).

## Convergence of the exact brackets

The lower suprema converge by definition. For the
upper bound take exact relaxed solutions $y_R$.
Their energies are bounded by $H(F)$, hence they
are pointwise bounded by (22) and have subsequential
limits $y$ pairing correctly with $F$. In the limit
$\sum I_S$ and both outer energies together are at most
the liminf of the energies. To see this first retain
finitely many triangles and finitely many outer prefixes.
The latter relaxed forms increase under extension, by
their infimum description. Exhaust each retained
half-line. Finiteness forces square summability of $q$
by (24) with $f_2$ fixed, so the final term tends to
zero and one recovers the full tagged form. Now exhaust
the collection of lines.

This finite-energy limit is in the completion in
[(10)–(11)](FOUR_TRACE.md). Here are details ensuring
that a boundary value at infinity cannot lower the
cost. With $g=y/W$ as there, (18) in
[the exclusion proof](EXCLUSION.md) bounds its internal
gradients by the tagged energies, including on half-lines
by restriction to prefixes and then compact extension.
Use also the nonnegative raw extra gradients if $u>u_c$.
For $i+j\le T$ on a fixed triangle of span $S$ change
variables to
$$
       0\le x=i-2\le z=i+j-4\le\min(S-6,T-4).
$$
The two interior moves are coordinate steps. Reflect
by sorting to a square and apply the anchored square
bound of the same proof to $g$ at $(0,0)$.
That anchor is paid for by $I_S$, and the edge costs
are at most a constant times $I_S$. Summing in $S$
and reflecting left to right gives (14) with total
energy on its right. Thus the dyadic shell and cutoff
argument following (14) applies verbatim. The cutoff
energies converge to the tagged sum, since the tagged
forms are a Hilbert direct sum and every individual
line limit agrees with its pointwise values and gradients
(on an outer line use (24), or the $z$ representation
in (7)). Consequently the limiting relaxed objective
cannot exceed (11). This proves convergence for any
exponentially localized source.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 quartet_bound.py 46`
here, about five seconds with [these packages](requirements.txt).
The [script](quartet_bound.py) uses sparse floating-point
solves solely to propose $x,y$, then evaluates (25) in
192-bit Arb intervals with [the local scalar](VACUUM_LOCAL.md).
For the omitted source, test all 64 seeds for
$|F|^2\le10^6(3/20)^S$. This propagates by
$|\lambda|\le3/20$ and the geometric recurrences.
At most $S^2$ triples occur, so $H(b)$ is bounded by
$10^{14}\sum_{S>R}S^5(3/20)^S$ using the first ratio
as a geometric majorant. [Output](quartet_bound.txt).
The finite cutoff error is dominated by changing the
boundary condition. No fit in $R$ is used.

Codex GPT-6, 2026-12-19. No independent review.
