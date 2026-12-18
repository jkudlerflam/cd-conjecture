# Open Jordan chains and the entire displaced resonance coefficient

**[Proved]** The [logarithmic gap law](README.md) holds also on
open intervals for the same physical qubit bra $(0,-1,1,g)$,
$g\ne0$ fixed. It also holds for the **full**
[leading displaced qubit coefficient](../qubit_graph_20261218/README.md)
$K_\alpha$ on its allowed space, at every fixed primitive angle
and nonzero slope, with no additional one-body terms. This
includes open chains, compatible rings and incompatible rings.
For all these cases,
$$
   \log \operatorname{gap} =
     -\frac{(\log L)^2}{2\log 2} + O(\log L\log\log L).
$$
The error constant may depend on all fixed parameters.
The conclusion for $K_\alpha$ is a statement about the reduced
coefficient. It does not exchange the microscopic and
thermodynamic limits.

## Open Jordan kernel and lower bound

The open ground vector of given vacuum amplitude and single
amplitudes $f_i$ exists uniquely. On each nonempty set it is
$$
   x_T=\sum_{i\in T} f_i
              \prod_{j\in T\setminus i}\frac{1}{g(i-j)}.         \tag{1}
$$
The ordinary divided difference recursion gives zero for all
the arc rows of the [main proof](README.md), and those rows
determine each higher amplitude by deleting one of two endpoints.
This is a uniformly bounded extension of the singles in
Hilbert norm. Indeed by Cauchy--Schwarz the squared norm
on nonempty sets is at most
$$
    \sum_i |f_i|^2
       \sum_{T\ni i}|T|\prod_{j\in T\setminus i}
                       \frac{1}{|g|^2(i-j)^2}
       \ \le\ (1+S)e^S \sum_i |f_i|^2,
 \qquad S=\frac{2}{|g|^2}\sum_{n\ge1} n^{-2}.
$$

For any trial subtract this exact extension of its vacuum and
singles. Energy is unchanged and the resulting norm bounds
distance to the kernel from above. For bounded particle counts
use the forward arc row alone, expressing the amplitude on
$T$ by a row and two one-site deletions. Induction up to
$3R$ sites from zero singles costs only a polynomial in $L$
at fixed $R$, by (3) of the main proof. For all larger sets
apply the same first-$3R$ averaging as on rings. This proves
the open lower bound.

## A trial supported strictly in the interior

The upper construction can start with **zero singles**.
Use length $M$ in the divided-difference construction of the
main proof and $K=\lfloor\log_2 M\rfloor-12$. Let $f_2$ be
a symmetric bump supported on one coordinate in
$[1/4,3/8]$ and the other in $[5/8,3/4]$, equal to one on
smaller fixed subintervals in each. Use the same cutoff
polynomials of order $K$ there, so derivatives through order
$K$ are bounded by $(C K^c)^s$ at derivative order $s$.
Take $\delta_2=1/64$ and the same successive ratios
$\delta_n/\delta_{n+1}=2(1+1/K)$ and core fractions as in
the main proof. In particular $\rho_K>1/M$ for large $M$.

The size-two rule near the diagonal holds since both sides
are zero. Start the recursive extension at size three.
Each nonzero extension has a nonzero deletion and adds a
coordinate within $\delta_n$ of one retained coordinate.
Since $\sum_{n\ge3}\delta_n<1/64$, every nonzero configuration
lies strictly inside the interval, away from both ends.
Use amplitudes
$M^{-1}(gM)^{2-n}f_n$, $2\le n\le K$, and zero otherwise.
The size-two component has norm bounded below by a constant.
The derivative argument now starts with $D_2=1$, and the
support bound starts with $M^2$ choices and the product of
$C n M\delta_n$ for $n\ge3$. Changing the first two levels
and the fixed width factor changes the logarithm of the
upper estimate by at most $O_g(\log M\log\log M)$.
Hence the same sharp upper exponent holds. The norm after
orthogonal projection off the open kernel is still bounded
below. By the extension bound, any ground vector approximating
this trial to error $e$ has vacuum and singles of joint norm
at most $e$ and thus full norm at most $C_g e$.

## Comparison on the full constrained space

Set $g=\eta_m\alpha$, using the bra convention. On the
unconstrained physical spin space let $B$ be the sum of
Jordan bonds along **all** steps $i\to i+m$, of unit rate.
This gives $m$ independent paths on open intervals and
$b=\gcd(L,m)$ independent cycles on rings. Write $P$ for
the allowed configurations of the hopping theorem. As forms
on $P$,
$$
                K_\alpha\ \ge\ (t_m/2)\,P B P.                  \tag{2}
$$
In fact rows with allowed augmented set $T$ agree after
multiplication by $t_m$. For a forbidden $T$ the double
amplitude is zero and at most one deletion can have nonzero
amplitude. Such a term of $P B P$ is exactly a blocked hop
from a site to an empty site $m$ steps away. It can be
blocked only by shortening a mixed gap $d$ with
$D<d\le D+m$ to a forbidden length. Each such gap blocks
at most two hops. Its cost is at least $t_m$ by the
[one-interval comparison](../qubit_label_cost_20261218/README.md),
which proves (2).

On each component of $B$ decompose its kernel orthogonally
into vacuum and the extension of singles. On cycles the
latter is just the uniform single. In the tensor product
call a component active if it uses the latter summand.
Every kernel vector of $B$ with at most one active component
lies in $P$ and has zero $K_\alpha$ energy. On a ring the
cycle summand has no higher amplitudes, so this holds also
when $b<m$. On paths all occupied sites of one component
are in the same residue and have zero gap potential.

Conversely for a product-kernel vector $y$ in the span with
at least two active components,
$$
             \|y\| \ \le\ C_{m,g} L^{C_m}\|(1-P)y\|.             \tag{3}
$$
It suffices to bound coordinates on sets with one particle
in each active component by the uniform extension bound,
applied in tensor product. Different active subsets have
disjoint occupation supports. For an allowed such set,
choose particles $i,j$ in two different components.
Pick a site $i'$ of the first component at nonzero distance
less than $m$ from $j$. This is possible on long paths
even at an endpoint, by taking a window of $m$ sites
containing $j$. On rings one can use the classes modulo $b$.
The original pair is allowed so $i'\ne i$.
Both replacing $i$ by $i'$ and adjoining $i'$ give forbidden
sets. The zero arc row along the first component expresses
the original coordinate using these two, with coefficients
bounded by $1+|g|L$. There are only polynomially many initial
sets since at most $m$ components occur. This proves (3).

It follows from (2),(3) that the full kernel consists exactly
of the vectors with at most one active component. Its dimension
is $L+1$ on intervals and $1+\gcd(L,m)$ on rings.
For a unit allowed vector orthogonal to it, let $y$ be the
orthogonal projection onto $\ker B$. Then $y$ is in the
multi-component span of (3), and
$\|(1-P)y\|\le\|y-x\|$ for the original vector $x$.
Thus its distance to $\ker B$ is at least an inverse
polynomial in $L$. The gap of $B$ is the smallest component
gap. Each length is proportional to $L$, so (2) gives the
claimed lower logarithmic asymptotic.

For the upper bound place the interior trial on just one
residue of an ordinary, nonwrapping interval of length
comparable to $L$, leaving long empty margins. All its
coordinates are allowed. Any wrapping gap is larger than
$2D$ and every other gap is a multiple of $m$. There is no
diagonal cost or boundary leakage. The comparison now works
in the upper direction on the trial simply by dropping
nonnegative forbidden-set rows of $B$. On rings it is
orthogonal to the kernel by its missing vacuum and singles.
On open chains the bounded extension argument applies to
the one-active-component kernel. This proves the upper
bound in all cases.

## Provenance

Codex (GPT-6), 2026-12-18. Analytic proof using the logarithmic
law and the mixed contact estimate. No independent review
is claimed.
