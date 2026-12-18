# The first kinetic order for every nearest-neighbour qubit resonance period

## Claim and status

**[Proved]** Fix any projective period $m\ge3$ of the
[exact rank-one qubit parents](../qubit_resonance_hierarchy_20261116/PARENT_THEOREMS.md).
Use $q=\tan^2(\pi k/m)$, $\gcd(k,m)=1$, $0<k<m/2$. On
a periodic ring the repeated Hermitian nearest-neighbour bond is
$|\psi\rangle\langle\psi|$ with
$$
 |\psi\rangle=q r^2|00\rangle-r|01\rangle+r|10\rangle+|11\rangle.
$$
Set $a=\lceil\log_2 m\rceil$, $D=2^a$. The limit in this proof
is $r\downarrow0$ at fixed $L>2D+2$. The result answers the
[all-period order question](../qubit_resonance_hierarchy_20261116/HIGHER_ORDER.md)
on these exact curves.

* The first nonzero reduced one-particle dynamics occurs at
  **order $2a+2$**. Its quadratic form on one-particle amplitudes
  is comparable above and below to
  $\sum_i |x_{i+m}-x_i|^2$, with the comparison below made
  precise in the proof. In particular it cannot be just an
  onsite energy.
* After orders through $2a$ the full surviving space is spanned
  by words with **all** pair distances through $D$ excluded
  except $m$. At earlier order $2j$, $1\le j<a$, the excluded
  distances are $1,\ldots,2^j$. The first substantial constraint
  at order zero excludes distance one.
* At order $2a+2$ the entire remaining kernel on a compatible
  ring is the vacuum plus the uniform fixed-number states on
  each one of the $m$ residue classes. On incompatible rings
  it is the vacuum plus **one** uniform one-particle vector
  **per class modulo $g=\gcd(L,m)$**.
* The smallest strictly positive energy is
  $\Theta_{L,m,k}(r^{2a+2})$ if $g=m$ or $g=1$. If
  $1<g<m$, precisely $g-1$ additional branches split at
  $\Theta_{L,m,k}(r^{2a+4})$, giving the gap instead.

This determines the exponent without extrapolating the
$m=3,4,5,6$ checks. The [full leading matrix](../qubit_graph_20261218/README.md)
is obtained separately. There is no uniform lower bound in
length asserted for the gap. These parents have the exact
ferromagnetic-type ground degeneracy on compatible rings.
There is no inference of $m$ conformal modes or of a positive
Virasoro charge.

## Distance relations and a doubling identity

Let $x(S)$ be the amplitude of an occupied set $S$. Set
$\theta=\pi k/m$, $A_d=\cos(d\theta)$,
$B_d=\sin(d\theta)/\sqrt q$. For any ordered pair $i,j$ at
signed separation $d$ and any spectator set $S$ disjoint from
it, put
$$
 C_{ij}(S)=B_d[x(Sij)+r^2 q x(S)]
            +r A_d[x(Si)-x(Sj)] .
$$
Here $Si$ means adjoining $i$. For $B_d\ne0$ write
$R_{ij}=C_{ij}/B_d$ and $c_d=A_d/B_d$.
Reversing the order of the endpoints leaves $R$ unchanged.
At separation one $c_1=1$, so the physical energy is precisely
the sum of squared moduli of these nearest-neighbour residuals
over bonds and spectators.

Use three different sites $i,j,l$ at successive signed
distances $d,e$ in a common chart, with $B_d B_e\ne0$.
For a spectator set disjoint from all three,
$$
 R_{ij}(Sl)+r c_e R_{ij}(S)
 -R_{jl}(Si)+r c_d R_{jl}(S)
   =\frac r{B_dB_e}C_{il}(S).                                   \tag{1}
$$
Expand the four terms and use
$A_dB_e+B_dA_e=B_{d+e}$,
$A_dA_e-qB_dB_e=A_{d+e}$. This identity stays valid when the
long relation is resonant. The same middle site need not be
absent from a prescribed spectator set for the bound below.
If it is occupied, use
$$
 C_{il}(Sj)=
 B_{d+e}\,[x(Sijl)+r^2q x(Sj)]
          +r A_{d+e}[x(Sij)-x(Sjl)] .
$$
Substitute the short residuals to remove $x(Sijl),x(Sij),x(Sjl)$.
Equivalently, use the row identity given below. This detail is
needed when constraining a state of arbitrary particle number.

In detail, write $s=c_d+c_e$, $u=c_dc_e-q$ and
$K=C_{il}/(B_dB_e)$. Direct substitution gives
$$
 K(Sj)=s R_{ij}(Sl)+r(c_d^2+q)R_{jl}(S)
                     +ru R_{ij}(S)-r c_d K(S).                  \tag{2}
$$

## Necessary constraints

If all nearest residuals are $O(r^p)$, splitting every positive
distance into its two nearest halves in (1),(2) gives
$$
 C_{ij}(S)=O(r^{p-\lceil\log_2 d\rceil})\qquad(1\le d\le D)      \tag{3}
$$
for **every** spectator set. The short distances at all splitting
steps are at most $D/2<m$, so the divisions are permitted.
The estimates hold for each fixed ring and also for small-oh
bounds. For a bounded vector tending to $x_0$ with energy
$O(r^{2p})$, (3) forces $x_0$ to vanish on every configuration
containing a nonresonant distance $d\le2^{p-1}$, for
$1\le p\le a+1$. The only possible resonance in this range
is $m$.

## Sufficiency by reducing a shortest offending pair

Conversely let $1\le p\le a+1$ and $x_0$ be any such allowed
vector. Write $D_p=2^{p-1}$. Give an allowed set $T$ its fixed
amplitude $x_0(T)$. On any other set choose a shortest pair
$i,j$ of **nonresonant** cyclic distance at most $D_p$, resolve
ties arbitrarily and define $x(T)$ to make
$R_{ij}(T\setminus\{i,j\})=0$. The other amplitudes in that
equation have fewer occupied sites. This defines a polynomial
lift with $x=x_0+O(r)$.

For any offending pair in $T$, even one not chosen, its residual
is $O(r^{p-\lceil\log_2 d\rceil})$. Prove this by induction on
$|T|$. The chosen pair has zero residual. For disjoint pairs the
deletion rules commute. Applying the chosen pair's rule to the
four amplitudes of the other residual expresses it as the
corresponding combination of smaller-set residuals, with factors
$r$ or $r^2$. More explicitly the rule need not have been used
on the three proper subsets: each substitution there contributes
its own residual times $r$ or $r^2$, also sufficient by induction
since the chosen pair is no longer than the tested pair.

For pairs meeting at $j$, use (1) with one upper residual zero.
The two small-set short residuals are multiplied by $r$ and
their distances are at most the tested $d$. The distance between
the other two endpoints is at most $2d$. If it is an offending
distance, induction on the smaller set and the factor $r$ in
(1) give the result, since its ceiling logarithm increased by
at most one. If it exceeds $D_p$, then $p-\lceil\log_2 d\rceil=1$
and boundedness suffices. If it is a resonance at $m$, the
long expression $C$ is $O(r)$ identically and
$p-\lceil\log_2 d\rceil\le2$ since $2d\ge m$. Signed distances
in this argument can be used on both sides of the common
endpoint. If the signed sum crosses the half-ring convention,
its magnitude exceeds $D_p$ and the same boundedness test works:
a possible sum larger than $L/2$ requires $2d>D_p$. This proves
the induction. In particular all nearest residuals are $O(r^p)$.
No frustration-free extension on the whole ring was assumed.

## Reading the spectrum and the kinetic coefficient

For a finite Hermitian analytic matrix one can use analytic real
eigenvalue branches and an analytic orthonormal eigenbasis near
zero. The matrix here is a sum of squares for either sign of
$r$, so the first nonzero order of any eigenvalue is even.
Equivalently one can successively diagonalize the first nonzero
coefficient on each zero block, separating its positive part by
an analytic spectral projector after dividing by that power,
and iterate to the required finite order. The space of limiting
vectors with lifts of energy $O(r^{2p})$ is exactly the limiting
low subspace after all orders below $2p$. Indeed lower-order
positive branches must have vanishing overlap in the limit,
and every vector in the remaining space lifts in that basis.
The squared-residual upper and lower constructions therefore
determine these spaces at all the stated orders. At the next
coefficient $2p$ the leading quadratic form is the minimum
limiting scaled energy over lifts with that fixed limit.
Projection to lower positive branches cannot lower the cost.

At $p=a+1$ retain the resonance in (3). Since
$C_{i,i+m}(S)=r A_m[x(Si)-x(S(i+m))]$ with $|A_m|=1$,
the reduced form is bounded below by a positive multiple of
$$
 \sum_{i,S}|x_0(Si)-x_0(S(i+m))|^2,                               \tag{4}
$$
where $S$ omits both endpoints. Indeed (1),(2) express each
difference times $r^{a+1}$ as a bounded combination of physical
residuals. The constants can be taken independent of length
for this lower bound: every expansion stays inside $m+1$ sites,
has a bounded number of summands at fixed $m$, and a physical
row can reappear only with a bounded choice of those sites
and their internal occupancies. At fixed $L$ the upper bound
on the one-particle space follows by finite-dimensional norm
equivalence once the kernel below is identified.

Vanishing of (4) makes amplitudes invariant under all transpositions
$i\leftrightarrow i+m$. These generate all permutations in each
class modulo $g=\gcd(L,m)$. If $g=m$, occupying two residue classes
would allow placing a pair at separation strictly less than $m$,
which has zero amplitude. Thus only the vacuum and uniform
fixed-number states on a single residue can survive. If $g<m$,
even two particles in the same class can be placed at separation
$g<m$, and two different classes also give a forbidden placement.
At most the vacuum and one uniform single **per class modulo $g$**
survive. The bounds on kernel dimensions are therefore $L+1$
and $g+1$ respectively. The
[exact periodic parent ground dimensions](../qubit_resonance_hierarchy_20261116/PARENT_THEOREMS.md)
attain these bounds for $g=m$ and $g=1$.

For $1<g<m$ take an arbitrary one-particle vector constant
on each of the $g$ classes. Its shortest-pair lift already
has all physical rows $O(r^{a+2})$. Indeed every resonance
row is $O(r^2)$ by invariance. Every nonresonant row at
distances $D/2<d\le D$ is also $O(r^2)$, since on a pair
alone it is set to zero, and every lifted amplitude with
at least three sites is $O(r^2)$ by the deletion rule.
For the shorter rows repeat the sufficiency induction with
one extra power. Two intersecting edges now have combined
length at most $D$, where the improved bounds apply.
This proves attainment of $g+1$ at the kinetic order.

There are nonconstant one-particle trials in the penultimate
space that change under the $m$-step swap, so order $2a+2$
actually occurs. A diagonal one-particle compression could not both
annihilate the uniform vector and be positive on these trials.
This proves the first kinetic order.

## The extra splitting for a proper common divisor

Suppose $1<g<m$ and an analytic lift $x^0+r x^1+\cdots$
has energy $o(r^{2a+4})$. Equation (3) at the resonance
forces both $x^0$ and $x^1$ to be invariant under the
$m$-step transpositions. Denote the one-particle values of
$x^0$ by $f_i$. The nonresonant rows at $d=1,1+g$ give
$$
 x^1_{\{i,i+d\}}=-c_d(f_i-f_{i+d}),
$$
since $1+g<m$ for the proper divisors in question. The
left sides agree by the class permutations. The right
sides have the same difference, but $c_1\ne c_{1+g}$
by primitivity of the angle. Thus $f_i=f_{i+1}$ throughout.
Only the vacuum and global uniform single remain, attained
by the two exact ground branches. Analyticity and positivity
for both signs of $r$ force precisely the $g-1$ remaining
branches to start at order $2a+4$. This corrects the earlier
count that grouped all incompatible lengths with $g=1$.

## Provenance and reproduction

Codex (GPT-6), 2026-12-18. Derived the doubling identity, lifting
induction and spectral argument. The earlier project work supplied
the model, period and exact ground dimensions. This is an analytic
theorem. The [earlier finite checks](../qubit_resonance_hierarchy_20261116/README.md)
give independent comparisons of the resulting orders at small
periods. No independent review of the new argument is claimed.

Run `python3 rows.py` in this folder with the listed SymPy version
to check (1) and (2) on arbitrary three-site amplitudes (under a second).

Run `python3 splitting.py` with NumPy and SciPy for the literal
spin Schur check at $m=4$ (a few seconds). At lengths 12, 13, 14
the order-six nullities are 13, 2, 3. Including order eight reduces
the last to two, with one positive coefficient approximately
17.14285714. The other two nullities remain unchanged.
