# A uniform comparison on six consecutive qubits

**[Proved.]** Use the [neighbourhood and Hamiltonian (2)](README.md)
with $R$ large and $T\ge R^4$. Constants below are uniform for
all bonds in (1) synthesized by the stated contraction. On each
sufficiently long ring of $L=5N$ qubits put $m$ equal to the
number of starts where the first six-bit test fails **or** the
seven-bit string is a wrong join. Then $m=0$ exactly on encoded
rings. Use positive temperature $\theta$ to distinguish it from
the control $T$. For full qubit and parent traces,
$$
 5e^{-\epsilon L/\theta}\ \le\ Z_2/Z_h\ \le\
 e^{\epsilon L/\theta}
        [5+(1+C e^{-R^2/(3\theta)})^L-1],
                   \qquad \epsilon=C/R^2 .                       \tag{4}
$$
The ordered levels corresponding to five copies of parent
levels below $E_h+R^2/3$ agree up to $\epsilon L$ with
multiplicity, where $E_h$ is the parent minimum. Extra
levels stay above $E_h+R^2/3-\epsilon L$.

## Local form estimate

For each aligned segment of two data strings separated by 01,
retain the operator $\widehat h$ on these strings only if all
tests contributing to $m$ in a fixed large buffer pass. For
definiteness take radius 1000 around the start. Write $X$ for
this sum. Each clean run fixes a phase by its six-bit windows
with correct joins. The completely included words in that
phase may be freely varied. In particular retained terms
preserve the failure set and clean phases. A bounded-depth
local circuit $W$ changes any $k$-site interval by at most
$CkR/T$ in trace norm and satisfies
$$
 X+\tfrac12 K-\epsilon L
       \le WH_2W^\dagger\le X+\tfrac32 K+\epsilon L,\qquad
 K=T^2Q+T P+R^2D.                                                 \tag{5}
$$
Here and below the six-bit test checks membership in the full
good set, so the cheap pattern fails as well.

Let $A=\sqrt7 R(V+V^\dagger)+\Sigma(G+G^\dagger)$. Form $S$
from the directed terms of $A$ with no positive $Q$ test within
20 starts of their input window, divided by the **actual**
increase of $Q$, minus the adjoint. This is local by diagonality.
Only $Q$ is tested here, so the cheap pattern may be present.
Each increase is a positive integer. The $G$ target contains
a positive test and every new $w$ forces one too. Thus
$B=A+[S,Q]$ costs at most $C R Q$ in absolute quadratic form.
Both endpoints of every omitted move have a nearby positive
test. Use the [palindromic local rotations](../small_marker_order_20261219/ROTATIONS.md)
for $S/T$. This gives the marginal estimate by bounded depth.
Writing $H_b=R^2 N_v+\Sigma F$, the expansion is
$$
 \begin{aligned}
 WH_2W^\dagger={}&T^2Q+T(P+B)+H_b+[S,P]\\
               &+\tfrac12[S,A]+\tfrac12[S,B]
                 +T^{-1} C_3+O(LR^4/T^2).
 \end{aligned}                                                     \tag{6}
$$
The coefficients through order two agree with the exponential
of the summed generator. $C_3$ is a sum of bounded-support
terms of degree at most three in $R$. These claims follow by
Taylor expansion of each local term inside its bounded causal
cone. In particular the remainder is extensive and each site
is in boundedly many supports.

We give the power counting in (6) since a direct norm estimate
of the cubic coefficient would require a larger $T$.

* Every degree-three term in $C_3$ contains either one or
  three alignment moves, including adjoints, and otherwise
  diagonal factors. Indeed degree three requires three
  alignment generators on $Q$, two on the alignment part of
  $A$, or one on $N_v$. A directed alignment move increases
  the number of $w=11100$ by exactly one. No proper suffix
  of $w$ is its prefix and neither end of $w$ overlaps the
  opposite end of $v=11010$ at any positive length. Thus
  the degree-three terms have a positive $Q$ test near at
  least one endpoint. Their form cost is at most an arbitrarily
  small fixed fraction of $T^2Q$ plus $O(L R^6/T^4)$ by
  the two-entry inequality. Lower degrees here cost
  $O(L R^2/T)$ directly.
* In the bounded-order line of (6), entries with a nearby
  positive $Q$ test on one endpoint cost a small fraction of
  $T^2Q$ plus $O(LR^4/T^2)$, since their coefficients are
  $O(R^2)$. For locally $Q$-clean endpoints $[S,P]$ and
  $[S,B]$ vanish. The remaining commutator gives the
  negative return with the actual denominator. In either
  direction it is the cost of the common intermediate above
  its clean surroundings.
* Even when the cheap pattern is present, the two-alignment
  return between $Q$-clean endpoints is diagonal. Each output
  has a single new $w$, and removing it forces the inverse.
  Hence the $O(R^2)$ difference from $R^2D$ costs at most
  $C R^2P$, since it vanishes in a locally $P$-clean region
  by the seven-unit check. The mixed $O(R)$ terms vanish
  between endpoints both free of $Q,P$ by the mixed return
  check. With a cheap pattern at an endpoint they cost a
  small fraction of $T P$ plus $O(LR^2/T)$.
* The remaining entries have bounded coefficients. On
  neighbourhoods free of all failures at both endpoints they
  give $X$ by (3). Any difference costs a small fraction of
  $K$ plus $O(L/R^2)$ since $K\ge R^2 m$.

In these comparisons group the two orders of overlapping
moves at the same return, and direct and returning clean entries
at the same link. Disjoint local commutators vanish. Only a
fixed enlargement is required for the endpoint tests, including
both supports and all windows intersecting them. At clean
endpoints a common unchanged six-bit factor in this enlargement
fixes the same alignment. Thus the fixed-ring return arguments
apply locally. For each exceptional entry of modulus $d$
with a defect of price $p$ at one endpoint, the form cost
is bounded by $\alpha p$ there and $d^2/(\alpha p)$ on
the other. Choose $\alpha$ small enough to sum the bounded
number of charges to each failure. All listed extensive
remainders are $O(L/R^2)$ for $T\ge R^4$, and the two
relative costs $C T R Q$ and $C R^2 P$ are absorbed at
large $R$. This proves (5).

## Defective classes

Cut the ring at failures as in the [word simulation trace
argument](../qubit_seven_20261219/LOCAL.md#traces-and-ordered-levels).
For fixed $m>0$ starts, each run of successes has a single
phase. The retained bonds give open chains in those phases
with all but $O(m)$ qubits covered by full words. Fixing the
phases and all outside bits costs at most $C^m$ choices.
Within each class restore the missing sites of the parent
and join its open chains. This changes the energy by at most
$C m$ on the enlarged space, because $\|\widehat h\|$ is
uniformly bounded. Restricting by compression only raises
ordered eigenvalues. On $m=0$, $X$ gives the five copies
exactly. Since $R^2m/2-Cm\ge R^2m/3$ at large $R$, summing
the binomial majorant and using ordered eigenvalue comparison
on (5) gives (4) and the level assertion.

In particular per physical qubit, including at zero temperature,
$$
        |f_2(\theta)-f_h(\theta)/5|
                \le C/R^2+C\theta e^{-R^2/(3\theta)} .              \tag{7}
$$
Multiplying (2) by a positive energy scale $b$ multiplies all
energy errors by $b$ and replaces $\theta$ by $\theta/b$
in the exponent.

Codex GPT-6, 2026-12-20. No independent review.
This argument uses the [exact local checks](local.py)
of the fixed-ring construction.
