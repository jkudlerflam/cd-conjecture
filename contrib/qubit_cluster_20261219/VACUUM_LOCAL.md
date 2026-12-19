# The local vacuum number through physical degree six

**[Computer-assisted proof.]** For the symmetric microscopic
[qubit](REDUCTION.md) take the basis, polynomial and scalar
$c(u,z)$ in [the pressure calculation](FOUR_SPIN.md#definition-of-the-scalar).
This scalar is a rational function of
$l=\lambda=(\mu+\sqrt{\mu^2-4})/2$ alone. The
[expanded rational function](vacuum_sum.txt) has denominator
$15l^2(1-l^2)^2(l+3)^4(1+l^2)$.
At $u_c,z=0$ it is approximately $-80.167820732305$.
This is the local part of the sixth-order vacuum energy.
The full subtraction also involves the four-body inverse.

## Penalty rotation entries

Put $y=-(\mu+6)/2$. In the positive-$B$ gauge of the
[quartet proof](QUARTET.md) the physical $T$ creates with
coefficient $-(-1)^j$ at $j,j+1$ and the physical hop
in $W$ is $x=-u/2$. In the scaled polynomial
$K+\epsilon B+\epsilon^2 C+\epsilon^3 F_3+\epsilon^4 F_4$
before the pair rotation, the [local computation](vacuum_local.py)
gives the following values.

* The vacuum entries per site of $C$ and $F_4$ are
  $c_0=4y+22/3$ and $f_4=-8y^2-412y/9-8084/135$.
* The vacuum-to-pair column of $F_3$, suppressing the
  alternating sign at the left particle, is
  $f(3)=-4y-277/27$, $f(5)=-17/45$, zero elsewhere.
* For $C-c_0L$ on two-particle states at momentum $\pi$,
  the odd-spacing block $Q$ has entries below and their
  transposes. All omitted entries in that block vanish.
$$
\begin{aligned}
 Q_{33}&=-230y/9-5845/108,& Q_{55}&=-28y-3709/60,\\
 Q_{dd}&=-28y-125/2\quad(d\ge7),&
 Q_{35}&=-2y-83/18,\\
 Q_{d,d+2}&=-2y-5\quad(d\ge5),&
 Q_{d,d+4}&=-7/4\quad(d\ge3).
\end{aligned}
$$
There is no $x$ dependence in this list. The contractions
below involve only the odd spacings.

Here are the exact enumeration and size justification.
Enumerate directed paths with $T$ steps of cost one and
diagonal or hopping $W$ steps of cost two. Fix a path with
visited penalty values $D_0,\ldots,D_m$. In lower triangular
matrix algebra initialize the diagonal to these values
and the first subdiagonal to ones. Entry $i,j$ has degree
the total cost from $j$ to $i$. At each degree $p$ take
the entries of that degree with $D_i\ne D_j$, divide
by $D_i-D_j$, and conjugate by the exponential of this
strictly triangular matrix. The entry $m,0$ after all
degrees is the weight on this path. Indeed multiplication
sums all cuts of the path into successive subpaths, and
commutation with the diagonal integer price and projection
to a given change both act entrywise. This implements
the full local commutator recursion, even on paths with
repeated vertices. Restore the product of transition
entries and the final factor two. For a vacuum start fix
the first pair at site zero and multiply by length, since
the alternating signs from the translated path and
possible pair output cancel. For a pair start fix the left
site at zero. Contract a pair output against its own
left sign. This gives the stated fibre normalization.

A connected coefficient or generator of degree $p\ge1$
has range at most $3p+1$ sites. Start each $T,W$ bond
on four sites, adjoining a diagonal spectator at each
end. This property of being diagonal on the two extreme
sites passes to products on overlapping intervals, and
taking penalty components needs no further sites since
the extreme occupations cannot change. Commutation with
$D$ likewise acts within that interval. Combining ranges
in any other nonzero commutator costs at most the sum
minus one. This proves the bound by induction.
Thus length 56 suffices. The vacuum terms are local
means, a created pair from $F_3$ has spacing at most
15, and in the neutral part of $C$ a substitution sees
both input particles only at distance at most 12.
For distances greater than 12 each active local term
after vacuum subtraction acts on one particle with the
other a spectator. The relative displacement is at most
12 and its coefficient is translation invariant in
this gauge at even degree. Hence the row at 15 supplies
every displacement for the remaining odd rows. The
calculation through 15 uses output spacings at most
27, strictly below half the circumference.
[Exact path sums](vacuum_local.txt).

## Connected pair sums

Use $r_d=\alpha l^{(d-3)/2}$ on odd spacings $d\ge3$
and zero otherwise, with $\alpha$ from [the atom proof](ATOM.md).
Use $\Phi,D,F$ from [the quartet formula](QUARTET.md#computing-the-array).
Then
$$
 \begin{split}
 c={}& f_4-2\sum f(d)r_d+\langle r,Qr\rangle+
                      \sum_{i,j,k\ge2}\Phi(i,j,k)F(i,j,k)\\
    &+b_0\alpha^3\left[9+11l^2+\frac{12l^4}{1-l^2}
             -\frac{l^2(1-l)(2-l)}{(1-l^2)^2}\right].          \tag{21}
 \end{split}
$$
To derive this, first periodize the pair on a long ring,
using the exact finite pair equation. Its odd-spacing
coefficients in a directed convention satisfy $r_{L-d}=-r_d$,
and differ from the infinite ones on the nearer half by
exponentially small errors. This follows by the gapped
tridiagonal recurrence at total momentum $\pi$. Undo the
pair rotation on the vacuum in the scaled polynomial.
In intermediate normalization its positive-count components
through degree two are $-\epsilon r$ and $\epsilon^2\Phi$,
now understood as full vectors including translates.
All terms involving its third-order correction cancel
because $K r=B|0\rangle$. The degree-two energy is
$L(c_0-b_0\alpha)$ up to the corresponding exponentially
small error. Expanding the normalized Rayleigh quotient
through degree four thus gives the first three terms of
(21) and, before division by $L$,
$$
   \langle\Phi,K_4\Phi\rangle-2\langle\Phi,D\rangle
                       + L b_0\alpha\|r\|^2 .
$$
By (19) the first two terms here combine to
$\langle\Phi,F\rangle-\langle\Phi,D\rangle$.
After division the first is the displayed convergent
sum in (21), by exponential localization and the negligible
periodic tails. For instance cut each bounded cluster
in its largest exterior gap. On widely separated pieces
a nondecaying matching either splits into independent
pairs and cancels in $F$, or has an exponentially small
crossing factor. These bounds also follow by expanding
the local commutators directly.

For the subtraction of $\langle\Phi,D\rangle/L$ fix
the source pair at $0,3$ and the other at $s,s+d$.
The matching of those two exact pairs cancels against
$b_0\alpha\|r\|^2$ except at illegal placements. The
forbidden set for $s$ is $[-1,4]\cup[-1-d,4-d]$,
of size $9,11,12$ for $d=3,5,\ge7$ respectively. This
gives the first three entries of the bracket. For
the other matchings the two particles must both be on
the right, both on the left, or straddle the source.
Include the sign $(-1)^s r_d$ and divide by $\alpha^3$.
On the right put $d=3+2j$. Starts $s=5+2k,6+2k$
give $l^{2+2k+2j},-l^{3+2k+2j}$. The reflected side
gives the same sum. In the straddling case let
$p=-s,q=s+d-3$ be at least two. For
$(p,q)=(3+2k,3+2j)$ or $(2+2k,2+2j)$ the terms are
$-l^{3+2k+2j},l^{4+2k+2j}$ respectively.
All sums have $k,j\ge0$. This gives the last entry
of the bracket, with the subtraction sign. These
remaining sums converge absolutely, justifying their
line evaluation after the extensive cancellation.

Finally the $\Phi F$ sum uses the same 64 seeds as
[the quartet calculation](QUARTET.md#summation-with-64-seeds).
On a two-site extension of an outside spacing at least
four the product acquires $l^2$. At a middle spacing
at least four, the part with the disjoint first matching
in $\Phi$ acquires $l^2$, the other two acquire $l^4$.
Summing the series and using $l+1/l=\mu$ verifies (21)
and the stated rational function.

## An independent physical-ring check

Use the physical high-price inverse $R=(1-P)D_{\rm pen}^{-1}
(1-P)$, writing $D_{\rm pen}$ for the penalty of (23).
Set
$$
  v_1=-RT|0\rangle-r,\qquad
  v_2=-RTv_1+\Phi,\qquad
  Z=T v_2+(W+L)v_1 .
$$
For this check $r$ is the signed periodic two-body vector,
and its separation-three entry fixes the periodic
$\gamma=c_0-b_0 r_3$. The predicted finite scalar is
$$
 \frac2L\left[\langle v_2,(W+L)v_2\rangle-
               \langle Z,R Z\rangle-\tfrac12\gamma L\|v_1\|^2\right].
$$
Indeed the first two orders of the physical trial state
in intermediate normalization are $v_1,v_2$. The
penalty rotation is off the zero block at first order
and two adjacent creations cannot produce an allowed
quartet. The second-order complement equation fixes
the remaining part of $v_2$. At third order the high
correction is $-RZ$ since the second energy is $-L$.
Its low component drops out because $PZ=0$ by the pair
equation. Higher vector coefficients cancel against
the lower stationary equations in the Rayleigh quotient.
This provides a check with no triangular path weights
or infinite matching sums.

Run the following here with the [dependencies](requirements.txt)
in about ten seconds.

```sh
python3 vacuum_local.py 56
python3 vacuum_sum.py
OPENBLAS_NUM_THREADS=1 python3 vacuum_trial.py
```

[Local proof](vacuum_local.py), [symbolic sums](vacuum_sum.py)
and [ring check](vacuum_trial.py). The [ring results](vacuum_trial.txt)
approach the two tested infinite values with error below
$8\,10^{-7}$ at 24 sites.

Codex GPT-6, 2026-12-19. No independent review.
