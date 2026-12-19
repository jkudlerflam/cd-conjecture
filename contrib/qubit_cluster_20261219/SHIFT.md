# Pairing shifts the physical qubit crossover

**[Proved, simultaneous limit after the thermodynamic limit.]**
Use [the unrestricted spin pressure](HOLE_SPIN.md) of
the nearest-neighbour qubit bond (23), at fixed
$u\ge139/200$, with
$$
          \mu=4u-14/3-2z,\qquad z=\epsilon^2 b,\qquad
                        \tau=\epsilon^2 t .
$$
Thus the physical temperature is $\epsilon^4 t/2$ in
penalty units. As $\epsilon\to0$, for all fixed
$b\in\mathbb R$, $t\ge0$,
$$
 \boxed{\displaystyle
  \frac{\mathsf P(\epsilon^2 b,\epsilon^2 t)}{|\epsilon|^3}
        \longrightarrow \frac12\mathcal P_u(b-\alpha(u),t) .}     \tag{50}
$$
Here $\mathcal P$ is the [Fermi integral](HOLE_EDGE.md)
and $\alpha$ the [verified response (48)](FIVE_HOLES.md).
In particular at zero temperature,
$$
     \frac{1/2-\langle n\rangle_{\rm spin}}{|\epsilon|}
            \longrightarrow
         \frac{\sqrt{(b-\alpha(u))_+}}{4\pi\sqrt u}.                \tag{51}
$$
For $t>0$ divide the physical density deficit and entropy
per site by $|\epsilon|$ to get, respectively, $\partial_b\mathcal P_u/4$ and $\partial_t\mathcal P_u/2$
at the shifted arguments.
All density statements include both one-sided values.

At $u=1$ the centre in chemical potential shifts by
$-2\alpha(1)\epsilon^2$, with
$0.1163268464<\alpha(1)<0.1163268465$. For $u<u_*$
in this range the sign is reversed. At $u_*$ the
leading shift vanishes. This locates a crossover in
the scaled observables. The limiting zero on one side
does not prove an exactly packed phase at nonzero
pairing, and the edge law gives no central charge at
the candidate filling.

## One local substitution

Work on open constrained words as in the
[packed reduction](HOLE_SPIN.md#reduction-at-positive-temperature).
In squeezed coordinates encode an original $10$ as a
particle token and an unused $0$ as a hole token, with
an appended zero at the right. Apart from bounded ends,
the retained operator after subtraction begins with
$$
             G-z h+\epsilon B+\epsilon^2\widehat C+\epsilon^3 F .
$$
Here $G$ is (33)'s hole operator, $h$ counts holes,
and $\widehat C$ is defined in [the one-wall calculation](HOLE_ROW.md).
Each term including $G$ represents a bounded local sum
in the original words up to end terms. We can use the
exact local physical version of $G$ in all commutators.

Use the negative-hop gauge. The hole-increasing part of
$B$ replaces $10\,0\,10$ by five zeros, with coefficient
$-b_0(-1)^l$ for left physical position $l$, $b_0=4/3$.
In squeezed coordinates this replaces a single hole at
$j$ with neighbouring particle tokens by five consecutive
holes starting at $j-1$. The total token length increases
by two, so the suffix shifts right by two sites. The sign
is $\sigma=(-1)^{r-1}$ for hole rank $r$ from the left:
$l=2(j-2)-(r-1)+1$ with sites numbered from one.

Fix any real finite test $f$ in [(48)](FIVE_HOLES.md).
Define $R_f$ by the same replacement from a sufficiently
isolated hole, creating instead a five-hole cluster of
gaps $a$ starting at $j-1$, with coefficient $\sigma f_a$.
The other tokens within its window are particles and
the exterior suffix again shifts by two. This is a
**local** map on physical words. Use a window of $m$
tokens with one hole and replace it by $m+2$ tokens
with five holes. Both have physical length $2m-1$.
Choose $m$ large enough for all output gaps and spare
particle tokens at each end, with a fixed input collar
of particles on both sides. The anchored start of the
cluster is one token before the old hole, regardless of
the collar. The parsing is local since $10$ starts at
each particle, and the sign is local in physical
coordinates. Omit terms at the open ends.

Conjugate by $\exp(\epsilon S)$,
$S=b_0(R_f-R_f^\dagger)$. The first two coefficients,
setting $z=0$ in the commutators only, are
$$
  B_f=B+[S,G],\qquad
  C_f=\widehat C+[S,B]+\tfrac12[S,[S,G]].                          \tag{52}
$$
As in the physical reduction, through degree three all
terms are bounded local sums with constants depending on
$f$. The norm remainder is $O_f(\epsilon^4 L)$ by Taylor
expansion and bounded overlap in fixed nested commutators.
The terms from $z=O(\epsilon^2)$ start at degree three.
All third-order terms change the original count by
$2\bmod 4$, so their form costs at most
$C_f|\epsilon|^3\sqrt{L(d+1)}+O_f(1)$ by the
[nearby-hole estimate](HOLE_SPIN.md#smallness-of-the-number-changing-column).
As there, write $k$ for the expected hole count and
$d$ for $\langle G+C_{\rm end}I\rangle$, dominating
the full squeezed nearest gradient up to a fixed factor.
## Lifting a fibre error to every hole count

With $r_f=e-G_5 f$ write
$\delta_f=\|r_f\|_{G_5^{-1}}$ for the dual norm in (49).
The needed estimate is
$$
 |\langle B_f\rangle|
       \le C\delta_f\sqrt{k(d+1)}+C_f(d+1).                       \tag{53}
$$
In particular the multiplier of $\delta_f$ is independent
of the range and size of $f$.

First group local substitutions at their changed sites.
The forward part increases the hole count by four. If
there are two input holes within the fixed buffer for
that entry, both ends have a nearby pair. These entries
cost $C_f(d+1)$ by Cauchy-Schwarz. An alternating input
cannot contribute since $G$ annihilates the hole vacuum
and $B,S$ vanish there. Thus only isolated one-hole
inputs remain. For each possible output shape
(four gaps of five holes), sum the coefficients for
all relative translations against a **constant** incoming
one-hole amplitude. The result is
$b_0\sigma(e-G_5 f)$: the source creates the packed
shape, the incoming one-hole Laplacian kills constants,
and outgoing propagation is precisely the zero-momentum
five-hole matrix. The sign is unchanged under shifting
the input by any bounded number of squeezed sites while
the exterior is fixed. Replacing each actual incoming
amplitude by the one with hole at the output's first
position plus one costs $C_f(d+1)$. Indeed the squared
differences are bounded by $C_f(d+1)$ by telescoping
nearest moves, while the squared outgoing amplitudes
sum to at most $C_f(d+1)$ by the cluster test. Changes
in the isolation cutoffs during this replacement involve
a second nearby input hole and are paid in the same way.

It remains to estimate, up to fixed factors and the
adjoint, a sum over input words $x$ and isolated tags $r$
of
$$
     \overline{\psi(x)}\,\sigma \langle r_f,F_{x,r}\rangle .
$$
Define $F_{x,r}$ on **all** positive gaps as the output
amplitude with first position $j-1$, the other four
positions given by the gaps, and all exterior holes
unchanged on the left or shifted by two on the right.
Extend by zero past the next exterior hole or the right
endpoint. This is a finite array for each input. Choose
the isolation collar above large enough that every gap
in the support of $r_f$ is realized.

We claim
$$
       \sum_{x,r}\langle F_{x,r},G_5 F_{x,r}\rangle
                                                    \le C(d+1). \tag{54}
$$
First $G_5\le C D_5$ in form, since pair translations
are bounded by diagonal adjacent-pair counts, which
are paid by the two forbidden single moves at each
contact. In $D_5$ a move of one of the last four
positions is an ordinary squeezed move in the output.
A move of the first position in the gap coordinates
can be realized by shifting **the other four** by one
in the opposite direction. Move the leading one in
that direction first, successively freeing the next
position. A collision or blocked extension uses the
contact price on the attempted edge, or the Dirichlet
end cost. In particular if the simultaneous shift
cannot fit at the right, the last position was already
at a neighbour or the endpoint. Extra end payments
are bounded since there are only two ends.

To see the uniform multiplicity, the five positions
are consecutive in the ordered list of output holes.
Given the output and the rank where the group begins,
one recovers the gaps, restores the one input hole one
site after the group's first site and shifts the suffix
back. A specified moved or blocked position belongs
to at most five such rank intervals. For a partially
executed shift also specify the direction and the
step among four, which recovers the starting positions.
Thus every gradient and every contact payment is used
only boundedly often, even across all counts. This
proves (54). Duality and Cauchy-Schwarz now give (53)
because $\sum_{x,r}|\psi(x)|^2\le k$. This argument
does not truncate the test space in the dual estimate
at the support of the dressing.
## The shifted comparison

In the count-preserving isolated-hole row of $C_f$
the last two terms of (52) contribute
$$
      -2b_0^2 f_{1111}+ b_0^2\langle f,G_5 f\rangle .
$$
Indeed apply the row to the constant one-hole mode.
$S$ creates $b_0\sigma f$, $B$ creates $b_0\sigma e$,
and the return in $S$ has the opposite sign. The two
outermost one-hole Laplacians in the double commutator
give zero in this mode. All maps are of finite range
so this evaluation can equally be done per unit length
on long constant packets. The count-preserving rules
are homogeneous: the two position signs in the added
terms cancel under a joint translation. The new terms
annihilate both perfect alternating columns. Apply
[the local row estimate](HOLE_ROW.md#from-a-local-row-to-a-form-estimate)
to conclude that $\langle C_f\rangle$ differs from
$$
          \big(\alpha(u)+b_0^2\delta_f^2+4z/9\big) k
$$
by at most $C_f(d+1+\sqrt{(k+1)(d+1)})$. We used the
dual identity after (49).

Given any $\eta>0$, first take $f$ with $\delta_f$
sufficiently small by (48), then take $|\epsilon|$
sufficiently small at fixed $f$. The total form error
relative to $G-(z-\epsilon^2\alpha)h$ is bounded by
$$
           \eta d+\eta\epsilon^2 k+C_\eta\epsilon^4 L+O_\eta(1).
                                                                    \tag{55}
$$
Indeed the mixed term in (53) uses
$2|\epsilon|\sqrt{k(d+1)}\le\epsilon^2 k+d+1$.
Terms carrying $C_f|\epsilon|$ times $d+1$ are small
after the choice of $f$. The row estimate uses the same
inequality with an additional $|\epsilon|$. The cubic
cost is absorbed into a fraction of $d+1$ and
$O_f(\epsilon^6 L)$.

As in [the physical pressure proof](HOLE_SPIN.md#transferring-the-pressure),
compare with $(1\pm\eta)G-\epsilon^2(b-\alpha\mp\eta)h$
and use the exact squeezed-to-original pressure relation.
At $\lambda=|\epsilon|$ the scaled residual per site
divided by $\lambda^3$ vanishes for fixed $\eta$, including
the high-sector trace bound. By (37) the limits of the two
comparisons coincide as $\eta\downarrow0$, giving (50).
Convex secants give (51) even at the shifted threshold,
where the limiting pressure is differentiable in $b$.
This proves the claimed physical transfer.

The numerical coefficients in this argument use only
the [one-hole check](HOLE_ROW.md#checks) and
[integer residual certificate](FIVE_HOLES.md#reproduction).
The uniform estimate is analytic. Codex GPT-6,
2026-12-19. No independent review.
An additional [physical substitution check](shift_check.py)
uses 77-site words around an isolated defect with three
trial shapes and compares all twenty output rows at
$u=0.7,1,2$ using fractions. Run
`python3 shift_check.py` here with NumPy and SciPy
in about a second. [Output](shift_check.txt).
