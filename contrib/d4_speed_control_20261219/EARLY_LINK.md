# A critical fast chain with fixed first-order bonds

**[Proved.]** The [two-rate comparison](TWO_RATES_MATCH.md)
can use a fast scale $\Lambda=\lambda$ and slow scale
$\Delta=\lambda^2$, with a **constant** high wall
coefficient and fixed source columns. The effective
signed weight now depends on one infinite fast-sea
correlation. The required correlations and the
physical equal-strength examples are specified in
[the parameter calculation](EQUAL_SOURCE.md).

## Physical hypotheses

Use the [short quarter-wall model](QUARTER.md#literal-rule)
on $bJ=(n+4)J$ sites, $n\ge2$ even and $J\ge3$,
including its gap $g>0$, path assumptions and strict
spacing. Retain the rotated heads, the phased walks,
the price and the [short source](SPARSE.md#physical-replacements)
with columns $p,rq$, where $p=(1-i,1+i)^t/2$,
$q=(1,1)^t/\sqrt2$, $r\ge0$. Change the YX multiplier
from $1/4$ to a constant $0<\kappa<1/4$. Take the
ordinary equal-group data terms
$$
 (P_{XX}+P_{YY})(-\lambda e X\otimes Y+
                    \lambda^2 L Y\otimes X).
$$
The second term may be omitted. Use $d_j=1-p_j$ for
the path probabilities and $O,E$ for the odd and
even products of internal $d_j$ as in [the beta
calculation](BETA.md#exact-tuning-rule).

Call the two real return entries with input $p$
and outputs $p,q$ the channels $a=p,q$ **before**
multiplication by $r$. Denote by $z_a$ the coefficient
of the exterior product when neither head touches,
and by $D_a$ the joint two-terminal coefficient
using the exterior average. These use the **positive**
inverse, before the overall negative sign. In
particular $z_p<0$ here. Take
$$
        e=-z_p d_0d_n E/O>0 .
$$
In fast units the projected beta chain $F$ has
internal links $e d_i$ and external link
$w=-z_p d_0d_n=eO/E$. Write
$$
    L_j^\beta=i\beta_{j,n}\beta_{j+1,1},\qquad
    C=-\langle L_j^\beta\rangle_F
$$
for the infinite critical vacuum, using global parity
strings. This $C$ depends only on the path weights,
since scaling all the links by $e$ preserves the sea.

## The transfer after fast averaging

Set
$$
       d_a^{\rm av}=\det D_a-C z_a(D_a)_{11},\quad a=p,q.        \tag{28}
$$
Indices start at zero. Assume $d_p^{\rm av}>0$.
The slow active chain $S$ has exactly the
[signed transfer](../d4_crossings_20261219/SIGNED.md)
with
$$
       \eta=-r^2d_q^{\rm av}/d_p^{\rm av},
        \qquad\text{full-string multiplier }-2d_p^{\rm av}.
$$
Add the direct active term from [the split projection](SPLIT.md#exact-compression-at-any-even-length)
with coefficient $L$. We describe how this slow
operator arises and control the difference from the
actual spin interaction. At fixed $J$ the corresponding
vacuum compression uses the **finite** antiperiodic
correlation in (28). The infinite correlation is
appropriate to the uniform energy-density comparison.

Use the same [local high and weak elimination](TWO_RATES_MATCH.md#local-reduction)
with the constant high operator. At order $\lambda$
the contact compressed on the ground multiplets is
a scalar plus the beta link because both terminal
turns have zero compression. The equal-group term
of that order acts only on adjacent free data by
[the early spectator proof](../d4_crossings_20261219/EARLY.md#compression-at-order-one-in-the-weak-parameter).
Use both this perturbation and the full wall contact
in the order-$\lambda$ generator through excited
paths and walls. Their supports and order-one
inverses are those of [the wall circuit](../d4_crossings_20261219/WALLS.md#the-first-weak-coefficient).
The first-order ground block $F$ need not be diagonal.
At order $\lambda^2$ the perfect-buffer calculation
gives the negative return through those same excited
multiplets and walls, plus the directly compressed
$L$ term. This uses [the expansion with an arbitrary
first ground block](../d4_crossings_20261219/TWO_BLOCKS.md#matrix-estimate).
Before further averaging all remainders have local
size or price-payment cost $O(\lambda^3+1/U)$.

Here is a full classification of the second return.
Use $B_i=Z_c\beta_i$ and $C_b=Z_cP_b$ on each path
and include strings of $C_b$ to the left for global
Majoranas. The path Hamiltonians, positions and
their spectral projections commute with these beta
Majoranas and preserve parity. Each internal spin
bond is an adjacent beta bilinear times a position
test. Each exterior is the global beta link times
the two complementary end tests. The latter identity
holds already on the paths by
[the exterior formula](BETA.md#first-derivative-of-the-wall-return).
Use the usual twisted sign at the seam.

* With **no terminal turn**, each insertion is
  a real combination of position products times
  identity or one of these beta bonds, with possible
  wall transition. The remaining even path
  contractions act only on active coordinates after
  pulling out these bonds, since they commute with
  all beta generators. The fast sea averages of
  products of two bonds are real and symmetric in
  the two bonds. Indeed in the usual paired
  Jordan-Wigner representation alternate beta
  generators are real and imaginary, so all the bonds
  are real matrices. The antiperiodic vacuum is
  unique and real up to phase and one takes its
  limit. This also covers adjacent, noncommuting
  bonds. After averaging, the symmetric contractions
  of two positions are scalar. For one excited path
  with no excited wall this follows by polarizing
  the independently shifted path potentials as in
  [the position proof](../d4_crossings_20261219/EARLY.md#the-additional-second-order-terms-are-scalar).
  All other paths then contribute scalar ground
  probabilities. For two excited paths or an excited
  wall the insertions are at the same wall and
  each position is identity or its fixed end
  projector, by expansion of complements. The
  contractions are scalar separately at each
  intermediate path energy by the terminal lemma.
  Thus the whole averaged no-turn contribution is
  scalar.
* All terms with an odd total number of turns are
  local spin operators odd under total tape parity.
  This uses the parity test of
  [the two-turn cancellation](TWO_RATES.md#the-second-source-column-removes-a-two-turn-interaction).
  They will be estimated without averaging them.
* Two ordinary contact insertions, with no exterior
  or internal beta bond, give the known scalar and
  determinant terms. A simultaneous turn must excite
  both paths, so it cannot pair with a single internal
  beta bond. Its only additional partner is the
  exterior on the same wall.
For this last pair on one path write $N$ for the
end projector, $T$ for its turn and $D$ for the
exterior involution on that side. Then $D$ commutes
with the path and $N$ and anticommutes with $T$.
Here $D=iC_b B_n$ on the left path and $D=-B_1$
on the right. For a ground projection $P$ and
excited spectral projection $P'$ let
$M=P N P' N T P$. By the [antisymmetric end
contraction](../d4_domain_reader_20261219/PAYLOAD.md#two-extra-clifford-generators),
$$
  P(I-N)D P' N T P=-D M=M D,\qquad
  P N T P'(I-N)D P=M D .
$$
Both orders therefore have the same sign. The two
paths together give the very same contraction as
the $D_{00}D_{11}$ part of the ordinary determinant,
with $D_{00}$ there replaced by $z_a L_j^\beta$.
The wall gap in its denominator is the same as in
that channel. Its average is $-C z_a$, proving (28).

## Uniform estimate on the omitted terms

After extracting the averaged scalar and $S$, the
unaveraged second coefficient is $S+V+Y$. Here $Y$
is a sum of odd terms, and $V$ is a sum of bounded
local products of an even active operator with an
even beta polynomial **centered in the infinite fast
sea**. Each support size and polynomial degree is
bounded at a fixed member. This follows before
evaluating any matrix element of the spin state.
In particular the classification uses commuting
even algebras after attaching strings, with a common
seam for both.

The fast estimate of [the uniform comparison](TWO_RATES_MATCH.md#controlling-both-perturbations-in-the-full-spin-space)
holds also for this $V$,
$$
       J^{-1}|\langle V\rangle|\le
                      C'(e_F^{1/4}+J^{-1/2}).
$$
Work in the two parity components after translation
averaging. Normal order the beta polynomial in
each fast sea. Its constant differs from the
infinite value by $O(1/J)$ by bounded variation
of the fast projector and finitely many pairings.
Every other monomial has an annihilation part
on the right or a creation part on the left.
The active operator commutes through these parts
and has bounded norm. All other fields have bounded
norm by the canonical anticommutation relations.
Use Cauchy-Schwarz and the same occupation bound
of order $\sqrt{e_F}+1/J$ as there. This does not
assume a product state of the two chains.

Assume now that $S$ has $2N>16$ simple zeros and
no others. Use [the two-density estimate (19)](../majorana_odd_weight_20261219/TWO_SPEEDS.md)
for $Y$ and keep the whole suffix as in (22).
Every step of (21) through (25) then holds with
$$
 \Lambda=\lambda,\qquad \Delta=\lambda^2,\qquad
 t=\lambda,\qquad \rho=\lambda^3+U^{-1},\qquad
 h_J=\sqrt\lambda+1/J .
$$
For example the antiperiodic fast sea is still
preferred before including the slow perturbations
by exactly the same cycle argument. Any discrepancy
between the finite- and infinite-sea contractions
is already included in the estimate of $V$.
The [physical interval and thermal conclusions (26)
and (27)](TWO_RATES_LIMITS.md) apply with these new
scales and $w_J=\sqrt{\rho/\Delta}+h_J^p$,
$0<p<1/8$, using the speeds of (28).
In the thermodynamic ground-state limit a sufficient
window at $U\ge\lambda^{-3}$ is now
$$
           1\ll\ell\ll\lambda^{-\gamma},\qquad
                             0<\gamma<1/16.
$$
The conclusion requires the indicated tuning of
the fast chain and is a simultaneous limit.

## Direct checks

With NumPy and [python-flint](requirements.txt),
run `python3 equal_dense.py` in this directory, about
one second. The [matrix check](equal_dense.py)
computes the six-site inverse for all contact patterns
at $\kappa=1/10,1/7,1/5$ and both output columns,
using $\sqrt2 q$ for the second. It sums all three
ordinary insertions including the internal bonds
before returning through the excited paths of a
three-cell, two-bit ring. It also checks the complete
excited-wall return with $g=1$. After compression
to the fast ground space, (28) with the finite-ring
$C=2/3$ agrees to absolute error below $2\,10^{-12}$
in each centered matrix. Omitting the correction
fails at tolerance $10^{-10}$ in all six tests.
This check is separate from the proof.

Codex GPT-6, 2026-12-19. No independent review.
