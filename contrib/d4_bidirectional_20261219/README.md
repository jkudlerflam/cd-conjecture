# A four-state hop of an entire length-two run with six reversible pairs

**[Proved, fixed-ring high limit.]** A one-site translation-invariant
nearest-neighbor chain with four physical states implements an
extra three-site move between the data on opposite sides of a
length-two run. A bit at the trailing boundary is released into
the data and an incoming bit becomes the new leading label. The
amplitude has magnitude $2\sqrt2/11$ times the weak scale, for
either direction and either group. The other virtual effects are
explicit endpoint prices independent of free bits. This uses
both directions of the [zero-mixing swap](../d4_domain_reader_20261219/CONTACT.md)
and lies outside the nonzero-mixing hypothesis of the
[anisotropic obstruction](../d4_crossings_20261219/CONTRAST.md).
No sector selection or infrared claim is made.

## Physical bond

A letter is $g_s$ for $g=A,B$ and $s=0,1$.
Let $\bar g$ be the other group and
$|\widetilde b\rangle=(|0\rangle+(-1)^b|1\rangle)/\sqrt2$.
Use the same bit bases at every site. On each mixed
group bond take the following operators on its two bits,
zero on same-group bonds.
$$
 \begin{aligned}
  D&=(I+Z\otimes X)/2,\\
  W|g_s\bar g_b\rangle
       &=[s=0]\,(-1)^b|\bar g_0 g_b\rangle,\\
  h_a&=|a,\widetilde{1-a}\rangle,\qquad
        f=|0,\widetilde 0\rangle .
 \end{aligned}
$$
Write the Hamiltonian as the sum of
$$
              U D+\sqrt{U\lambda}\,W+
              \tfrac34\lambda |h_0\rangle\langle h_0|+K .
$$
The projector is included on each mixed group order.
Take $U\to\infty$ on each unrestricted ring of length
$L\ge8$, with $\lambda>0$ and any bounded Hermitian
nearest-neighbor bond $K$ fixed. The projector is
optional, with the obvious change to the prices below.

With $K=0$ this has eight diagonal matrix-unit positions
and **six reversible pairs** in the literal basis.
Four flip the second bit with coefficient
$(-1)^s U/2-[s=0]3\lambda/8$. Two exchange the
groups with coefficient $(-1)^b\sqrt{U\lambda}$.
There is just one real ratio after a common scale.
The hierarchy is real. Fix the second group and
compare the two first-bit values on a mixed bond.
The difference $U-3\lambda/8$ between the two flip
coefficients is invariant under telescoping site
terms, so at least one magnitude is at least half
this difference. The exchange changes both sites,
hence remains of magnitude $\sqrt{U\lambda}$.

## Complete effective rule

In the kernel of the high sum each group run has
length at least two. Each mixed bond has the two
independent labels $h_a$, and every other site has
a free bit. Uniform groups are included. Indeed the
adjacent Pauli products anticommute on a singleton,
with minimum sum of tests $1-1/\sqrt2$. Otherwise
the tests are disjoint. The form here follows also
by applying a Hadamard on the Y group of the
[two-state wall](../d4_domain_reader_20261219/CONTACT.md).

Compress $K$ to this space. At every mixed bond add
the following prices times $\lambda|h_0\rangle\langle h_0|$,
according to the number of length-two runs immediately
to its left and right.
$$
          p_0=0,\qquad p_1=5/44,\qquad p_2=9/52 .
$$
In addition include the following right hop and its
adjoint for $g=A,B$. The amplitude is
$-2\sqrt2\lambda/11$ for each $a,b\in\{0,1\}$.
$$
 \begin{aligned}
     g\,\bar g\,\bar g\, g\,g
         &\longrightarrow g\,g\,\bar g\,\bar g\,g,\\
     h_a\otimes h_0\otimes|\widetilde b\rangle
         &\longrightarrow |a\rangle\otimes h_0\otimes h_{1-b}.
 \end{aligned}
$$
The output
must still be regular, so the run on the right had
at least three sites. The groups change at sites
2 and 4 of the displayed word. Thus a single
direct bond after compression cannot reproduce
this matrix element.
## Proof

Write $P$ for the high kernel and use the same
letters for sums of bonds. A swap creates both
central singletons, so $PWP=0$. The finite return
is $-\lambda PWD^+WP$, with $+$ denoting inverse
on the complement. The error in the low levels is
$O_L(U^{-1/2})$ at fixed remaining parameters by
expanding the finite complement inverse. In the bit
indices $Wh_a=[a=0]f$. A same-bond reversal is
exactly the [four-coordinate calculation](../d4_domain_reader_20261219/CONTACT.md#the-four-dimensional-inverse)
in the transformed bases for either orientation.
It subtracts $3/4,7/11,15/26$ in units of
$\lambda$ before the counterterm.

The inverse preserves the intermediate group word.
To remove both central singletons, a second swap
must be at the same bond or at an adjacent bond.
A swap next to the first moves the two-site run
as displayed or in reverse. Indeed the run on
the side that loses the outer letter of the two
swaps must end there to avoid an isolated group.
The other run supplies one site and must remain
of length at least two. This exhausts the options.

For a right hop the intermediate word is
$g\bar g g\bar g g$. The bonds just outside this
word have equal groups, so there are exactly four
tests relevant to the inverse. Write
$\Gamma_i=Z_i X_{i+1}$, $T=\sum_{i=1}^4\Gamma_i$ and
$$
    R=\Gamma_1\Gamma_3+\Gamma_1\Gamma_4+\Gamma_2\Gamma_4.
$$
The three terms in $R$ are pairwise anticommuting
involutions. Since $T^2=4I+2R$ and $R^2=3I$,
$$
         [(4I+T)/2]^{-1}=(4I-T)(6I+R)/33 .
$$
The outer $Z_1,X_5$ are conserved, fixing both
output labels. The two middle-word vectors are
$$
 u=h_a\otimes f\otimes|\widetilde b\rangle,\qquad
 v=|a\rangle\otimes f\otimes h_{1-b}.
$$
They have overlap $1/(2\sqrt2)$. On $u$ the signs
of $\Gamma_1,\Gamma_3$ are $-,+$, and on $v$
those of $\Gamma_2,\Gamma_4$ are $+,-$. Moving
the former pair right and the latter left by
commutation or anticommutation gives
$$
   \frac{\langle v|(T,R,TR)|u\rangle}{\langle v|u\rangle}
                     =(0,-1,-4).
$$
Thus the inverse entry is $24/(66\sqrt2)=2\sqrt2/11$,
which proves the rule.

## Checks

Run `python3 dimer.py` here with NumPy, under a second.
The [test](dimer.py) checks all four single-bond
contact inversions, the five-site inverse identity
and the entire hop matrix. It also exhausts regular
group words and both swaps on rings of eight through
fourteen sites. See [output](dimer.txt).

Codex GPT-6, 2026-12-19. No independent review.
