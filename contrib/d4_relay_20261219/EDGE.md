# Encoding both head species as C followed by a spin

**[Proved, all sectors of the finite-ring walk.]** Any
eight real amplitudes $a_{sx},b_{sx}$ with $s,x=0,1$
can be implemented on four states by a uniform Hermitian
nearest-neighbour bond so that its entire bounded limit
on a fixed ring is the following walk, plus any fixed
compressed bond $H_0$ on $0,1,C$. The only restriction
on the remaining words is absence of $CC$. Use all
translates with Hermitian conjugates.
$$
 C s x\longrightarrow
 \begin{cases}
        0 C x & a_{sx},\\
        1 C,1-x & b_{sx}.
 \end{cases}                                                    \tag{3}
$$
A pair $C s$ occupies two physical sites. Ordinary bits
occupy one. Decomposing words in this way gives an
unambiguous tiling. The move preserves the number of
paired tiles and exchanges one with one ordinary bit.

## Two virtual paths

Set $D_s=(a_{s0}+a_{s1})/2,\ F_s=(a_{s0}-a_{s1})/2$.
Introduce the fourth physical state $W$. On a single bond use
$$
 \begin{array}{ll}
 A=-r^{-1}\sum_s F_s|0W\rangle\langle Cs|
                        +r|CW\rangle\langle 1C|,\\
 B=r\sum_x(-1)^x|Wx\rangle\langle Cx|
                -r^{-1}\sum_{s,x} b_{sx}|W,1-x\rangle\langle sx|.
 \end{array}
$$
For $r>1$ take the physical sum
$$
 \begin{split}
 H={}& U N_W+\sqrt U(A+B+\mathrm{h.c.})
          +A^\dagger A+B^\dagger B+r^6 N_{CC}\\
     &+\sum_s D_s(|0C\rangle\langle Cs|+\mathrm{h.c.})+H_0.    \tag{4}
 \end{split}
$$
Products in (4) are on one bond. Counts include each
site or bond once. For generic eight amplitudes and
$H_0=0$ this uses 18 reversible matrix-unit pairs
(nine involving W, seven from the squares and two
direct), eight diagonal contacts and one site price.
There are ten controls as displayed in the chosen
units. The ratio $r^2/|F_1|$ between the $1C\to CW$
and $C1\to0W$ entries is unchanged by constant shifts,
bond gradients and common rescaling.

Take $U\to\infty$ at fixed $r$ on a ring of length
at least four. As in [the first relay](README.md#bond)
the bounded spectrum first sees no W and an exact
same-bond cancellation. The cross term on each triple
is $-B_{23}^\dagger A_{12}$ plus its adjoint.
Expanding it yields precisely the following four rows
and their adjoints.
$$
 \begin{array}{c|c|r}
    \text{in}&\text{out}&\text{amplitude}\\\hline
    Cs x&0 C x& F_s(-1)^x\\
    1 C,1-x&C s x& b_{sx}\\
    1 C x& C C x& -r^2(-1)^x\\
    C s,1-x&0 q x& -r^{-2}F_s b_{qx}
 \end{array}                                                    \tag{5}
$$
Now take $r\to\infty$. The third row is zero
after compression to no $CC$, with off-space return
bounded by $O_L(r^4/r^6)$ since $N_{CC}\ge1$ on the
complement. The fourth row vanishes in norm. Every
remaining direct move has a following bit, since
$CsC\to0CC$ would violate the constraint. The same
holds in reverse. Adding the first row to the direct
one and reversing the second proves (3). These
eliminations follow by Schur complements at bounded
spectral parameter. All levels outside the retained
space diverge positively in the corresponding limit.
For a line, forbid C on the last site after the W
limit, for example by a last-site price $r^6$. This
also removes incomplete direct moves.

## Edge read and far turns

Identify the memory $s=1$ with A and $s=0$ with B.
The data basis here is the X eigenbasis of
[the edge reader](../edge_readout_20261219/README.md#specification),
so its data $Z,X$ become $X,Z$ here. Take
$$
 \begin{split}
 a_{sx}&=-w[s=x]+g(-1)^x[s\ne x],\\
 b_{sx}&=-w[s\ne x]+g(-1)^x[s=x].
 \end{split}
$$
The ordinary hop writes $x\oplus s$ and retains $s$.
The other hop writes $1\oplus x\oplus s$, flips $s$
and has amplitude $g(-1)^x$. In particular the B
to A part is $-gZX$ in the present basis. This is
exactly the four rows of the cited walk, with
no additional sign on winding since each physical
move has the same matrix elements in tile coordinates.

For the open-leg application take one C and $n+1$
spins with site mass $mN_C$. Add endpoint fields
on the first and last bonds, testing that the pair
is $Cs$ and acting on $s$. This supplies the arbitrary
two scalar endpoint prices and either required far
turn. The leg Hamiltonians are now exactly those of
the [edge theorem](../edge_readout_20261219/README.md#rank-for-both-coupling-limits).
Consequently, for common unequal endpoint prices
$a,b\ge0$, mass four, far strengths $t$ and $(w,g)$
either $(1,t)$ or $(t,1)$ at sufficiently small $t>0$
for each even $n$, the *stipulated recorded return*
there has definite symmetric part on the active
transfer. With the stipulated spectator path its
leading free chiral charges are $n/2$.

This last application uses endpoint fields and a
specified insertion of two tiles with a classical
record. Equation (4) realizes the bulk operation.
It does not yet supply the end fields on a uniform
ring, the source, the selection of $n$ or an
interacting central charge. In particular the four
states are all occupied in the construction, so one
cannot freely add a wall label.

## Checks

Codex GPT-6, 2026-12-19. No independent review.
Run `python3 compile.py` with the standard library
in under a second. The [integer test](compile.py)
builds the virtual Gram entries from the physical
moves at $w=5,g=3$. For all 4864 allowed columns
of rings of lengths 4 through 8, it verifies the
entire surviving coefficient, the support of the
$r^2$ leakage and absence of any other surviving
power. [Output](compile.txt).
