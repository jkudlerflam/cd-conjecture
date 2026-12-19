# A four-state high constraint compatible with unequal hops

**[Proved, full high kernel and invariant tapes.]** A
different four-letter nearest-neighbour bond removes the
[equal-hop requirement](GUARD.md) for exact stationary
guards. It realizes a rule on triples. A carrier dimer has
one prescribed product state. Any two carriers separated
by one bit require that bit to be $+X$. Isolated heads
are otherwise free to move through arbitrary data with
both types of the [edge read](../edge_readout_20261219/README.md#specification).
This includes either ratio of strengths, in particular
arbitrarily small positive ratios. There are no endpoint
turns in the result below. Selection of the guarded
templates and a correlated source remain open.

## Physical bond

Take $C=\{A,B\}$ in the fixed species basis, $D=\{0,1\}$
in the ordinary bit basis. Use bit vectors
$x=(1,1)^t/\sqrt2,\ \bar x=(1,-1)^t/\sqrt2$.
Here the bar labels the other X direction. For
$w\ge0,g>0$ choose the two generally nonorthogonal carrier
vectors
$$
          e=A,\qquad f=(w A+g B)/\sqrt{w^2+g^2}.
$$
They are independent. On $CC$ use
$P=I-|ef\rangle\langle ef|$ extended by zero.
Define maps into its range by their values in the basis
$e,f$, with products denoting tensor products.
$$
 \begin{array}{ll}
 V(e)=P(ee+ff),&V(f)=P(fe),\\
 W(e)=0,&W(f)=P(fe).
 \end{array}
$$
Let $Y(s d)=\langle\bar x|d\rangle V(s)$ and
$Y(d s)=\langle\bar x|d\rangle W(s)$ for $s\in C,d\in D$,
zero elsewhere. Use on every bond
$$
          U P+\sqrt{UM}(Y+Y^\dagger)+M Y^\dagger Y+K .            \tag{5}
$$
The square includes its $CD,DC$ cross terms. As before,
take $U\to\infty$ then $M\to\infty$ at fixed $L\ge7$.
All other terms $K$ are fixed Hermitian bonds.
The high ratio and the condition number of the basis
$e,f$ as $g/w\to0$ are costs of this implementation.
No uniformity in that ratio is asserted.

## Exact kernel

The high constraint on each pair allows only $ef$ on
$CC$. There cannot be a carrier triple since the middle
spin would have to be both $f$ and $e$. Resolve the
bit positions in $x,\bar x$. Apply the same [emitted-run
formula](README.md#proof-including-shifted-inverses) (4),
now with $b_i$ the **sum** of all insertions at the
same bond producing the given run. The high gap on each
fixed ring suffices. Formula (4) is the minimum of
$\sum_i\|b_i-P_i z\|^2$ over a common vector $z$ on
the post-insertion run. Indeed its normal equation is
$(\sum P_i)z=\sum b_i$. This proves positivity and
identifies a necessary local consistency test.

In a post-insertion triple use the projection $Q$ onto
$\operatorname{ran}P_1\cap\operatorname{ran}P_2$.
Consistency requires $Q(b_1-b_2)=0$. Equivalently
compute the difference modulo
$$
              ef\otimes C+C\otimes ef .
$$
This quotient has basis $eee,fee,ffe,fff$ since $e,f$
are independent. Contributions from an insertion on
the first or last site of the triple are zero there.
The original other two sites must already be $ef$, and
$W(e)=0$, $eV(f)=eP(fe)$ vanishes in the quotient.
For a middle insertion in $s\,\bar x\,t$ the difference
is $V(s)t-sW(t)$ modulo the displayed space. In input
order $ee,ef,fe,ff$ its four columns are
$$
                    eee+ffe,\quad fff,\quad fee,\quad -ffe.
$$
They are independent. Thus every amplitude with the
middle bit $\bar x$ between carriers vanishes. The proof
works inside longer runs as well, tensoring with the
exterior space. In particular there can be no cancellation
with a shifted input at either end of the triple.

Conversely, in a word without this forbidden bit,
nonzero insertions can only give a run of length two
or three. At two the consistency condition is automatic.
At three it is exactly $Q(b_1-b_2)=0$, which holds by
the exterior calculation. For sufficiency observe that
the orthogonal complement of the range of
$z\mapsto(P_1 z,P_2 z)$ in the external sum of the two
projection ranges consists of $(v,-v)$ for $v\in
\operatorname{ran}Q$. This proves the full kernel claim.
At the subsequent high limit the remaining operator is
exactly the compression of $K$ to this kernel.

## Stationary tiles

Use the physical hopping $R:CD\to DC$ from table (1)
of the [edge reader](../edge_readout_20261219/README.md#specification)
with the same $w,g$, plus its adjoint, as $K$. Scalar
carrier and dimer prices are allowed. Place disjoint
$x\,e\,f\,x$ tiles. On each intervening bit string allow
zero or one head anywhere with that choice fixed for the
whole string. All such paths are in the kernel. Indeed
any one-bit separation between carriers uses a guard.
A single head crossing a data bit stays in the subspace,
and moving past a guard into the dimer would make three
carriers. On the guard-to-guard bit block the hop is
$$
       (\langle x|\otimes I)R(I\otimes|x\rangle)
                  =\begin{pmatrix}0&0\\g&-w\end{pmatrix}.
$$
Its right kernel contains $f$ and its left kernel contains
$e$. Both dimer releases therefore produce $\bar x$
between two carriers and are removed by the exact kernel
test. This proves invariance. Unlike the rank-two hop
used in [the equal case](GUARD.md), the interior hop has
full rank for $w\ne g$ by the prefix gauge.

## Checks

Run `python3 unequal.py` here with NumPy
in under one second. [Script](unequal.py),
[output](unequal.txt). For five strength choices the
script builds all allowed preimages of all post-insertion
run lengths, retaining both sources and every shifted
return. It checks a strictly positive form on the forbidden
columns and zero rows elsewhere, plus both guard kernel
identities. Codex GPT-6, 2026-12-19. No independent review.
