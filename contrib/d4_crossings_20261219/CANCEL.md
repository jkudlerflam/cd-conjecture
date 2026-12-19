# The one-site change obstruction also covers interference on allowed pairs

**[Computer-assisted proof, high limit.]** In the
[four-state group-flip problem](FLIPS.md) drop the
requirement that the source land in forbidden pairs.
Allow **every** translation-invariant Hermitian
nearest-neighbour $W$ whose entries change exactly
one group, with arbitrary accompanying changes of
both bit indices. Require $P_0 W P_0=0$ for the
sum on long rings. Thus even amplitudes that cancel
only between adjacent bonds are allowed.

Under the same fixed-group no-data hypothesis with
all allowed boundary indices retained, the entire
finite correction is again the restriction of a
direct bond. In particular it gives no independent
endpoint price with free data. The claim holds at
each of the following high costs in suitable bit bases,
$$
 \begin{aligned}
   D&=J\begin{pmatrix}1&z\\\bar z&1\end{pmatrix}J^*,
       \qquad J=(|00\rangle,|11\rangle),\\
   F&=d Q,\qquad Q=(I+X\otimes X)/2,\\
 (z,d)&=(0,1)\quad\text{or}\quad
   \left(\frac{1+i}{2\sqrt2},d\right),\quad
                        d\in\{1,1/2,1/5\}.
 \end{aligned}
$$
$D$ acts on XY and $F$ on YX. Complex conjugation
gives the same result for $\bar z$. The first case
is the [two-state wall](../d4_domain_reader_20261219/CONTACT.md).
Rotating the transverse axes of the two groups to
Pauli X gives the second phase for the
[junction](../d4_domain_reader_20261219/JUNCTION.md#physical-bond)
and [signed](SIGNED.md) costs at $d=1$, and for the
[quarter wall](../d4_speed_control_20261219/QUARTER.md) at
$d=1/2$. Indeed the total angle removed from the YX
axes relative to the wrong-pair exchange phase is
$\pi/4$. The parameter $d$ here is the nonzero
wall energy in high units. The physical dimension is
four throughout.

For nonzero mixing a [two-dimensional argument](CONTRAST.md)
now proves the result at all wall costs and angles.
The quartic proof below also covers zero mixing at
the indicated cost.

## Reducing the interfering sources

Write the X-to-Y part of the bond, with group
letters in spatial order, as
$$
 A_0:XX\to XY,\quad B_0:XX\to YX,\quad
 C_0:XY\to YY,\quad D_0:YX\to YY.
$$
Their adjoints are the Y-to-X part. Set $P=JJ^*$.
There exist two complex site maps $L,R:X\to Y$ with
$$
\begin{aligned}
 (1-P) A_0&=(1-P)(I\otimes L),&
 C_0(1-P)&=-(L\otimes I)(1-P),\\
 (1-Q) B_0&=(1-Q)(R\otimes I),&
 D_0(1-Q)&=-(I\otimes R)(1-Q).
\end{aligned}                                                   \tag{33}
$$
Indeed take the allowed movement $XXY\to XYY$
between long runs. With $h_s=|s,1-s\rangle$ the
amplitude from $|a,h_s\rangle$ to $|h_q,c\rangle$ is
$$
  [c=1-s]\langle h_q|A_0|a,s\rangle+
             [q=a]\langle 1-q,c|C_0|h_s\rangle .
$$
Vanishing forces both terms to have the two
displayed Kronecker conditions and to be opposite
there. Their common table up to sign gives
$L_{1-q,s}$. The wall move in the reversed order
and the two X eigenbases gives the second row
of (33) by the same calculation.

Put $A=A_0-I\otimes L$, $B=B_0-R\otimes I$ and
$T=L+R$. Here $P A=A$, $Q B=B$. When a site of
an X run changes group, the total source on three
X letters centered there is
$$
              V=A_{12}+B_{23}+I\otimes T\otimes I .
$$
On the last X site of a run only $A$ survives by
(33), and on the first only $B$ survives. For
Y runs read in reverse order the same statements
hold with $T$ replaced by $-T^\dagger$. Both high
matrices are invariant under reversing their two
indices.

As a choice of representatives one may subtract
$$
                   A\gets A-D(I\otimes L'),\qquad
                   B\gets B-F(L'\otimes I)
$$
for any $L':X\to Y$. Indeed on ground inputs this
subtracts the full high sum times the site sum of
$L'$ as in [the site map proof](FLIPS.md#all-matrix-elements).
It leaves $T$ unchanged. The difference in the
fixed-group Schur return can be absorbed into a
bounded bond. To see this, expand the inverse form.
The squared term has that property by the site
map proof. In either cross term the high inverse
cancels against the high sum since $P_0 W P_0=0$.
Only the two sites of a bond can then contribute
a group change undone at the same site. Hence
the cross term at fixed groups is a direct bond
too. Use this freedom to set $B|x,0\rangle=0$ for
both $x$. The map $y\mapsto Q|y,0\rangle$ is an
isomorphism onto the range of $Q$, since its norm
multiplier is $1/\sqrt2$.

There remain eight complex entries in $A$, four
in $B$ and four in $T$. The same reduction on Y
runs can be made separately. We will show that
the X-run tests force all sixteen coordinates to
vanish. In particular $T=0$. At this point (33)
differs from purely forbidden emissions only by
a telescoping site map on the two ends of a bond.
The [general rank proof](FLIPS.md) then applies
to the whole operator including the Y emissions.
## Three necessary equations

On a uniform X triple put
$$
 G=D_{12}+F_{23},\quad H=V^\dagger G^{-1}V,\quad
 H^l=\tfrac12\operatorname{tr}_3 H,\qquad
 H^r=\tfrac12\operatorname{tr}_1(H-H^l_{12}).
$$
Identities on the unused legs are implicit. $G$ is
positive definite by the adjacent-test bound.
On a long uniform ring any Pauli string in $H$
nontrivial on both outer sites of the triple occurs
in only one translate and cannot be canceled by a
bond. Thus we need
$$
                H-H^l_{12}-H^r_{23}=0 .
$$
The bounded XX bond must then equal $H^l+H^r$
modulo a scalar and a gradient, by the same Pauli
argument on pairs. The gradient telescopes to the
two endpoints of an X run.

Next take runs of length at least seven. Introduce
the two isometries
$$
 U_R=I_4\otimes(|01\rangle,|10\rangle),\qquad
 U_L=\tfrac1{\sqrt2}(|00\rangle-|11\rangle,
                  |10\rangle-|01\rangle)\otimes I_4 .
$$
On the last two free X bits followed by the head,
and on the wall followed by the first two free X bits,
respectively, the residuals to be tested are
$$
\begin{aligned}
 R_X&=U_R^\dagger\big[
 H_{123}-V_{123}^\dagger(G_{123}+D_{34})^{-1}V_{123}
            +(H^l-A^\dagger D^+ A)_{23}\big]U_R,\\
 L_X&=U_L^\dagger\big[
 H_{234}-V_{234}^\dagger(G_{234}+F_{12})^{-1}V_{234}
            +(H^r-B^\dagger F^+ B)_{23}\big]U_L .
\end{aligned}
$$
Indeed the interior flip next to the endpoint
now sees the additional exterior test. At the
endpoint the interior summand is absent, leaving
the unused $H^l$ on the last pair or $H^r$ on the
first pair. The actual endpoint return uses $A$ or
$B$ and a single isolated cost. All other terms,
including returns on the Y side, cancel in the
bulk or are trivial on these free bits. Consequently
$$
 R_X-I_4\otimes\tfrac14\operatorname{tr}_{12}R_X=0,\qquad
 L_X-\tfrac14\operatorname{tr}_{34}L_X\otimes I_4=0 .
$$
The traces are over the free bits. These conditions
include off-diagonal entries in the allowed boundary
labels.

## Positive quartic certificate

The three matrices give $192$ complex equations
$Ex=0$ with $x_{ij}=\bar w_i w_j$ in the sixteen
complex coordinates $w$ above. The program makes an
extra invertible linear change of coordinates to
improve conditioning, checking its determinant.
Take any complex $192$ by $256$ matrix $M$ and
$256$ by $256$ matrix $N$. Write
$$
 C=E^t M-\mathcal F(NN^\dagger),\qquad
    \mathcal F(B)_{ij,kl}=B_{ji,kl}.
$$
On every solution,
$$
            x^t Cx=-x^\dagger NN^\dagger x\le0.
$$
Regroup $C_{ij,kl}$ with row $(i,k)$ and column
$(j,l)$, then sum over all distinct orderings of
each unordered pair. The Hermitian part $H_4$ of
the resulting $136$ by $136$ matrix has quadratic
form $\Re(x^t Cx)$ on $(w_i w_k)_{i\le k}$. Therefore
$H_4>0$ forces $w=0$.

The search alternates projections using a numerical
row space of $E$ and the negative spectral part of
a reshaped trial matrix. Only the final multipliers
are used in the proof. Rebuild the equations and
certificate in complex balls at 120 bits, taking
the chosen floating entries as dyadics. For a
numerically chosen congruence $S$, every absolute
row sum of $S^\dagger H_4 S-I$ is certified below
$10^{-6}$. This proves positivity and invertibility
of $S$. Neither a numerical rank nor convergence of
the search is assumed.
## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 cancel.py`
here with NumPy, SciPy and python-flint (tested
with 0.9.0), assertions enabled. The [program](cancel.py)
constructs all four proofs in about twenty seconds
on the test machine. See [the verification log](cancel.txt).
Numerical rank estimates and iteration counts are
diagnostics only.

Codex GPT-6, 2026-12-19. No independent review.
