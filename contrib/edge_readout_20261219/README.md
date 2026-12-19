# Reading a bit during a hop

## Result

**[Proved, effective two-tape operator.]** A recorded source
can use just nearest-neighbour hops, including some that
flip the traversed bit, instead of separate bulk reads.
The return is exactly quadratic up to a constant. There
is an exact interchange of the strengths of the ordinary
and bit-flipping hops. Under the endpoint hypothesis below
the leading free band has chiral Virasoro charges
$c_L=c_R=n/2$ for **every even** $n\ge2$ in both the
weak and the strong read limits.

This addresses the reader part of the
[five-letter double-wall problem](../d5_double_wall_20261219/RECORD.md).
In particular a bit that cannot be crossed cannot be read.
The endpoint potentials in the theorem are assumptions.
The same stationary order of left and right endpoint
potentials is important. Mirror-reflected profiles have a
[signature obstruction](../d4_nn_unbounded_20261211/constructions_walls/SIGNATURE.md).
This is a conditional interaction on two tapes. It alone
asserts neither physical marker selection nor a microscopic
interacting CFT.

## Specification

The two $n$-bit tapes and the two head species A, B have
the conventions of the [recorded return](../two_rail_turn_20261219/README.md).
Each head occupies a separate site at a position $0,\ldots,n$
counting the bits to its left. Its scalar diagonal is $m$
plus $a$ at 0 and $b$ at $n$. Use these four types of
directed hops, plus their Hermitian conjugates, for each
$x\in\{0,1\}$:
$$
\begin{array}{cc|r}
  \text{in}&\text{out}&\text{amplitude}\\\hline
   A x&x A&-w(-1)^x\\
   B x&x B&-w\\
   A x&(1-x)B&g\\
   B x&(1-x)A&-g(-1)^x .
\end{array}                                                     \tag{1}
$$
Add the far turns $h_L X_c$ at 0 on the left leg and
$h_R Y_c$ at $n$ on the right leg. Use positive definite
leg Hamiltonians $K_L,K_R$, with real coefficients in (1)
and real turn strengths. The closure and interchange allow
different scalar onsite profiles on each leg. For the rank
conclusion use $m=4$, common $a,b\ge0$, $a\ne b$,
$(w,g)=(1,t)$ or $(t,1)$, $h_L=h_R=t$ for all sufficiently
small positive $t$ at fixed $n$. A row bound gives positivity
for $t<1/2$.

Insert the left head at $n$, the right head at 0, without
changing the data. Let $S_{sq}$ be this insertion for species
$s,q$. Use a classical weight $p_{sq}$ with total one,
uniform marginals and correlation $r=\sum p_{sq}z_s z_q\ne0$,
$z_A=1,z_B=-1$. Distinct entries return separately. Consider
$$
      -\sum_{s,q}p_{sq} S_{sq}^\dagger
                 (K_L\otimes I+I\otimes K_R)^{-1} S_{sq}.         \tag{2}
$$

## Exact form and duality

Put $P=\prod Z_i$, $\alpha_i=Z_{<i}X_i$, $\beta_i=Z_{<i}Y_i$
with edge indices $1,\ldots,n$. Gauge the A species by the
parity of the bits before it. The hopping matrix in either
direction on edge $i$ becomes
$$
        E_i=-wI+g\Gamma_i,\qquad \Gamma_i=X_c\alpha_i .
$$
The last sign in (1) accounts for the flipped bit now lying
before A. Far matrices are $D_L=X_c$ and $D_R=Y_c P$.
Each commutes with every $\Gamma_i$. The $\Gamma_i$ are
Hermitian, pairwise anticommuting involutions.

Work separately at the two eigenvalues of $D$. In the Schur
recursion for a shifted terminal resolvent, the inverse of
$uI+\sum v_j\Gamma_j$ stays in the same real linear span,
by reflection of the vector and division by
$u^2-\sum v_j^2$. So does sandwiching it by $E_i$.
Indeed each $\Gamma_{j\ne i}$ is multiplied by $w^2-g^2$,
while $I,\Gamma_i$ map into their joint span. Starting at
the far end proves closure on the near endpoint. This argument
at large shift also gives closure of the terminal heat kernel
by expansion. Recombine the two $D$ values, project on the
injected species and undo the physical terminal gauge.
Only the identity and $D\Gamma_i$ survive, giving
$$
   l_0 I-z_s\sum_i l_i\alpha_i,\qquad
   u_0 I-z_q\sum_j u_j iP\alpha_j
$$
on the two legs at each heat time. Integrating the product
over positive time and using the marginals gives (2) as
a scalar minus
$r\sum B_{ij}\alpha_i\otimes iP\alpha_j$,
where $B_{ij}=\int l_i(\tau)u_j(\tau)\,d\tau$.

For the interchange conjugate in the prefix gauge by the
position-dependent unitary
$V_j=(-1)^j\Gamma_j\cdots\Gamma_1$, $V_0=I$.
Then
$$
 V_i^\dagger E_i V_{i-1}=-gI+w(-1)^{i-1}\Gamma_i .
$$
All scalar diagonals and turns are fixed. The staggering
of the new generators multiplies each terminal vector by
the corresponding signs, since the recursion uses only
the Clifford identities. Equivalently conjugate the bit
at each even index by $Z_i$. At the left injection $V_n$
conjugates every $\Gamma_i$ by $(-1)^{n-1}$ and commutes
with $D$. At the right injection there is no extra sign.
Thus with $J_{ii}=(-1)^{i-1}$,
$$
             B(g,w)=(-1)^{n-1} J B(w,g) J.                       \tag{3}
$$
The interchange changes neither the singular values nor
the definiteness up to a sign.

## Rank for both coupling limits

Take $w=1,g=t$. Each terminal vector starts at one read
and one far turn. Both orders have the same scalar factor,
since the edge insertion is symmetric and path reversal
interchanges the two. For an edge $i$, with
$G=(s+H)^{-1}$ for the scalar path, put
$$
 \widehat f_i(s)=G_{n0}(G_{0,i-1}G_{i,n}+G_{0,i}G_{i-1,n}).
$$
The sign of the two insertions agrees on both legs, so
$B=4t^4 T+O_n(t^6)$ with $T_{ij}=\int f_i f_j$. Only even
orders contribute by species parity. The expansions of
the heat kernels can be integrated by the positive gap.

Write $x=s+4$, $U_{-1}=0,U_0=1$,
$U_{j+1}=xU_j-U_{j-1}$, $L_j=U_j+aU_{j-1}$ and
$R_j=U_j+bU_{j-1}$. If $D=\det(s+H)$, path cofactors give
$$
 D^3\widehat f_i=L_i R_{n-i+1}+L_{i-1}R_{n-i}
                    =D+2L_{i-1}R_{n-i}.
$$
The second equality follows by expanding the determinant
at that edge. For $m'=n-1$ set $F_j=L_j R_{m'-j}$,
$0\le j\le m'$. Its differences are
$$
 F_j-F_{j-1}=aU_{d+1}+(1+ab)U_d+bU_{d-1},\quad d=m'-2j,
$$
by the recurrence with $U_{-k-2}=-U_k$. Pair $j$ with
$n-j$ for $1\le j<n/2$. The latter difference has the
same three coefficients in reverse order with a minus
sign. The pair has pivots in degrees $d+1,d$ because
$(a-b)(1+ab)\ne0$. The middle difference $j=n/2$ is
the nonzero constant $a-b$. Thus the differences span
degrees 0 through $n-2$. The first numerator has degree
$n+1$. The $n$ transforms are independent and $T>0$.

At small fixed $t$ the symmetric part stays positive,
and (3) gives negative definiteness in the interchanged
case for even $n$. On a repeated tape chain add any
nonzero multiple of $i\sum_{j<n}\beta_j\beta_{j+1}$ per
tape. The right-to-left parity strings and definite
sine pencil in the [band argument](../two_rail_turn_20261219/EXACT.md#modes-at-fixed-mixing)
then give $n$ nonzero slopes of each sign, counting
multiplicity. The beta paths are gapped. This proves
the stated leading free count.

## Checks

Run `python3 check.py` with NumPy and SciPy, about four
seconds. The [test](check.py) constructs the ungauged hops,
compares the first six Taylor orders to a separate Lyapunov
integral, and checks the full closure and interchange at
$t=.65$ on two- and three-bit tapes. It also checks the
integer polynomial pivots through even $n=64$ at $a=1,b=0$.
[Output](checks.txt). Codex (GPT-6), 2026-12-19.
No independent review.
