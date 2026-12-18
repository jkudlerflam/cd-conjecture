# The fourth-order qubit obstruction for the actual bond

## Claim and status

**[Proved]** The gap-three and gap-four formula in the
[December 11 numerical jet result](../qubit_order4_loophole_20261211/README.md)
holds as an **operator** on every sufficiently long ring, for the
actual uniform Hermitian nearest-neighbour qubit bond with arbitrary
higher Taylor coefficients under its stated lower-order constraints.
This removes the stand-in and random-sampling qualifications on
that formula, including for complex and nonsymmetric coefficients.
The proof concerns the static finite-ring hierarchy on the
blockade branch. No bound on the Virasoro charge of a general
nearest-neighbour qubit chain follows.

Use $n=|1\rangle\langle1|$, $b^\dagger=|1\rangle\langle0|$,
$D_j=\sum_i n_i n_{i+j}$. On a periodic ring of $L\ge9$ sites
write the Hamiltonian, modulo scalars and telescoping differences,
as the sum of the translates of
$$
 v\,n_0n_1+u\,n_0+
 \left(a n_0 b_1^\dagger+b' b_0^\dagger n_1+
 p b_0^\dagger b_1^\dagger+f b_0^\dagger+
 t b_1^\dagger b_0+\mathrm{h.c.}\right).
$$
Here $u,v$ are real. All coefficients are jets in $\epsilon$
through order four. Take $v_0=1$ with the other zeroth coefficients
zero. Assume $a_1=\alpha$, $b'_1=\beta$, $\alpha\ne\beta$,
$p_1=u_1=f_1=t_1=0$, $p_2=p_*$,
$u_2=|\alpha|^2+|\beta|^2$, $t_2=\alpha\bar\beta$, $f_2=0$.
These are the lower-order branch conditions. The order-two
operator on the blockade is $|\alpha-\beta|^2 D_2/2$.
Use uniform $u,t,f$ counterterms and scalar shifts to cancel
the order-three operator and the one-body terms at order four.
All other coefficients through order four are free.

On the subspace $P_2$ of gaps at least three the next reduced
operator is exactly
$$
 K_4=\frac23|p_*-(\alpha^2-\alpha\beta+\beta^2)|^2 D_3
       +|p_*-(\alpha^2+\beta^2)/2|^2 D_4.                         \tag{1}
$$
In particular there are no additional number-changing, correlated
or higher-body terms at this order. If $c_j$ are the two
coefficients, then
$\sqrt{3c_3/2}+\sqrt{c_4}\ge |\alpha-\beta|^2/2$.
Thus removing either constraint forces the other. The three
kernels are exactly the three uniform choices in the earlier
classification. The later hopping and label-exchange coefficients
are separate questions.

## Match all nuisance parameters by one square

Allow a **moving** rank-one form on a bond,
$$
 \gamma |r\rangle\langle r|,\qquad
 \langle r|=\langle11|+A\langle10|+B\langle01|+P\langle00|.
$$
Its coefficients in the displayed physical convention are
$$
 \begin{aligned}
 v&=\gamma(1-|A|^2-|B|^2+|P|^2),&
 a&=\gamma(A-\bar B P),\\
 b'&=\gamma(B-\bar A P),& p&=\gamma P,\\
 u&=\gamma(|A|^2+|B|^2-2|P|^2),&
 t&=\gamma A\bar B,\qquad f=\gamma(\bar A+\bar B)P .
 \end{aligned}
$$
The subtracted constant is $\gamma|P|^2$ per bond. The first
four entries $(v,a,b',p)$ have identity real Jacobian with
respect to $(\gamma,A,B,P)$ at $(1,0,0,0)$. They can therefore
be matched recursively to **every** order available. In
particular $A=\epsilon\alpha+O(\epsilon^2)$,
$B=\epsilon\beta+O(\epsilon^2)$ and
$P=\epsilon^2 p_*+O(\epsilon^3)$.

The difference between the physical sum and the matched squares
is now only a scalar plus the uniform $u,t,f$ terms, starting at
order three. The square calculation below has zero third order
on $P_2$. A third-order difference enters there just through its
compression: in the first Schur elimination the inverse is bounded
and the coupling starts at order one in $\epsilon$. In the
second the inverse has order $\epsilon^{-2}$ and the coupling
starts at order three because $K_2$ is diagonal. Thus even a
third-order off-block cannot enter before order four. The scalar,
$u,t,f$ are read independently from the vacuum energy, one-particle
diagonal, one-step hop and vacuum-to-single matrix element of the
compression. Cancelling order three therefore cancels the entire
third-order difference. The same reasoning makes the order-four
difference exactly its one-body compression at order four. This
proves transfer to arbitrary physical jets once (1) is proved
for the moving square. Scalar references are matched before
taking complements, as usual when subtracting a constant energy.

## Minimize the squares on an arbitrary superposition

Fix all $P_2$ amplitudes $x$, extended by zero off $P_2$.
Eliminate the others by minimizing the quadratic form. This is
the static Schur complement by completing the square. Denote
independent sets (no adjacent pair) by $\mathcal I$. For each
output set $T$ and every occupied bond $i,i+1$ of $T$ the
residual to square is
$$
 r_{T,i}=\psi(T)+B\psi(T\setminus i)+A\psi(T\setminus(i+1))
                    +P\psi(T\setminus\{i,i+1\}).
$$
The common factor $\gamma$ does not change the leading cost.
On all of $\mathcal I$, eliminating the complement first gives
the second-order penalty above: a three-run has two demands
differing by $(\alpha-\beta)$ times the amplitude with its
middle site removed. Each gap two gives one such difference.
Other multi-bond configurations get no first-order demands
from independent sets, and a single bond is free to fit.
Thus the complementary blocks at the two successive steps
have invertible leading coefficients at orders zero and two.
The minimizers have regular expansions, since the second
off-block starts at order three and the first inverse is
bounded. Equivalently one may use formal Schur series on
each fixed ring.

Write $\psi=x+\epsilon y+\epsilon^2 z+\cdots$. On $P_2$ the
corrections vanish. On $\mathcal I\setminus P_2$ the first
corrections $y$ are free variables. All first-order residuals
can be killed on $x$. On a set with just one occupied bond
the corresponding $y$ is
$-\beta x(T\setminus i)-\alpha x(T\setminus(i+1))$.
On any set with at least two bonds $y=0$ because deleting
one endpoint cannot give a set in $P_2$. Consequently the
minimum is $O(\epsilon^4)$ and the fourth-order cost is the
minimum squared second-order residual. Higher coefficients of
$A,B$ multiply first deletions of $x$, hence enter only the
single-bond case, which can be fitted by $z(T)$ exactly.

For multiple bonds the complete list is short. Terms outside
each displayed run are retained in every set and in every
amplitude.

* Two disjoint length-two runs impose the same demand on
  $z(T)$: each removes one endpoint of each pair with the product
  of the two corresponding weights. The order of the deletions
  does not matter, even when some remaining sets are inadmissible.
* For a length-four run at $0,1,2,3$ only the amplitude $x_{03}$
  keeping the two endpoints can contribute. The three demands
  are $\alpha\beta x_{03},(\alpha^2+\beta^2-p_*)x_{03},
  \alpha\beta x_{03}$. Their residual variance gives the
  first term of (1). Each gap three occurs exactly once.
* For a length-three run at $0,1,2$, let $R$ keep sites $0,2$
  and all the exterior, and $x_i$ keep only $i$ in the run.
  The difference of the two residuals after canceling $z(T)$ is
  $$
    (\alpha-\beta)y(R)+(p_*-\beta^2)x_2-(p_*-\alpha^2)x_0.
  $$
  The cost after optimizing $z(T)$ is half its squared modulus.
* A longer run or additional bonds outside any of these cases
  give zero demands. In fact nonzero terms require that removal
  of one endpoint leave an independent set or a single bond
  that can itself be resolved into $P_2$ by one deletion, or
  that removal of a bond leave $P_2$. A length-five run, for
  example, cannot give $P_2$ by two deletions because at most
  two of its five sites can be retained. A triple plus a
  disjoint pair would require deleting the middle of the triple
  to leave just the other pair, but the remaining gap two
  survives. The same test excludes all larger patterns.

The triple variables are the only ones shared between different
output sets. For fixed $R\in\mathcal I\setminus P_2$, draw one
edge for each gap two. Each edge supplies exactly one of the
displayed triple constraints by filling its middle. With only
one edge, $y(R)$ cancels it. With several edges a nonzero
$x_0$ or $x_2$ requires deleting a single vertex covering
**all** the edges. This is possible only for two consecutive
edges with a common center. Otherwise set $y(R)=0$. For two
consecutive edges the sole surviving amplitude $x'$ is obtained
by removing the center. The two targets for
$(\alpha-\beta)y(R)$ are $(p_*-\alpha^2)x'$ and
$-(p_*-\beta^2)x'$. Their minimized cost is
$|p_*-(\alpha^2+\beta^2)/2|^2 |x'|^2$. These stars are in
bijection with gaps four in $P_2$, by inserting the midpoint.
This proves (1) for every vector, including the absence of
off-diagonal entries.

## Provenance

Codex (GPT-6), 2026-12-18. The local residuals and conjectured
coefficients come from the [earlier calculation](../qubit_order4_loophole_20261211/analytic/ANALYTIC.md).
The moving-square match and the simultaneous minimization over
all gap-two graphs are the additional proof here. The argument
is analytic. The earlier independent finite-ring computations
remain useful numerical checks. No new numerical input or
independent review of this proof is claimed.

I also reran `python3 sym_min.py` in the earlier analytic
folder with SymPy 1.14. All five symbolic differences were
zero, in a few seconds. This checks the local algebra, while
the transfer and overlap arguments above address completeness.
