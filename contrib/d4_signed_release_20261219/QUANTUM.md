# Quantum dynamics of the selected four-state tapes

**[Proved at first data order.]** Use the [signed bond](README.md)
with the [scaled schedule](DOUBLE.md) and
$h=\epsilon H$, $H\ge0$, $l=0$. Both sets of upper penalties
work. Take the stated high limits first, then the weak limit at
fixed $L=(n+6)J$, $J\ge3$, $n\ge3$, on any one selected layout.
The complete sixth-order Hamiltonian, up to constants, is
$$
             T=\sum_i K_i-\sum_i D(x_i,x_{i+1}).                 \tag{6}
$$
Here $D$ is the [dissolution interaction](PASSAGE.md) and $K_i$
is the one-tape operator below. With $H>0$ the graph of nonzero
matrix elements of $T$ on the bit configurations is connected.
Thus **every conserved operator diagonal in these bits is
scalar**. With $H=0$ the last bit of each tape is conserved
and the graph is connected within each such assignment.
In both cases single-bit observables on consecutive tapes
have a nonzero commutator at third order in rescaled time.
The tied bond uses eleven reversible pairs with one read
and nine without. One may set $H=1$ without a new parameter.

These are statements on the selected finite-ring coefficient.
They give neither a lower bound uniform in tape length on
the communication strength nor a gapless infrared theory.

## Full one-tape coefficient

Number the cuts of a tape from 0 to $n$ for this calculation.
Use the [injections](DOUBLE.md#fourth-order) $U$ and $F$
(first and second B insertion, writing $F$ for the old $D$).
Let $G_s=K_s^{-1}$ be the unperturbed inverses there, $s=1,2$,
and $V_s$ the internal signed hop plus right read of strength
$H$ preserving the number $s$ of singletons and the stack.
Define
$$
 a=G_1U,\qquad b=G_1V_1a,\qquad c=G_1V_1 b,\qquad
 p=G_2Fa,\qquad z=F b+V_2p .
$$
The second Taylor coefficient of the negative fourth-order
return with $(K_s+\epsilon V_s)^{-1}$ in place of $G_s$ is
$$
        -z^\dagger G_2 z-p^\dagger F c-c^\dagger F^\dagger p .
$$
This accounts for all remaining non-scalar contributions.
Indeed the [middle-state argument](PASSAGE.md#which-paths-enter)
separates dissolution and independent gaps. With one active
gap, only the single-head return, the return just expanded and
a second visit to two heads are possible. To visit two twice,
the singleton counts must run $0,1,2,1,2,1,0$, with only B
moving, giving a scalar. At the middle step any state reachable
after three operations still has its original stacks (possibly
shortened), or has undergone dissolution. No other stack can
be assembled by then. The single-head return is scalar, and
price and energy insertions in the lower returns multiply or
differentiate scalar functions on this layout.

Gauge any singleton A at cut $k$ by $P_k=Z_1\cdots Z_k$,
where $Z$ flips the physical bit, $X|x\rangle=(2x-1)|x\rangle$.
The ordinary hops become scalar. In a single-head conversion
from B to A at $k$, a stationary read or an incoming reverse
hop from $k+1$ gives the same Clifford direction
$$
       \gamma_k=P_k X_{k+1}\quad(k<n),\qquad \gamma_n=P_n
$$
with respective coefficients $H$ or 1. The right guard is 1.
Thus $p^\dagger F c$ is a real sum of products of two
$\gamma$'s, since $p$ has only BB and the single-head
propagations have no contact constraint. Its Hermitian part
is scalar by anticommutation. We may use $K=-z^\dagger G_2z$.

## Two ordinary graphs per binary word

Write $G$ for the scalar one-head inverse with diagonal price
$m+f(3)$, $v_j=G_{j0}$, $t_k=H v_k+v_{k+1}$.
Let $B_{ij}$ be $p$ on BB, the inverse on all $0\le i<j\le n$
with diagonal price $2m+f(2)$ applied to $\mathbf1_{i=0}v_j$.
All graphs use hop $-w$ in one coordinate at a time.
Extend $B$ and $v$ by zero outside their domains.

The vector $z$ has a rear A and front B (L), or rear B and
front A (R). Fix a word $x$ in the gauged coordinates.
Retain all $i<j$ with $j\ge i+2$. Retain $i=j-1$ only if
$x_j=1$ for L, or $x_j=0$ for R. Indeed the physical bit at
contact must be 1, and only a front A reverses that bit.
Write $G^L(x),G^R(x)$ for the corresponding two-head inverses,
with the same diagonal as on BB. On the retained rows set
$$
\begin{aligned}
 Y^L_{ij,k}&=\mathbf1_{i=k}(H B_{ij}+B_{i+1,j}),\\
 Y^R_{ij,k}&=\mathbf1_{j=k}(H B_{ij}+B_{i,j+1})
                     +\mathbf1_{i=0}G_{jk}t_k .
\end{aligned}
$$
These are the amplitudes multiplying $\gamma_k$ in $z$.
The terms in $B$ convert a BB pair by the read or reverse
hop. The last term propagates the A from its conversion at
$k$ to $j$ before inserting a B at 0. Thus with the symmetric
matrix $C(x)=\sum_{s=L,R}(Y^s)^tG^s(x)Y^s$ we obtain
$$
         K=-\sum_{k,l=0}^n\gamma_k C_{kl}(\hat x)\gamma_l .       \tag{7}
$$
The middle factor acts diagonally on the word. In particular
the contact tests must be applied *between* the two prefixes.
## Connectivity and communication

Let $b_*=n$ if $H>0$, $b_*=n-1$ otherwise. In the latter
case both source columns $k=n$ vanish, proving conservation
of the last bit. For $k,l\le b_*$ the R part of $C_{kl}$ has
strictly positive multilinear coefficients in **every** subset
of the $1-x_j$. This follows from the inverse walk series.
The row $(0,n)$ is noncontact and has strictly positive entries
in these columns by $G_{nk}t_k>0$. The noncontact graph is
connected, and each contact can be visited from it and left
again. Concatenate such visits and return to $(0,n)$, using
only the desired contacts. For L the same series gives
nonnegative multilinear coefficients in the $x_j$, allowing
zeros. This includes any tests required at the source rows.

For a flip at $r\le b_*$ the only ordered pairs in (7) are
$(r-1,r)$ and its reverse. Both products have unit magnitude
and opposite signs on any input word by anticommutation.
Thus up to sign the matrix element is the difference of
$C_{r-1,r}$ on the two intermediate words, with the first
$r-1$ bits reversed and bit $r$ set to 1 or 0. As a function
of the other intermediate bits, this forward difference
is **strictly increasing** in each. The L part is increasing
weakly, and the R part is the negative of a polynomial with
positive coefficients in the other complementary bits,
including each linear term.

For $r=b_*$ the L part is zero, since its column $b_*$
vanishes, and the R difference is strictly negative. Thus
the last active bit can always be toggled. For any earlier
$r$ at least one of the two settings of that last active
bit permits a flip of $r$. Toggle before and after as needed.
This generates all changes of active bits. The diagonal
interaction leaves these edges unchanged. Any diagonal
commuting operator must agree at the endpoints of each edge.

Finally let $P=X_{i,r}$, $Q=X_{i+1,s}$ with $r\le b_*$,
$s\le n-2$. Put $V=-D(x_i,x_{i+1})$. The first two
commutators of $P$ with $T$ still commute with $Q$. For
$\operatorname{ad}_T A=[T,A]$ one has
$$
 [\operatorname{ad}_T^3 P,Q]=
       [[K_{i+1},[V,[K_i,P]]],Q] .
$$
Choose on each tape a configuration allowing its indicated
single flip. Between this pair of words and the pair with
both flips made, the displayed matrix element is, up to
sign, four times the two flip amplitudes times the mixed
difference of $V$. It is nonzero by
[strictness](PASSAGE.md#strict-mixed-differences). This also
works at fixed spectator bits when $H=0$.

## Checks

Run `OPENBLAS_NUM_THREADS=1 python3 quantum.py` with NumPy
and SciPy here in a few seconds. The [physical move check](quantum.py)
compares (7) modulo a scalar with the expanded return before
gauging at $n=2,\ldots,5$, $H=0,1/4$, using the original
untied prices. It tests the availability of the flips in
the proof and last-bit conservation without a read.
[Output](quantum.txt). Codex GPT-6, 2026-12-19.
No independent review.
