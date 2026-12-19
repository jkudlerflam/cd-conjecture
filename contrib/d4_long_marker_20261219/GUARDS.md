# Long markers with compulsory end bits on four states

**[Proved, successive limits on each fixed ring.]**
For every $n\ge3$, a one-site translation invariant
nearest-neighbour Hamiltonian at physical $d=4$
selects precisely arbitrary data and length-$n$
carrier runs with prescribed guards. Each isolated
carrier still has both internal states at finite
energy. This is a new bond. The [finite coupling
result](README.md) has no guard tests.

Use a ring of length $L\ge5$, with the physical
letters $0,1,A,B$. Take $0<t<1$ and the functions
$r,s,R_k,\Delta_k$ of [(2)](README.md#a-polynomial-choice-of-scales).
Write $c=1/(1+r)$, so $R_2=2c$, and use the same
positive bond $D$ with kernel among carrier pairs
given by AA. Put
$$
 T=a|BB\rangle\langle 0A|+b|BA\rangle\langle A0|
                      +c(|BA\rangle-|AB\rangle)\langle AA|.
$$
For any fixed extra Hermitian bond sum $K$ set
$$
 H=\sum_i[(\sqrt U I-T)^\dagger D(\sqrt U I-T)]_i
       +m N_C+(p-m-2c)N_{AA}+K .                                 \tag{6}
$$
All products in the brackets are on one bond.
Split site prices equally. Take $U$, then $a$, then
$b$ to positive infinity. In the indicated basis
with $K=0$ this uses seven reversible pairs, six
diagonal bond entries and two equal site costs.
The six parameters after setting the end flip
unit are $U,a,b,t,m,p$. There is a substantial
scale hierarchy.

## Whole finite-energy operator

Call words **regular** when AB, BA, BB are absent.
Call them **guarded** if also
$$
       0AA,\ A0A,\ B0A,\ AA0,\ A0B                               \tag{7}
$$
are absent, with cyclic checks. Thus every run of
length at least two is all A and has bit 1 on
both sides, possibly shared. On the guarded space
the limiting operator is the compression of $K$
plus independent run costs
$$
  f(1)=m,\qquad
  f(k)=m+p(k-1)-R_2-R_{k-1}\quad(k\ge2).                          \tag{8}
$$
The all-data ring costs zero and the all-A ring
costs $pL$ before $K$. All other levels escape to
positive infinity. In particular the last bond of
a run relaxes separately. Using $R_k$ unchanged
would give an incorrect spacing cost.

For $K=0$ choose
$$
 p=(\Delta_{n-2}+\Delta_{n-1})/2,\qquad
 \sigma=(\Delta_{n-2}-\Delta_{n-1})/2,\qquad
 m=R_2+R_{n-1}-p(n-1).                                          \tag{9}
$$
By strict concavity $f(n)=0$, $f(k)\ge\sigma|k-n|$
for $k\ge2$, and $m\ge(n-1)\sigma$ since $R_2\ge
p+\sigma$. Also $p>\sigma$. This selects every
concatenation of $A^n$ runs with at least one
intervening bit and guard 1 at each end, including
the empty marker set. The gap in this compression
is at least $\sigma$. The choice $t=1-1/(n-1)$
gives $\sigma\ge1/[64(n-1)]$ by (3). An alternative
small example at $n=4$, $t=1/2$ has
$r=4/5,\ p=20/27,\ m=8/9,\ \sigma=4/27$.

## Three eliminations

The first limit is the regular space. Let $T_0,T_1,T_2$
be the three terms of $T$ with the first two factors
$a,b$ omitted. For regular $\psi$ define $R^{(j)}\psi$
to be the orthogonal projection of
$(D_i^{1/2}T_{j,i}\psi)_i$ off the range of
$x\mapsto(D_i^{1/2}x)_i$. The surviving square term is
$$
               \|(aR^{(0)}+bR^{(1)}+R^{(2)})\psi\|^2 .
$$
Indeed the complement of the regular space has strictly
positive $\sum D_i$. Writing the high amplitude as
$x/\sqrt U$ and minimizing the resulting sum of squares
gives exactly this expression.

The same elimination applies to any fixed finite
matrix $(aA+B)^\dagger(aA+B)+W$ with $W$ fixed and
Hermitian. In $\ker A$ and its complement the large
block has inverse $a^{-2}[(A^\dagger A)^{-1}+O(1/a)]$
at bounded spectral parameter, the mixed block is
$a A^\dagger B+O(1)$ in the direction into the
complement, and the small block is the compression
of $B^\dagger B+W$. Thus the limit on $\ker A$ is
$W$ compressed plus the square of $B$ projected off
$\operatorname{ran} A$. Congruence of the Schur
complement gives eigenvalue counts and the high
component of bounded states is $O(1/a)$. This
justifies successive use without exchanging the limits.

Let $\mathcal P_0=\ker R^{(0)}$ in the regular space.
The next space $\mathcal P_1$ consists of $\psi\in
\mathcal P_0$ with $R^{(1)}\psi\in\operatorname{ran}
R^{(0)}$. The final square on $\mathcal P_1$ is
$$
 \min_{x,\ u\ {\rm regular},\ v\in\mathcal P_0}
 \sum_i\left\|D_i^{1/2}
       (x-T_{0,i}u-T_{1,i}v-T_{2,i}\psi)\right\|^2.               \tag{10}
$$
Here $x$ is one vector on the full ring, shared by
all edges.

### Two exact kernel tests

For a zero of the first square, at each charged
word $y$ the number $x_y$ must equal the target
coefficient at **every** charged pair of $y$,
since $D$ is invertible on AB, BA, BB. An emission
$0A\to BB$ flanked by A on either side gives
another charge AB or BA, requiring zero there.
If preceded by B, the extra BB would have to
erase to $0A$, leaving AB, which is irregular.
Thus the input amplitude is zero in each of the
first three forbidden cases in (7). There is no
other obstruction since all remaining emissions
create a single charge. This proves exactly the
first three exclusions for $\mathcal P_0$.

For the second test allow any regular auxiliary
input for $BB\langle0A|$ as in (10). A remaining
$A0\to BA$ with A preceding or B following
gives an additional AB, whose target is still
zero. This forces precisely the last two exclusions.
Preceding B was already impossible by regularity,
and following A by the first test. Every surviving
emission has one charge. Hence $\mathcal P_1$
is exactly the guarded space and even $R^{(1)}$
itself vanishes on it.

### Residual square and the lost bond

For each guarded word and each open run $A^k$,
$k\ge2$, the targets of $T_2$ on that run lie in
the same carrier layout with one B there. Other
runs are unchanged. The metric $\sum D_i$ preserves
the layout, data and the number of B's on each
run. These one-B blocks are disjoint across input
words and marked runs. All other runs of length
at least two in such a block are unchanged A's.

On the marked run, with $x_j$ the amplitude for
the B at position $j$, minimize on consecutive
edges the form with matrix
$\left(\begin{smallmatrix}1&-r\\-r&1\end{smallmatrix}\right)$
on the two components $(x_j,x_{j+1})$ minus target
$(c,-c)$ times the input amplitude. No $T_0$
column enters since it requires BB. A $T_1$
target for BA on edge $j$ requires the preimage
with letter $j+1$ replaced by 0. Except at
$j=k-1$ this contains $0AA$ or $A0A$ (in fact
the preceding A and following A suffice), so is
excluded from $\mathcal P_0$. On the last edge
it is allowed, since the next site is guard 1.
Therefore the first component of the last target
is adjustable. Its second component is met by
$x_k$. This removes the entire last square.

These separate minimizations are attainable together.
The compensating preimage on the last edge of a run
of length at least three has a unique new violation
$AA0$. Its other $A0$ emissions, if present, are
on isolated carriers with no adjacent charge.
Their single rows can always be matched by $x$.
A length-two run needs no adjustment, since its
one edge has two free components. These facts also
show that the same auxiliary coefficient cannot
be required by two different marked runs or input
words. For the all-A ring every preimage is excluded
and the source from summing the edges telescopes.

The remaining $k-2$ edges give the ordinary minimum
on $k-1$ carrier sites. The target norm squared
per edge is $2c$, and applying its metric to
$(c,-c)$ gives $(1,-1)$, telescoping to the two
ends. Thus this minimum is $2c(k-2)-R_{k-1}$
by the [one-B inverse](README.md#uniform-estimate-on-every-run),
also zero at $k=2$. The all-A ring gives $2cL$.
Restoring the diagonal terms proves (8).

## Check

Run `python3 guards.py` with NumPy installed for
[the common module](runs.py), about three seconds.
The [test](guards.py) checks all regular necklaces
on 5–10 sites, including both zero-row witnesses
and the complete normal equations of (10) with
rational amplitudes at $t=3/4$. The residual is
paired against all final input columns as well.
[Output](guards.txt).

Codex GPT-6, 2026-12-19. No independent review.

The [finite-scale local rotation](LOCAL_ROWS.md)
retains the same short-run energies with uniform
control of the error and of the high prices in
the configuration basis.
