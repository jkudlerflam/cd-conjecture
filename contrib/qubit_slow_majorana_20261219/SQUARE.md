# A quadratic-form lower bound at the slow Majorana point

**[Proved.]** Write
$$
 A_j=X_jY_{j+1},\qquad B_j=Y_jX_{j+1},\qquad
 s=2/\pi,\qquad
 H=\sum_j[A_j+(s g+h)B_j+g A_jB_j].
$$
Here $A_j B_j=Z_j Z_{j+1}$ and all $A$'s commute
with all $B$'s. Use $p=|g|$ sufficiently small and
positive, $|h|\le1$, and $L\in4\mathbb N$ with $Lp\ge1$.
We prove an inequality on the **entire** physical spin
space. Work below with independent antiperiodic Majorana
seams, indicated by a prime on sums when needed. This
changes only one physical bond, in norm by $O(1)$.
Use the corresponding $B_j$ in
$$
     \widehat B(q)=\frac1L\sum_{j=1}^L e^{-iqj} B_j,\qquad
     q\in\frac{2\pi}L\{0,\ldots,L-1\}.
$$
There are nonnegative real weights $D(q)$ given in (5)
below for which
$$
 H\ \ge\ -sL+h\sum_j' B_j
   -g^2 L \sum_q D(q)\widehat B(q)^\dagger\widehat B(q)
   -C(p^2 L+1),                                                  \tag{1}
$$
with
$$
 D(q)\le \frac1\pi\log_+\frac1{\max(p,|q-\pi|)}+C .               \tag{2}
$$
The constants are absolute. Here $\log_+ x=\max(0,\log x)$.
The proof keeps the commutators of the slow operators.

## Normal and pair terms

Let $x_j=Z_{<j}X_j$, $y_j=Z_{<j}Y_j$.
Then $A_j=-i y_j y_{j+1}$, $B_j=i x_j x_{j+1}$ internally,
with $x_{L+1}=-x_1$ and $y_{L+1}=-y_1$ at the chosen seam.
These operators on the physical spin space give the
same open sum and a bounded change at the last bond.
Write
$$
 y_j=\sqrt{2/L}\sum_{0<k<\pi}
             (e^{ikj}c_k+e^{-ikj}c_k^\dagger),
                   \qquad k\in(2\mathbb Z+1)\pi/L .
$$
The $c_k$ are canonical fermions and commute with the
$B_j$. Up to the seam the active free sum equals
$$
       -s_L L+\sum_k\epsilon_k c_k^\dagger c_k,\quad
       \epsilon_k=4\sin k,\quad
       s_L=\frac2L\sum_k\sin k=\frac2{L\sin(\pi/L)} .
$$
Each $A_j$ has constant term $-s_L$. Replacing $s_L$ by
$s$ in the constants and cancellation costs $O(1/L)$.
The remaining normal-ordered interaction divided by $g$
has the form
$$
     \sum_{k,l} c_k^\dagger J_{kl} c_l+
       \sum_{k<l}\Delta_{kl} c_k^\dagger c_l^\dagger+
       \mathrm{h.c.}\ \text{of the pair term},
$$
where
$$
 \begin{aligned}
 J_{kl}&=-2i(e^{il}-e^{-ik})\widehat B(k-l),\\
 \Delta_{kl}&=-2i(e^{-il}-e^{-ik})\widehat B(k+l).
 \end{aligned}
$$
These formulas follow by moving creation operators
to the left in the Fourier expansion. Extend $\Delta$
by antisymmetry. As an operator matrix on momentum
and the original spin space, $\|J\|\le4$. Indeed
$\widehat B(k-l)$ is a Fourier compression of a block
diagonal matrix of norm one, and the phases are
unitaries. Thus the normal term costs at most $4pN$
after multiplication by $g$, with
$N=\sum_k c_k^\dagger c_k$. The estimate uses the
vector of components $c_k\psi$ and needs no bound
on the number of occupied modes.

## Completing the square

Set
$$
 a_k=\max(p,\epsilon_k-8p),\quad
 T_{kl}=\frac{a_k}{a_k+a_l}\Delta_{kl},\qquad
 b_k=\sum_l T_{kl}c_l^\dagger .
$$
The pair creation part is $\sum_k c_k^\dagger b_k$
since $T_{kl}-T_{lk}=\Delta_{kl}$. Expand the positive
sum $\sum_k a_k(c_k+g b_k/a_k)^\dagger(c_k+g b_k/a_k)$.
This bounds the kinetic energy with coefficients $a_k$
plus both pair terms from below by
$-g^2\sum_k b_k^\dagger b_k/a_k$. To handle the latter,
$$
 -b_k^\dagger b_k=-\sum_l T_{kl}^\dagger T_{kl}
       +\sum_{m,l}c_m^\dagger T_{kl}^\dagger T_{km}c_l .           \tag{3}
$$
In the last sum the reversed product
$T_{km}T_{kl}^\dagger$ gives a positive operator
matrix in indices $(m,l)$. The difference has operator
matrix norm at most $C/L$ for each $k$.

Indeed $T_{kl}=d_{kl}\widehat B(k+l)$ with a scalar
of modulus at most four. Remove these two bounded
diagonal factors. The remaining matrix in $(m,l)$ is
$$
  \frac1{L^2}\sum_{i,j} e^{i(k+l)i-i(k+m)j}[B_i,B_j].
$$
It is $1/L$ times a Fourier compression, up to diagonal
phases, of the matrix with row $j$, column $i$ and entry
$[B_i,B_j]$. This matrix has norm at most four by block
row and column sums. In fact the commutator vanishes
except at cyclic neighbours and each norm is at most
two. This proves the bound also for entangled states
of the two species.

Since $a_k\ge(\epsilon_k+p)/10$,
$L^{-1}\sum_k a_k^{-1}\le C(1+\log(1/p))$ by comparison
to a harmonic sum from either endpoint. Hence the cost
of the commutator in (3) is at most $pN$ at sufficiently
small $p$. Together with the normal cost it fits the
unused kinetic term except at $\epsilon_k\le9p$.
There are at most $C(Lp+1)$ such modes and each loses
at most $6p$, using $c_k^\dagger c_k\le I$. This is
within the error in (1). The remaining negative term
in (3) combines both orders of each pair to give
$$
         -g^2\sum_{k<l}
                     \frac{\Delta_{kl}^\dagger\Delta_{kl}}{a_k+a_l}.
                                                                    \tag{4}
$$
The particular split of the kinetic energy retains the
coefficient of the logarithm.

## The weights

Equation (4) gives (1) with
$$
        D(q)=\frac1L\sum_{k<l,\ k+l=q}
                \frac{4|e^{-il}-e^{-ik}|^2}{a_k+a_l}.             \tag{5}
$$
At fixed $q$, put $x=k,y=\pi-l$, $r=x+y$ and
$d=|q-\pi|=|x-y|$. Then $d\le r<\pi$ and the available
$r$ have step $4\pi/L$. The numerator in (5) is
$16\cos^2(r/2)$ and $\epsilon_k+\epsilon_l$ equals
$8\sin(r/2)\cos(d/2)$. With this original denominator
the summand is at most $2\cot(r/2)\le4/r$.

Above $r=\pi/2$ the factor ten comparison is sufficient.
At $p\le r\le\pi/2$ the original denominator is at least
a constant times $r$ and the change has magnitude at
most $16p$. Thus the new summand is at most
$4/r+C p/r^2$. Below $r=p$ use $8/p$. After division
by $L$ the last region and the $C p/r^2$ error both
cost $O(1)$ since $Lp\ge1$. The remaining harmonic
sum from $\max(p,d)$ gives (2), including the factor
$4/(4\pi)$ from the step. This completes the proof.

Codex GPT-6, 2026-12-19. Analytic calculation. No independent
review. A [finite matrix check](square.py) is described in
[the main result](README.md).
