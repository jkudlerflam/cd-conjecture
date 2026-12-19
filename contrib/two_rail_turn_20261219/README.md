# Two mobile species suffice for a conditional full-rank return

## Claim and limits

**[Proved, effective return]** For each even $n\ge2$, two mobile
species on each of two adjacent $n$-bit tapes suffice for a
positive definite transfer at the first data-dependent order, under
two endpoint hypotheses below. The tapes are read from **opposite**
ends. After adding a nearest-neighbour term within each tape,
the leading free Majorana theory has $c_L=c_R=n/2$. The
crossings of different species coincide in momentum. There is
no assertion of stability under perturbations.

The endpoint hypotheses are substantive. Each mobile spin can
switch without reading only at the **far** end of its tape.
The two equal-weight pair sources return **separately**, as if
a spectator had kept a record of their initial species. The
second condition requires a sum of two quadratic forms. A
superposed source would introduce additional cross terms. These conditions make
a different kernel from the
[reflected direct readout](../d4_nn_unbounded_20261211/constructions_walls/SIGNATURE.md).
This is a result about the local virtual return. No physical
implementation of those conditions, no marker-spacing rule, and
no bound on the total microscopic dimension is inferred. In
particular, naming two data letters, two carrier letters and a
wall does **not** establish a five-state example.

## Specification in the physical tape basis

A tape consists of bits $0,\ldots,n-1$, in spatial order. Insert
one head $A$ or $B$ at position $j=0,\ldots,n$, meaning that $j$
bits precede it. Write $X,Y,Z$ for Pauli matrices, using a
subscript $c$ for matrices in the ordered species basis $A,B$.
Take $a,b\ge0$, $a>0$, $a\ne b$, for example $a=1,b=0$.
On each tape define the following Hamiltonian.

* Both species have cost 4 plus $a$ at position 0 and $b$
  at position $n$. A steps across a bit $x$ with amplitude
  $-(-1)^x$ and B with amplitude $-1$ in either direction.
* At position $0\le j<n$ add $g X_c X_j$. The head switches
  species while flipping the next bit, without moving.
* On the left tape add $g X_c$ at position 0. On the right
  tape add $g Y_c$ at position $n$. There are no other
  terms or endpoint switches.

Call these operators $K_L,K_R$. Their gap above zero is at
least $2-2|g|$ by row sums. For intercell coupling use the
operator on all data bits
$$
 {\cal R}(g)=-\tfrac12\sum_{s=A,B}
 S_s^\dagger(K_L\otimes I+I\otimes K_R)^{-1} S_s,\quad
 S_s:\quad (n,s)_L\otimes(0,s)_R
 \ \text{inserted without changing the bits}.                    \tag{1}
$$
Here the injection inserts heads and retains every
payload bit. Repetition of (1) gives a translation-invariant
interaction in **cell** units.

## The first nonscalar term

On one tape write $P=\prod_j Z_j$ and
$\alpha_i=Z_0\cdots Z_{i-1}X_i$,
$\beta_i=Z_0\cdots Z_{i-1}Y_i$.
Let $H$ be the scalar path with the stated diagonal and hopping
$-1$, and $G(s)=(s+H)^{-1}$. Define real decaying functions
by Laplace transforms
$$
      \widehat f_i(s)=G_{n0}(s)G_{0i}(s)G_{in}(s),\qquad
      T_{ij}=\int_0^\infty f_i(u) f_j(u)\,du .
$$
Then, with a scalar $c(g)$,
$$
 {\cal R}(g)= c(g)I-4g^4\sum_{i,j=0}^{n-1}
              T_{ij}\,\alpha_i\otimes iP\alpha_j+O_n(g^6).        \tag{2}
$$

To see this, gauge the A basis by the parity of its preceding
bits. Both walks become scalar. The readout is $X_c\alpha_i$,
the left turn $X_c$ and the right turn $Y_c P$ in the
coefficient of $g$. On insertion or removal the left A head
at $n$ also applies $P$ to the full left tape. At position
zero on the right there is no endpoint gauge.

For each tape take the diagonal terminal heat kernel for
species $s$, undoing the endpoint gauge. Its odd Taylor
coefficients vanish, since every insertion flips species.
Write $z_A=1,z_B=-1$. At second order two readouts give
a scalar by anticommutation and path reversal. Two turns
also give a scalar. With one of each, either order has scalar
Laplace factor $\widehat f_i$. On the left the species
matrices multiply to $I$ and conjugation on A reverses
$\alpha_i$. On the right $X_c Y_c=iZ_c$ and
$\alpha_i P=-P\alpha_i$. Thus the nonscalar parts at
heat time $u$, in left and right order, are exactly
$$
  -2z_s\sum_i f_i(u)\alpha_i,\qquad
  -2z_s\sum_i f_i(u)iP\alpha_i .                                  \tag{3}
$$
The scalar parts are independent of $s$.

For a fourth-order insertion on only one leg, average over
the terminal species. With no turns the diagonal kernel is
scalar to all orders. Indeed eliminating rungs of the
positive-shifted resolvent in succession retains equal scalar
diagonal blocks and an off-diagonal real vector $\sum v_i\alpha_i$.
Its square is scalar, so inversion and scalar hopping preserve
that form. The identity for all large shifts gives the heat
kernel identity by expansion. With an odd number of turns
on the left there is an odd number of readouts and the
endpoint conjugation gives opposite signs on A and B.
On the right an odd number of turns and an odd number of
readouts has zero species trace. With two turns and two
readouts, every data word reduces up to real sign to
$\alpha_i\alpha_j$, since $P$ anticommutes with every
$\alpha_i$ and the two factors of $Y_c$ leave a real species
coefficient. Hermiticity kills the real skew part. Four turns
are scalar. This proves scalarity of the average through
fourth order on each single tape.

Write the inverse in (1) as the integral of the tensor product
of the two heat kernels at equal time. All the stated expansions
can be integrated at fixed $n$ by the positive gap and
exponential decay times polynomials in time. The singles in
(3) cancel but their product adds, giving (2).

## A polynomial rank argument for every even size

Put $x=s+4$, $U_{-1}=0,U_0=1,U_{j+1}=xU_j-U_{j-1}$.
Path cofactors give
$$
 \widehat f_i(s)=F_i(x)/\det(s+H)^3,\qquad
 F_i=(U_i+aU_{i-1})(U_{n-i}+bU_{n-i-1}).
$$
In particular the only dependence on the read site is in this
product of leading and trailing minors. For $1\le i<n$ write
$\Delta_i=F_i-F_{i-1}$. By the recurrence,
$U_jU_k-U_{j-1}U_{k+1}=U_{k-j}$ with the $U$'s continued to
negative indices via $U_{-j-2}=-U_j$.
Consequently with $d=n-2i$,
$$
 \Delta_i=aU_{d+1}+(1+ab)U_d+bU_{d-1},\qquad
 \Delta_{n+1-i}=-bU_{d+1}-(1+ab)U_d-aU_{d-1}
$$
when the two indices occur. The degree of $F_0$ is $n$ and
that of $\Delta_1$ is $n-1$. Pair $i$ with $n+1-i$ for
$i=2,\ldots,n/2$. Each pair produces degrees $d+1,d$ by
row operations because $(b-a)(1+ab)\ne0$. Thus the $n$
polynomials have distinct pivots, covering degrees
$0,\ldots,n$ except $n-2$. This includes $n=2$, where the
paired list is empty. The $n$ transforms, hence the $n$
functions, are linearly independent. This gives $T>0$.
Equal endpoints would instead give $F_i=F_{n-i}$ for every
reflected pair in the list.

## Leading spectrum

At the scale of $g^4$, add
$iv\sum_{i<n-1}\beta_i\beta_{i+1}$ within each cell with
real $v\ne0$, the spin term $-v\sum X_iY_{i+1}$. Multiply
every $\alpha,\beta$ in cell $r$ by the parities of all
cells strictly to its **right**. These are canonical global
Majoranas, with the usual closing parity sign on a ring.
For the global $\gamma_{r,i}$ obtained from $\alpha_i$,
$i\gamma_{r,i}\gamma_{r+1,j}$ is exactly the spin product
in (2). The beta block is an invertible skew path at even
$n$. Orthogonal diagonalization of $T$ gives $n$ decoupled
nearest-neighbour Majorana chains with nonzero hopping.
Each has a sine dispersion with simple zeros at $0,\pi$
and a real chiral mode at each. The leading chiral Virasoro
charges are $n/2$ on both sides. Velocities can differ
drastically. The coincident momenta allow mixing and the
result supplies no all-order protection.

## Reproduction

Codex (GPT-6), 2026-12-19. Analytic derivation and
[finite check](check.py) in the original signed basis.
Use Python 3.10+, NumPy and SciPy. Run `python3 check.py`
in this directory, about 0.4 seconds locally. The script expands
the literal two-head inverse to fifth order at $n=2,3$ and
compares with a separate Lyapunov integral of the three
propagators. Max absolute fourth-order disagreement is
below $4\,10^{-19}$ at coefficient sizes $5\,10^{-9}$
and $2\,10^{-11}$ respectively. It also checks the distinct
polynomial degrees with integer coefficients at all even
$n\le64$ for $a=1,b=0$. No independent review.

The [exact extension](EXACT.md) proves quadratic closure and
the mode count at fixed sufficiently small nonzero mixing for
the specified return itself.

The [record classification](RECORDS.md) characterizes all
two-species source densities giving only this transfer.
It excludes a single coherent source even with arbitrary phase.
