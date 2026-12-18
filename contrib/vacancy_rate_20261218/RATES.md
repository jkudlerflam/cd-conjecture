# Quantitative control of a cut with specified rank

**[proved]** Use the unrestricted labelled cover hypotheses of
[PACKETS](../vacancy_excess_20261218/PACKETS.md).
Write $s=J/t>0$, use hopping units, and assume $s\to0,\ L\ge1/s$.
Minimize also over occupied number, at zero chemical potential.
Work in a definite minimizing $N$-sector with vector $\Psi$.
In particular $N/L\to1/2$. Write $\Pi$ for the infinite-line
projection onto $-2\cos k<0$, $\omega$ for that Fermi sea.

Use the finite physical chart of PACKETS with origin at a physical
cut $x$, left side $u\le0$, and rank $j$ after counting the particle
at $x$ if present. Let $P_j$ be its projection. Suppress the cut
coordinate. Write
$$
 \phi_j(O)=\sum_x\langle\Psi,P_j O B\Psi\rangle,\qquad
 \|D\|_j^2=\sum_x\|P_j D\Psi\|^2 ,
$$
where $B$ is an arbitrary fixed internal contraction in that
volume. The first expression uses a number-neutral charge operator
translated to the cut. The second also makes sense when the number
changes, by the open-chart convention of PACKETS. Signs for the
CAR are counted from the same exterior particle. All expressions
in a given identity use one chart with exterior anchors far from
the test rank and the operator supports. We use offsets at most
$N/40$, with rank shifts $O(\log(1/s))$. The charts have ample
room. The input and output ranks then agree with their open
counts. No periodic wrap of the label count inside the chart is
needed.

A word below has fixed degree and is a product of creators or
annihilators in packets of bounded $\ell^2$ norm. For the final
approximation the packets have bounded
$\|f\|_{1/4}=\|(1+|u|)^{1/4} f(u)\|_2$ and are truncated at $N/40$
in the chart. We prove for **every fixed** $m$,

$$
       \phi_j(O)=2\,\omega(O)\langle B\rangle+
                          O_m(\log(1/s)^{-m}).                 \tag{1}
$$

All constants can be chosen uniformly in the rank, the contraction
and the input packets within their specified bounds. Fixed degree
and the norm bounds can enter the constants.

## 1. Cutoff and rank estimates

Call an operator of rank bandwidth $d$ one that changes the number
to the left of the cut by at most $d$. If its norm is at most $C$,
then
$$
 \|D F\|_j \le C\left(\sum_{|l-j|\le d}\|F\|_l^2\right)^{1/2}. \tag{2}
$$
Insert the sum of those input projections. By the gap tail in
[PACKETS (1)](../vacancy_excess_20261218/PACKETS.md),
$\|\mathbf1\|_j^2=\langle1+g_j\rangle\le C_0$. Each field has
bandwidth one even if its packet spans many sites.

We need a polynomially small error for a *single* quasiparticle
annihilator. There is a $\kappa>0$, for example $1/1000$, such
that when $\|f\|_{1/4}\le s^{-1/1000}$,
$$
          \|a((1-\Pi)f)\|_j +\|a^\dagger(\Pi f)\|_j
                                                  \le C s^\kappa .       \tag{3}
$$
Here and below apply the projection on the infinite line, then
truncate its output packet in the chart. First truncate the input
at $T=\lceil s^{-1/100}\rceil$ for this estimate. The discarded
$\ell^2$ error is $O(s^{1/400-1/1000})$, harmless by (2).
Cut away energies within $2s^{1/20}$ of zero by a smooth cutoff.
The loss in $\ell^2$ is at most
$C s^{1/40}\sqrt T\,s^{-1/1000}$ by the Fourier supremum bound.
On the remaining dyadic shells $\delta\gtrsim s^{1/20}$, the
packet norm of class (4) in PACKETS is bounded by
$C T^{13}s^{-1/1000}$ by direct differentiation. Apply (5)
there, paying another $C\delta^{-1/2}$ to pass from the averaged
rank norm to one rank. The leading summed error is at most
$C T^{13}s^{-1/1000}s\,s^{-5/40}$. The finite-size error there
is smaller. Changing the final truncation from $N/30$ to $N/40$
is harmless by the same twelve-derivative tail estimate. These
bounds prove (3).

Both Fermi projections are bounded on $\ell^2_{1/4}$. To see
this, use dyadic blocks of $1+|u|$ and the ordinary $\ell^2$
operator bound for adjacent blocks. For blocks of radii $r<R/4$
the unweighted block norm is at most $C\sqrt{r/R}$ by the
$C/R$ kernel bound and Hilbert–Schmidt. Either weight ratio costs
at most $(R/r)^{1/4}$, leaving a summable geometric series. Left
and right restrictions have norm one. Thus (3) applies through
any fixed number of these projections to the original packets,
for all sufficiently small $s$. Truncating to the chart at any
intermediate step changes them by $O(N^{-1/4})$ in unweighted
norm for fixed inputs, by the weight bound.

## 2. Many transfers with the same change of rank

Set $k_F=\pi/2$. Choose disjoint left and right unit packets
$l_i,r_i$ respectively on $[-2A_i,-A_i)$ and $[A_i,2A_i)$,
each proportional to $e^{i k_F u}$ on its support. Use integer
$A_i=A_1 q^{i-1}$, with $A_1,q$ sufficiently large fixed
integers. Retain $k$ pairs up to $2A_k\le s^{-1/1000}$, so
$k\asymp\log(1/s)$. The following bounds are uniform.

* Each diagonal projection matrix element on these packets is
  $1/2$: off-diagonal entries cancel in pairs at $k_F=\pi/2$.
  The magnitude of the cross projection within a pair is bounded
  below by a positive constant and above by $1/4$. Indeed the
  nonoscillating part has magnitude
  $(2\pi A_i)^{-1}\sum_{a,b}1/(a+b)$, between $1/(9\pi)$ and
  $1/(4\pi)$ for large $A_i$. The alternating part is $O(1/A_i)$
  by summing first in $a$. Adjust a packet phase to make
  $\omega(a^\dagger(l_i)a(r_i))$ real and positive.
* Across different scales the absolute entries are bounded by
  $C q^{-|i-i'|/2}$ from the kernel bound. By taking $q$ sufficiently
  large, both lists of $2k$ packets projected by $\Pi$ and by
  $1-\Pi$ have Gram matrices bounded above and below by fixed
  positive multiples of the identity, by row sums. The two lists
  are mutually orthogonal.

Orthonormalize each projected list. The resulting $4k$ orbitals
have weighted norm at most $C\sqrt{k}(2 A_k+1)^{1/4}$ by the
bounded Gram inverses and the weighted estimate above. Thus each
satisfies (3). Truncate to the finite chart, and orthonormalize the
whole list by the inverse square root of its Gram matrix. This last
change, including the truncation, is $O(k^C N^{-1/4} s^{-1/4000})$
in usual norm, since the Gram matrix differs from the identity by
at most that much up to a polynomial in $k$. The estimate on a
single quasiparticle in (3) persists by (2). Declare the first
$2k$ orbitals occupied and the remaining $2k$ empty in this
finite subspace. Their span contains every original $l_i,r_i$,
since summing each pair of complementary projections and truncating
recovers the original packet.

Write $Q$ for the projection onto this prescribed filled and
empty configuration of the $4k$ modes, acting as the identity
on all other modes. The estimate
$$
                    \|1-Q\|_j\le C k^C s^\kappa               \tag{4}
$$
follows by telescoping the product of $4k$ occupation or empty
projections. Each missing projector is $b^\dagger b$ for one of
the quasiparticle annihilators $b$. The factors to its left have
operator norm at most one and rank bandwidth at most $8k+1$,
so (2) gives only a polynomial loss. Using an exponential bound
on the expanded polynomial for $Q$ here would be wasteful.

## 3. A high finite difference estimate

Let
$$
 X=k^{-1}\sum_i a^\dagger(l_i)a(r_i),\qquad
 c=Q X Q\big|_{\operatorname{ran} Q},\qquad Y=X-c.
$$
Here $c$ denotes the scalar compression. It is bounded away
from zero by step 2 and the small truncation error. Both $X$
and $X^\dagger$ have norm at most one. $X$ changes the left
charge by exactly one. On the subspace with at most $d$ deviations
from $Q$ in the chosen modes,
$$
                    \|Y\|,\ \|Y^\dagger\|\le C_d/\sqrt k.      \tag{5}
$$
These are norms **on input vectors** in this subspace. The
one-body matrix of $X$ has Hilbert–Schmidt norm $1/\sqrt k$
by orthonormality. Normal order in the chosen particle and hole
basis. The scalar is exactly $c$. The one-body term has norm at
most $d$ times its one-body norm. The two-creator term has norm
at most $C\sqrt{(d+1)(d+2)}$ times its coefficient Hilbert–Schmidt
norm, by exterior multiplication by a two-form and projection
onto alternating tensors. The adjoint has the corresponding
two-annihilator bound. The block matrices have Hilbert–Schmidt
norm at most $C/\sqrt k$. This proves (5).

For a fixed-degree word $F$ with bounded packet norms, $FQ$ has
only a bounded number of deviations. By (2), (4), (5), for fixed
$p$,
$$
       \|Y^p F\|_j\le C_{F,p} k^{(1-p)/2}+C_{F,p} k^C s^\kappa. \tag{6}
$$
Indeed insert $Q$ and $1-Q$ on the right. For the first use
the operator norm bound $C_{F,p} k^{-p/2}$ and its full rank
bandwidth $O(k)$ in (2). For the other term use (4) and the
fixed bandwidth of $Y^p F$. The same estimate holds for the
adjoint powers. It does not require packet supports disjoint from
the $4k$ orbitals.

Let $\Delta u_j=u_j-u_{j+1}$. The iterated commutator, with
$\operatorname{ad}_X P=[P,X]$, gives
$$
 \Delta^p\phi_j(X^p F)
      =\sum_x\langle\Psi,(\operatorname{ad}_X^p P_j)
                                      F B\Psi\rangle .        \tag{7}
$$
One may verify this directly by $X P_i=P_{i+1}X$.
Each commutator is unchanged on replacing $X$ by $Y$. Expand the
commutator and apply Cauchy–Schwarz at the middle projection with
(6) on both sides. The result is $O_{F,p}(k^{1-p/2})$.
An internal contraction commutes through the fields and can be
included in either estimate. The argument covers fixed polynomials
in $X$ multiplying $F$, since each power has norm at most one,
bounded rank bandwidth and can create at most twice its degree
in deviations.

To remove the prefactor $X^p$, take the degree $p-1$ Taylor
polynomial $T$ of $z^{-p}$ at $c$. Then
$1=z^p T(z)+(z-c)^p U(z)$ with bounded polynomial coefficients
depending on $p$ and the lower bound on $|c|$. Apply (7) to
$T(X)F$ and (6) directly to $Y^p U(X)F$. Thus
$$
                \sup_j|\Delta^p\phi_j(F)|\le C_{F,p} k^{1-p/2}. \tag{8}
$$
The weaker exponent for small $p$ is harmless. We will use
arbitrarily large **fixed** $p$.

## 4. From high differences to local matrix elements

Put $c_j=\phi_j(1)$. For a neutral word in the class of (1), move
the first field by splitting it into its Fermi quasiparticle
annihilator and creator parts. Anticommute the annihilator to the
right. Its last term is $O(s^\kappa)$ by (2)–(3) and
Cauchy–Schwarz. The scalar contractions are the ordinary Fermi
contractions, up to the chart truncation errors from step 1.
For the creator $b^\dagger$, use
$\sum_x\langle\Psi,b^\dagger P_j F B\Psi\rangle=O(s^\kappa)$
by the same bound on the left. Split $b^\dagger$ into its two
left charges $d$, one zero and the other $\pm1$. Since
$b_d^\dagger P_j=P_{j+d}b_d^\dagger$, replacing its original
term by this small quantity costs exactly a first rank difference
of $\phi$ on the corresponding word. All new packets are obtained
by Fermi and half-line projections.

Completing the scalar contractions recursively thus gives
$\omega(O)c_j$ plus a finite sum of shifted first differences
of cut functionals of words of no larger degree, with error
$O_O(s^\kappa)$ (or a smaller fixed exponent). Iterate the same
expansion on these words through depth $p$. By (8) and the
weighted bounds in step 1 this yields, with $S u_j=u_{j+1}$,
$$
 \phi_j(O)=
    [\omega(O)+\Delta B_{O,p}(S,S^{-1})]c_j
                           +O_{O,p}(k^{1-p/2}).                \tag{9}
$$
Here the bracket is a finite Laurent polynomial in shifts with
uniformly bounded coefficients. The displayed first term means
$\omega(O)$ times the identity operator. All coefficients are
independent of $j$. The errors from a fixed number of chart
truncations are absorbed by the displayed bound. The estimate
also holds for $O=1$, for which (8) bounds $\Delta^p c$.

Take $O=n_0$, i.e. the occupation just before the cut. Exactly
one cut at the specified rank has that site occupied, so
$\phi_j(n_0)=\langle B\rangle$ exactly, while $\omega(n_0)=1/2$.
Invert the bracket in (9) to finite order by multiplying by
$2\sum_{r=0}^{p-1}[-2\Delta B_{n_0,p}]^r$. The remainder is a
bounded Laurent polynomial times $\Delta^p c$ and is controlled
by (8). Every difference kills the constant right-hand side.
This gives $c_j=2\langle B\rangle+O_p(k^{1-p/2})$. Substitution
into (9), with $p\ge2m+2$, proves (1).
