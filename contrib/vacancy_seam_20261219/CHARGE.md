# Trace-norm decoupling of an interval of fast charge

**[Proved.]** Work on the physical one-vacancy ring in
a translation-invariant state of definite occupied count
$N$ at interior density. Let $H_0$ be its unit hopping
alone. Suppose
$$
               \langle H_0\rangle+2L/\pi\le L\epsilon .        \tag{53}
$$
Use $\epsilon\ge0$. This holds with $\epsilon=O(s+1/L)$
in low states of the preceding near-half problems by
the free-energy comparison and the interaction norm.

At a physical seam write the basis as the binary occupation
word and the ordered list $M$ of all $N$ material letters
starting after the seam. In these coordinates take an
interval $A$ of $\ell$ charge sites at distance at least $r$
from the seam on **both** sides. Let $\omega_A$ denote
the restriction of the half-filled free sea. Then
$$
 \|\rho_{A M}-\omega_A\otimes\rho_M\|_1
       \le C\ell\left((\epsilon+1/L)^{1/4}+r^{-1/2}\right).    \tag{54}
$$
The bound is independent of the size of $M$. Its reference
ordering matters. The first material label here is at the
distant seam, without conditioning on the number of
particles up to $A$.

## Individual fields in the open chart

Drop the hop through the seam at cost $O(1)$. In the open
ordering the remaining hopping is precisely free fermion
hopping on the occupations tensored with identity on $M$.
The two positive traces of
[(2) of INTERVAL](../tagged_vacancy_20261218/INTERVAL.md)
at zero chemical potential are therefore bounded in sum
by $L\epsilon+C$. For this calculation extend the state
by empty sites to a line. Let $\Pi$ project onto the
negative band of $h=-S-S^*$, and write the state as a
vector $\Psi$ using purification. For $x\in A$,
$$
 \|a((1-\Pi)e_x)\Psi\|+
 \|a^*(\Pi e_x)\Psi\|
       \le C\left((\epsilon+1/L)^{1/4}+r^{-1/2}\right).          \tag{55}
$$

Indeed first average the **squares** for the packets
compressed to the open chart over all $L$ centers.
Split each band at energy $\delta$ from its endpoints.
The near part has squared norm at most $C\delta$.
For the far part the sum of all translate outer products
is bounded by the corresponding positive energy divided
by $\delta$, by Fourier transformation. Thus the
averaged squared norms are $O(\delta+(\epsilon+1/L)/\delta)$.
Take $\delta=\sqrt{\epsilon+1/L}$, with large errors
covered by the trivial estimate. At at least half the
centers one can truncate both packets to radius
$\lfloor r/4\rfloor$ without meeting the seam. The cost
in norm is $O(r^{-1/2})$ from the sine kernel.

The squared field norms for these truncated packets
are independent of the center among all centers at
this distance from the seam. In fact each neutral
matrix element, after tracing out $M$, moves occupations
only within the packet interval and keeps the ordered
letters there unchanged. It is the expectation of a
translated physical observable, since the CAR signs in
a neutral product use only the occupations inside that
interval. This also proves independence of the seam
for the reduced local charge state when its interval
does not cross the seam. Taking a center with small
norm in the preceding average and restoring the packet
tails, including the part outside the open chart, proves
(55).

## A rotation with a copy of the sea

Adjoin an independent copy of the infinite free sea
with fields $b$. Use anticommuting copies of the CAR,
which realize the product of the two even states,
and keep $M$ as an ordinary commuting matrix factor.
For $0\le u\le\pi/2$ set
$$
 c_u(f)=\cos(u)a(f)+\sin(u)b(f),\qquad
 d_u(f)=-\sin(u)a(f)+\cos(u)b(f).
$$
For an arbitrary norm-one test on $A M$ it suffices
to consider charge-neutral tests by averaging the
number phase. The joint state and the desired product
are both invariant under this average. Express the
test using the $c_u$ fields on $A$, writing $O_u$
for the result. Its norm stays at most one by the CAR
rotation. At zero its expectation tests $\rho_{AM}$,
and at $\pi/2$ it tests $\omega_A\otimes\rho_M$.

The derivative is a commutator with
$\sum_{x\in A}(d_u^*(e_x)c_u(e_x)-c_u^*(e_x)d_u(e_x))$,
as follows on individual generators and hence on the
whole finite algebra. For each site split $d_u(e_x)$
into its positive and negative band parts. **Each**
part anticommutes with every $c_u$ field and its
adjoint, including projected arguments, since the
two copy directions are orthogonal. It commutes with
$M$ and with the even test $O_u$. Thus in each
expectation one can move the part to whichever end
has the annihilator on the ket or its adjoint on
the bra. The required norms are those in (55) times
$|\sin u|$, since the corresponding $b$ annihilators
kill the added sea. The other field and test have norm
at most one. Integration gives (54) by trace duality.
This argument never sums a matrix expansion of the
test in absolute values. In particular there is no
exponential loss in $\ell$.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
