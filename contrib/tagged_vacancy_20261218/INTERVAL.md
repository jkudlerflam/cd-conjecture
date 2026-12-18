# Uniform kinetic excess on an arbitrary material interval

**[proved]** First step in the [tagged contact theorem](README.md).
The hopping amplitude is one. No gap assumption is made on the charge
or internal variables.

## Cover and twists

There are $N$ cyclically ordered particles at distinct sites of
$\mathbb Z_L$. Keep an absolute material label $j\in\mathbb Z_N$ for
each one, moving it with the particle. Thus an occupied set has $N$
choices of the first label. Include an arbitrary finite internal
Hilbert space $\mathcal K$. Take

$$
 H=H_0+s\sum_j A_j h_j,\qquad A_j=1_{\{g_j=0\}},\qquad
 \|h_j\|\le B,\qquad h_j=h_j^\dagger.
$$

The $h_j$ act on $\mathcal K$ only. $g_j$ is the number of vacancies
following $j$. The hopping $H_0$ has entry $-1$ for a particle
moving one step into an empty site. There is no exchange. This
labelled cover is useful even for a periodic material word. See the
[root audit](../counterexample_audit_20261028/vacancy/REPORT.md)
for the physical quotient. All $h_j$ may vary with the volume.

With a root position and the $N$ gaps the hopping moves one hole
between neighboring gaps with unit amplitude, with a shift of the
root whenever that particle moves. Fourier transforming in the root
position puts a phase on that one link. It can be moved to any other
link by a diagonal change of gauge. It can also be spread uniformly.
The $h_j A_j$ are unchanged. In particular all fixed root-momentum
ground energies differ from the cover minimum by $O(1/N)$.
To see this, in a minimizing sector write the energy of its ground
vector under an extra uniform link phase $u$ as
$E+u I+O(Nu^2)$ with a uniform constant. At $u=\pm 2\pi/N$
the Hamiltonians are gauge equivalent to the original, so $|I|=O(1)$.
Use $|u|\le\pi/N$ for the desired flux. The estimate holds for
arbitrary complex internal terms.

For the physical cyclic quotient, take a direct sum of rotated
material patterns if necessary, with the cyclic change of labels
acting on the internal spaces too. The physical subspace is the
invariant subspace. Its minimum differs from the cover minimum by
$O(1/L)$ at fixed density. Here is a direct check. Diagonalize cyclic
relabelling in the full ground space. Let $r$ be the label of the
first occupied site in $0,\ldots,L-1$. Multiplication by

$$
 \exp\!\left[\frac{2\pi i l}{N}
       \left(r-\frac1L\sum_{x\ {\rm occupied}} x\right)\right]
$$

changes the cyclic character by one of all $N$ roots, up to the
choice of orientation. A positive hop changes the quantity in
parentheses by $-1/L$ modulo $N$, including the hop through the seam,
where $r$ decreases by one. Choose $|l|\le N/2$ to reach the invariant
subspace. The resulting uniform physical phase has size at most
$\pi/L$. As above, the two pure gauges $\pm2\pi/L$ first bound the
linear current by $O(1)$, using the second derivative bound $O(N)$.
All interaction terms commute with these phases. The variational
bound follows. This comparison requires the full covariant family
under relabelling. A single noninvariant pattern has no such quotient
on its own.

## The limiting energy bound

Consider any sequence $L\to\infty,\ N/L\to\rho\in(0,1),\ s\to0$.
Use cover ground states or fixed root-momentum ground states.
The arguments even allow eigenstates at energy $o(1)$ above the cover
minimum. For estimates using a gap gauge we may resolve physical
translations first when considering translation-invariant observables.
Equivalently, use a root outside all blocks in the calculation and
trace out its position. All kinetic links internal to the blocks
then have real negative hopping. The root can be changed consistently
for different blocks. In matrix elements conserving their hole numbers
a change of exterior root translates both endpoints of a matrix
element by the same amount.

Write $r_L=(L-N)/N$, $r=(1-\rho)/\rho$, and introduce

$$
 e(u)=-\frac2\pi(1+u)\sin\frac{\pi}{1+u},\qquad
 k_F=\pi\rho,\qquad \mu=-2\cos k_F,\qquad
 p=e'(r)=\int_{-\pi}^\pi\min(-2\cos k-\mu,0)\frac{dk}{2\pi}<0 .
$$

In particular $e(r)=\mu+(1+r)p$ and $e$ is strictly convex for
$u>0$. Below $p_L,\mu_L$ use $N/L$ in place of $\rho$.
Take $I$ to consist of $m$ consecutive gaps. At fixed
$q_I=\sum_{i\in I}g_i=q$ its open hopping $H_I$ moves $m-1$
particles on $M=m-1+q$ sites between two fixed exterior particles.
The coordinates are the intervening word of holes and particles.
The hopping matrix is exactly the open nearest-neighbor free fermion
hopping, since no particle overtakes another. Write $F_m(q)$ for its
minimum. Uniformly in $m,q$,

$$
 |F_m(q)-m e(q/m)|\le C,\qquad
 D_I=H_I-\mu_L(m-1)-p_L(m-1+q_I)\ \ge0.                     \tag{1}
$$

The first formula follows by summing $-2\cos(\pi a/(M+1))$ for
$1\le a\le m-1$ and using the bounded variation Riemann-sum error
with $M+1=m+q$. The second has a useful exact form. On the infinite
physical line let $h$ have symbol $-2\cos k$ and let $P_M$ restrict
to the open interval. For a state with one-particle density $C_M$,

$$
 \langle D_I\rangle =
 {\rm tr}\, C_M P_M(h-\mu_L)_+P_M^*
 +{\rm tr}\, (1-C_M)P_M(\mu_L-h)_+P_M^*.                    \tag{2}
$$

Indeed the difference of the two positive symbols is $h-\mu_L$ and
the diagonal of the second is $-p_L$. This also treats the empty
interval. One can take expectations conditionally at each $q$.

We will use the following conclusion in the joint limit. The local
gap distributions are tight. In **any** limiting local state, for
each fixed interval with arbitrary center, one has

$$
 \langle H_I-\mu(m-1)-p(m-1+q_I)\rangle\le C_0               \tag{3}
$$

with $C_0$ independent of $m$. In particular the mean of one gap
is uniformly bounded **in the limit**. A finite-volume mean bound
at a prescribed gap is not needed.

### Proof by an auxiliary reservoir of gaps

The cover kinetic minimum is $N e(r_L)+O(1)$, for example by cutting
one link and using (1), and the perturbation norm is at most
$|s|BN$. Thus the ground-state kinetic energy is at most
$N e(r_L)+O(1+|s|BN)$. Average a block $B'$ of $b$ gaps over
positions. Each kinetic link occurs $b-1$ times, and the mean
hole count is $br_L$. From (1) the average of $\langle D_{B'}\rangle$
is at most $C+O(b|s|B+b/N)$. For fixed $b,m$ choose a disjoint
block away from $I$ with this bound up to a factor two, using
positivity and excluding only $O(b+m)$ starting positions.
Consequently, as the volume goes to infinity and $s$ to zero,
then $b$ to infinity,

$$
                         q_{B'}/b\longrightarrow r
                 \quad\text{in probability}.                 \tag{4}
$$

Indeed divide (1) by $b$ and use the nonnegative convexity deficit
$e(u)-e(r_L)-p_L(u-r_L)$, bounded away from zero off every
neighborhood of $r$ including at infinity.

Measure the two hole counts and, on any selected outcomes, replace
the two blocks by open kinetic ground states with redistributed
counts of the same total. Leave the reduced state elsewhere
unchanged, including the internal space. This is an admissible
trace-preserving trial operation. Only four boundary links can
cost a bounded constant, and all affected interactions cost at most
$2|s|B(m+b)$. On unchanged outcomes the two internal kinetic energies
are unchanged. The total expected kinetic saving inside the two
blocks can thus be at most $C+2|s|B(m+b)+o(1)$. This bound uses
the variational principle and is valid even for counts correlated
with the exterior and with one another.

For tightness first use outcomes $q_I>K$ and move $K$ holes to
$B'$. The cost in $I$ is at most $4m$. In $B'$ the cost is at most

$$
 F_b(q_{B'}+K)-F_b(q_{B'})
 \le b[e((q_{B'}+K)/b)-e(q_{B'}/b)]+C .
$$

For fixed $K$ the bracket times $b$ tends to $pK$ in bounded mean
by (4) and the bounded derivative of $e$. The error in this convergence
is still small after insertion of an arbitrary outcome indicator.
Taking the limits in the specified order gives
$(|p|K-4m-C)\limsup\Pr(q_I>K)\le C$ whenever the factor is positive.
This gives tightness. In particular one can pass to a subsequence
of local reduced gap states in trace norm by finite-dimensional
truncation, retaining bounded internal observables as needed.

For (3) use outcomes $q_I\le K$. Reset $I$ to
$q_*=\lfloor mr\rfloor$ and transfer $q_I-q_*$ to $B'$.
Skip the reset if the reservoir is too small, an event of vanishing
probability by (4). Its energy cost is at most
$p_L(q_I-q_*)+C$ up to an error tending to zero in mean for the
finitely many transfers. By (1) and the bounded derivative,
$F_m(q_*)\le\mu_L(m-1)+p_L(m-1+q_*)+C+o(1)$ at fixed $m$.
Adding the two costs and subtracting the old energy in $I$ bounds
the cost from above by $-D_I+C$ on the indicated outcomes, in
expectation with a vanishing error. Thus in any local limit
$\langle 1_{q_I\le K}D_I\rangle\le C_0$ independently of $K,m$.
Monotone convergence proves (3). The order of limits permits a
large reservoir without any condition on the product $sL$.
