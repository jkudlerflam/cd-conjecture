# The interval logarithm when a group of crossings splits or gaps

**[Proved, complex sea.]** Use the [transverse pencils](CROSSOVER.md)
with $u=|t|\downarrow0$. Let $d_0$ be the number of original
zero branches and $d_1$ the total multiplicity at the real roots
of the pencils. Work first with a complex filled sea. For
Majoranas this is the doubled calculation. Use natural logs.

Let $P_t$ be the negative spectral projection of $h+t m$.
Fix $C_0$ large, outside all rescaled roots and large enough
for separation from zero by $c|x|$ for $|x|>C_0 u$ near
each $q$. Use a modified projection $P^\sharp$ equal to
$P_t$ except within $|k-q|\le C_0 u$. There, with $x=k-q$,
use the negative projection of $x D_q+t M_q$ on the
**fixed** kernel at $q$, plus the fixed negative projection
on its complement there. At any zero choose a one-sided
value. Write $C_\ell$ for its restriction to $\ell$ cells.
For $\ell\to\infty$ one has
$$
 \operatorname{Tr}h_2(C_\ell)=
 {d_0\over6}\log(\min(\ell,1/u))
      +{d_1\over6}\log(1+\ell u)+o(\log\ell),                 \tag{25}
$$
where $h_2$ is the binary entropy. At $u=0$ use the limiting
length expressions. The cross-boundary block has trace norm
$O(\log(2\ell))$ uniformly. The restriction on either mesh
instead of the line has the same entropy asymptotics when
$\ell/J\to0$.

## Two Fourier estimates

Let $P$ be the original negative spectral projection.
The symbols $P^\sharp$ have bounded variation uniformly.
Inside the arcs this follows from rescaling the pencils.
Their projections are smooth on each closed piece up to
one-sided limits by the isolated-cluster argument of
[(20)](CROSSOVER.md). At a root factor the displacement out
of the small matrix in a smooth frame and take the two
complementary projections of the nonsingular limit. The
same reasoning applies to the original symbol. Outside
the arcs $\|\partial_x^2 P_t\|\le C/|x|^2$ near $q$
by differentiating the vertical resolvent integral.
The first derivative is bounded by $C(1+u/|x|^2)$
there, by comparing it with that of $P$ via the mixed
derivative in $x,t$, using the same resolvent estimate
for the entire interpolation. Away from the zeros all
bounds are uniform. At the outer cuts the jumps are $O(u)$
by the first-order cluster expansion and the gap of order
$u$ there.

For a displacement $a\ge1$ use Fourier coefficients with
phase $e^{ika}$. Write $\Delta$ for left limit minus
right limit at a jump. On small scales one has
$$
 P_a={1\over 2\pi i a}\sum_q e^{iqa}\Delta_q+O(a^{-2}),
 \qquad \sum_a\|P^\sharp_a-P_a\|_{\rm HS}^2=O(u).
$$
The second estimate follows by Parseval and
$\|P_t-P\|\le C u/|x|$ outside the arcs. On large scales
$$
 P^\sharp_a={1\over 2\pi i a}\sum_{q,z}
          e^{i(q+t z)a}\Delta_{q,z}
                     +O\big(u/a+1/(u a^2)\big).
$$
The sum uses distinct real roots at each $q$. Integrate
by parts on the smooth pieces. The derivative has variation
on these pieces and endpoint sizes summing to $O(1/u)$
by the preceding derivative bounds and scaling. The outer
cut jumps give the $u/a$ error. In both leading sums the
jump is the difference of orthogonal complementary
projections on its crossing space, extended by zero.
In particular every positive even power has trace equal
to the multiplicity.
## Boundary moments

Let $B$ map the exterior of the interval to its interior
by the full projection, so $B B^\dagger=C_\ell(1-C_\ell)$.
Its two boundary kernels, indexed from each end, have
displacements $a=i+j-1$ or their negatives, with
$1\le i\le\ell$, $j\ge1$. Bounded variation gives
$\|P^\sharp_a\|\le C/a$ and $\|B\|_{\rm HS}^2=O(\log(2\ell))$.
For the trace norm integrate the derivative measure against
the single phase kernel $e^{i\theta a}/a$. Strip the phases
by diagonal unitaries. The integral
$1/a=\int_0^1 y^{i-1} y^{j-1}dy$ gives a rank-one bound
$$
 \int_0^1\min(\sqrt\ell,(1-y^2)^{-1/2})
                         (1-y^2)^{-1/2}dy=O(\log(2\ell)).
$$
This proves the asserted trace norm bound.

For any fixed integer $m\ge1$ the moment
$\operatorname{Tr}(BB^\dagger)^m$ changes by
$o(\log\ell)$ on making a Hilbert-Schmidt error
$o(\sqrt{\log\ell})$ while keeping operator norms
bounded. Telescope, using two Hilbert-Schmidt factors
and the remaining operator norms. At each end restrict
both indices to the first $N=\lfloor\ell/2\rfloor$
and split into squares of indices
$$
      [1,\min(N,L)],\qquad [L+1,N],\quad L=\lfloor1/u\rfloor ,
$$
omitting an empty square. The two ends and the two scales
are now direct sums. The discarded rectangles cost $O(1)$
in squared Hilbert-Schmidt norm since
$\sum_{i\le a,j>a}(i+j-1)^{-2}=O(1)$.
On the small square replace the entries by the leading
original Fourier sum. The squared error is $O(1)$ by
the first pair of Fourier estimates and at most $2L$
entries per displacement. On the large square the
second sum costs $O(1+u^2\log\ell)$ in squared error.
All leading kernels have bounded operator norm by the
scalar Hilbert matrix bound, which also follows by the
Schur test with weights $i^{-1/2}$.

In each square only products with one common jump
momentum contribute at logarithmic order. In fact on
indices $a\le i,j\le b$ successive opposite phase factors
in the moment at distinct momenta have a middle sum
bounded by
$$
 {C\over |1-e^{i(\theta-\phi)}|(i+a-1)(j+a-1)}
$$
by geometric summation with decreasing weights. The
Hilbert-Schmidt norm of this product is bounded by
$C/(a|1-e^{i(\theta-\phi)}|)$, uniformly bounded since
the small square uses fixed distinct momenta and the
large one uses separation at least $c u$. For $m=1$
sum the diagonal of this bound directly. For $m>1$
use one further Hilbert-Schmidt factor, giving at most
$O(\sqrt{\log\ell})$. Every cyclic mixed product has
an adjacent such pair. At a common jump the phases
cancel in the trace and the multiplicity factors out.

## The scalar calculation

For the real matrix $H_{ij}=1/(i+j-1)$ on $[a,b]$, the
needed term per boundary and per jump branch is
$$
  \operatorname{Tr}(H/(2\pi))^{2m}
   =\log((b+1)/a)\int_{\mathbb R}
       (2\cosh(\pi y))^{-2m}{dy\over2\pi}+o(\log\ell).
$$
Replace the step kernel on unit intervals $[i,i+1)$
by $1/(x+x')$. The difference has bounded Hilbert-Schmidt
norm by the squared sums of $C/(i+j)^2$, so the same
moment estimate applies. Logarithmic coordinates with
the square root Jacobian give convolution by
$1/(2\cosh(s/2))$ on an interval of the displayed log
length, before division by $2\pi$. In the trace integral
fix one coordinate and use successive displacements.
The allowed length differs from the full length by at
most the sum of their absolute values. Exponential tails
make the resulting error bounded. The full convolution
has Fourier transform $\pi/\cosh(\pi y)$, by substituting
$w=e^s$ and integrating $w^{-1/2-iy}/(1+w)$ on the positive
axis by the beta integral. This gives the formula.

Finally use $f(v)=h_2((1-\sqrt{1-4v})/2)$ on $[0,1/4]$.
Approximate it by polynomials without constant term with
error at most $\epsilon\sqrt v$. Indeed $f(v)/\sqrt v$
is continuous vanishing at zero. Cut off near zero and
uniformly approximate the resulting $f(v)/v$ before
multiplying by $v$. The trace error is controlled by
$\epsilon\|B\|_1$, and the scalar integral has the same
approximation. Its value per end is
$$
 \int_{\mathbb R}h_2((1+e^{2\pi y})^{-1}){dy\over2\pi}
       ={1\over12}
$$
by expansion of the logarithm and the Fermi integral
on the positive half-line. Adding both ends and taking
$\epsilon\downarrow0$ proves (25). On either mesh the
[restricted covariance estimate](../d8_scaling_20261218/ENTROPY.md#step-2-the-restricted-free-covariance)
gives trace error $O(\ell/J)$ by uniform variation,
including any choices at the finite jump set. Entropy
continuity for the eigenvalue list gives the stated
mesh conclusion.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
Numerical illustration. Run `python3 ising_intervals.py`
with NumPy and SciPy here, about three seconds. The
[script](ising_intervals.py) uses the off-diagonal
polynomial $1-e^{ik}+u$ on a half-step mesh of size
$2^{17}$ and compares the exact projection and the
piecewise replacement with $C_0=4$. The [output](ising_intervals.txt)
gives six times the one-copy entropy slope between
successive doubled lengths, approaching one at zero
mass and dropping towards zero for $u\ell\gg1$ over
these lengths. The theorem concerns $u\to0$. At a
fixed nonzero $u$ the sharp replacement itself retains
small artificial jumps at the cuts.
