# The full logarithmic crossover in moving qubit intervals

**[Proved.]** For the physical nearest-neighbour chain
$$
      XY+((2/\pi)g+h)YX+gZZ
$$
use invariant thermodynamic ground states. Set
$p=|g|\to0$, $\lambda=\log(1/p)$, $\gamma=p^2\lambda$
and let $\tau=h/\gamma$ vary in any fixed bounded set.
For $1\ll\ell\ll\lambda$ the von Neumann entropy on
$\ell$ consecutive microscopic qubits satisfies
$$
 S(\ell)=\frac16\log\ell+
     \frac16\log\big(1+\min\{\ell,1/|\tau|\}\big)
                                   +o(\log\ell).                \tag{86}
$$
Use $1/0=\infty$. For instance if $|h|=\gamma\ell^{-a}$
with $0\le a\le1$, the logarithmic coefficient is
$(1+a)/6$. The full $1/3$ already holds for
$|h|\ell=O(\gamma)$. This is a joint limit of entropy
and couplings. It gives no continuous family of
fixed-coupling Virasoro charges.

Use the [ground-state sample bound](SAMPLE.md).
Its occupation estimate and sign measurement are
uniform here. What remains is a uniform free covariance
calculation as the slow reference acquires a small mass.

## A trace estimate on a momentum patch

Let $E$ retain $m$ consecutive cells of a line and
$P$ be an orthogonal Fourier projection. Write
$C=EPE$ on the interval. The singular values of
$E P(1-E)$ are the square roots of the eigenvalues
of $C(1-C)$. Both
$$
 S(C)=\operatorname{Tr} h_2(C),\qquad
 B(C)=\operatorname{Tr}\sqrt{C(1-C)}
$$
therefore change by at most a constant times the
trace norm of a change of the rectangular block.
Here $h_2$ is binary entropy with natural logarithms.
Indeed the scalar functions of a singular value
$x\in[0,1/2]$ are
$h_2((1-\sqrt{1-4x^2})/2)$ and $x$, both Lipschitz.
Use the singular-value sum inequality, padding by
zeroes as necessary. The same comparison works for
the sums of these functions on general contractions
of norm at most $1/2$ between different spaces.

For a smooth symbol $A(k)$ supported on a patch
of length $O(w)$, $0<w\le1$, suppose that
$\|\partial_k^j A\|_\infty\le C_j H w^{-j}$ through
order ten. With $A$ also denoting its multiplier,
$$
            \|EA(1-E)\|_1\le C H\min(1,\sqrt{mw}).             \tag{87}
$$
On each side separately, restricting the inside
rows to distance at least $D$ from **that** cut
gives a bound $CH(1+wD)^{-2}$.

Here is a derivation. At each cut write the positive
distance across it as $1+i+j$ with $i,j\ge0$ the
inward and outward distances. After removing phases
by diagonal unitaries, the kernel equals
$H w F(w(1+i+j))$ or its reflected version. For
derivatives of $F$ through order four the bound
is $C(1+|x|)^{-6}$ by scaling and integration by
parts in the compactly supported Fourier integral.
One can split the largest patches into boundedly
many charts of the circle. Partition both distance
indices into bins of length $\lceil1/w\rceil$.
On the rectangle of bins $a,b$ the rescaled
coordinates within a bin belong to $[0,2]$.
Multiply by fixed smooth cutoffs equal to one there
and expand the resulting function in a two-dimensional
Fourier series on a larger box. Its coefficient sum
in absolute value is $O((1+a+b)^{-6})$, by two
derivatives in each variable. Each Fourier term
is rank one on spatial indices, with norm at most
the square root of the product of the two retained
bin sizes. Matrix entries can be treated separately
since the fibre size is fixed. Including $Hw$ and
summing proves (87), also with the factor $\sqrt{mw}$
when the inside bin is short. For the tail sum only
$a\ge wD/2-1$ occurs, proving the second assertion.

## The massive two-site symbol

Group the slow chain into two-site cells and double as
in [the physical interval proof](INTERVAL.md#entropy-on-growing-intervals).
Up to constant phases the negative projector has
diagonal entries $1/2$ and off-diagonal entry equal
to half the phase of
$$
        (\tau-\sigma z)-(\tau+\sigma z)e^{ik},
       \qquad z=z_*(\tau),\qquad \sigma=\pm1 .
$$
Its squared modulus before phase normalization is
$4(z^2\cos^2(k/2)+\tau^2\sin^2(k/2))$. Put
$\mu=|\tau|/z$. Both bounds on $z$ in the sample
theorem are uniform. For $\mu$ bounded below the
symbol is uniformly smooth, so (87) gives bounded
$S,B$. At $\mu=0$ a site sign gauge gives the
half-circle projector on $2m$ sites. Its entropy
is $(1/3+o(1))\log m$ with $B=O(1+\log m)$ by
[the same free interval calculation](INTERVAL.md#entropy-on-growing-intervals).

Now suppose $0<\mu\le1/4$. Use dyadic smooth
patches at distances comparable to $w$ from $\pi$,
with boundedly many per dyadic scale, and a fixed
partition on the remainder of the circle. Such
patches follow by differences of rescaled cutoffs.
The **difference** from the zero-mass symbol on
each patch satisfies the hypotheses of (87) with
$H=C\min(1,\mu/w)$. Indeed after dividing the
complex expression by $z$, rescaling distance by
$w$ and dividing by $\max(w,\mu)$, the modulus
stays bounded below on the rescaled patch and all
fixed derivatives are bounded. For $\mu\le w$
differentiate the normalized phase in the signed
mass variable between zero and its given value.
This gains the factor $\mu/w$ for the difference
and its rescaled derivatives. These same estimates
give bounded total variation uniformly. On the
outer patches sum derivative integrals for the
difference, using $\sum_{w\ge\mu}\mu/w=O(1)$,
and on the inner patch of radius $O(\mu)$ use the
smooth massive symbol at scale $\mu$.

For $m\le1/\mu$ apply (87) and sum
$$
     \sum_w\min(1,\mu/w)\min(1,\sqrt{mw})=O(1).
$$
The sums converge in trace norm at each cut.
Thus $S,B$ differ from their massless counterparts
by $O(1)$ throughout this range.

For $m\ge m_0=\lfloor1/\mu\rfloor$, keep the first
$\lfloor m_0/2\rfloor$ inside rows at each respective
cut, setting all other entries of that side's block
to zero. These two row sets are disjoint. Up to row
and column isometries this retained block is identical
for all such $m$, consisting of the direct sum of the two
truncated half-line blocks. Its norm is at most $1/2$
since the two individual blocks are compressions.
The removed part costs $O(1)$ in trace norm by the
tail estimate, now decomposing the **massive symbol**
into one smooth patch at scale $\mu$ and patches
$w\ge\mu$ of amplitude $O(1)$. The sum of
$(1+w m_0)^{-2}$ is bounded. This also applies at
$m=m_0$, so $S,B$ differ by $O(1)$ from the values
at $m_0$. We have proved uniformly
$$
 \begin{split}
 S(C)&=\tfrac13\log(1+\min(m,\mu^{-1}))+o(\log m),\\
 B(C)&=O(1+\log m).
 \end{split}
$$
The first error follows even along sequences where
the effective length stays bounded, by the bounded
short-interval entropy. In the direct-sum description
only the distances to the two respective cuts matter.

## Returning to physical qubits

The active species contributes one more doubled
half-circle entropy. By (84) the summed particle and
hole error on the interval is $O(\ell/\lambda)$
in each measured state after even translation
averaging. The grid comparison of [Step 2](../d8_scaling_20261218/ENTROPY.md#step-2-the-restricted-free-covariance)
uses only bounded variation, hence is uniform by
the symbol bounds above. Its trace-norm covariance
error is $O(\ell/N)$ with $N\sim\lambda^4$.
The middle-mode argument of Step 3 uses the two
vanishing errors and $B(C)=O(\log\ell)$ only.
It therefore transfers the free entropy to within
$o(\log\ell)$ in this regime. Divide the doubled
answer by two. Dropping at most one site to make
a whole number of cells, changing $m$ to $\ell$
and $\mu$ to $|\tau|$ in the logarithm each cost
$O(1)$. The mixture, parity and seam costs are
as in (85). This proves (86).

## Checks

Codex GPT-6, 2026-12-19. No independent review.
Run `python3 crossover.py` with NumPy in under a
second here. The [test](crossover.py) evaluates the
doubled free slow entropy and boundary trace at
the indicated lengths by singular values of the
off-diagonal Toeplitz block. It compares midpoint
grids of 32,768 and 65,536 momenta at the longer
lengths. [Output](crossover.txt). These finite checks
illustrate the reference only.
