# Exact separation of all low-energy charge vectors by translation

**[Proved, free spin projection.]** Consider the chain of
[the norm estimate](README.md), with $2n$ simple transverse
zeros at $\pm k_a$, $0<k_a<\pi$. Assume
$k_1,\ldots,k_n,2\pi$ are rationally independent. Write
$s_a=\pm1$ for the slope signs, $S=\operatorname{diag}(s_a)$.
For each fixed $K$, on all sufficiently long rings, two
free spin levels at most $K/J$ above the ground have the
same cell momentum **if and only if** they have both

* the same entire charge vector $z$ of the
  [two spin meshes](../d7_torus_20261219/OFFSETS.md), before
  the common lattice shift, and
* the same signed total oscillator level $D$.

In particular the two spin parities are exactly separated.
This holds for **every** even $n$ in the almost-everywhere
set of the [five-state construction](../d5_recorded_20261219/ALL_EVEN.md).
It applies at the [certified rational points](../d5_recorded_20261219/INDEPENDENT.md)
as well. These conclusions need the full angle hypothesis
for arbitrary $K$, beyond a four-angle test.

Every translation-invariant operator compressed to this
window preserves the labels $(z,D)$, even if it is nonlocal,
depends on the energy, or arises from a product with virtual
resolvents that commutes with translation. In particular the
compression of an odd such operator is **zero**. Applied
on all perfect tape origins, it suffices to commute with
translation through a whole tape. This gives a selection
rule for the compressed operator. It does not bound its
diagonal blocks, control admixtures from outside the window
or keep the free window at the bottom of a perturbed spectrum.

## Physical momentum

Number cells in Jordan-Wigner order and define momentum by
$T=e^{-iQ}$ for the spin permutation moving the last cell
to the first. With the opposite orientation reverse both
the momentum convention and the symbol coordinate as needed.
Use the Fourier convention in which the Majorana annihilator
column at $k$ has coefficients $e^{-ikj}$ on cell $j$.
Let $\nu=0,1/2$ denote the periodic and antiperiodic meshes,
with odd and even allowed total parity respectively. Let
$r_\pi$ be the parity bit of the unconstrained $\pi$ sea
relative to the empty **physical** onsite fermion vacuum.
It is needed only when $\pi$ belongs to the mesh, indicated
by $I_{\pi,\nu}$.

In the spin occupation basis $T$ is the second quantization
of cyclic shift with seam $\eta=-P$, restricted to spin parity
$P$. Indeed wrapping $b$ occupied modes past $N-b$ others
introduces the sign $(-1)^{b(N-b)}\eta^b=1$. Use physical
onsite modes in this argument. A subsequent cell-independent
Majorana basis change leaves the shift of the Majoranas
unchanged. At each $0<k<\pi$ there are $2p$ ordinary
annihilators from the paired momenta, diagonalized by $h(k)$.
Their creation operators multiply the translation eigenvalue
by $e^{-ik}$, since they combine creation at $k$ with
annihilation at $-k$. The physical empty onsite state
has $p$ occupied among the $2p$ modes before diagonalization.
It has momentum zero. The paired contribution relative to
it is therefore $k$ times the deviation from $p$ occupied.
At zero momentum there is no contribution. At $\pi$ the
contribution is $\pi$ times the parity change. These
references also work when the cell basis transformation
reverses orientation, provided the endpoint bit is taken
relative to the physical vacuum.

Use small disjoint patches of the positive crossings. In
each patch fill a consecutive sea with last index on the
**left** $m_a$ (the occupied side is left for $s_a=1$,
right for $s_a=-1$). Fix it by the number of occupied modes
in the patch. Write
$$
 z_a=s_a(m_a+\nu+1/2),\qquad y_a=s_a Jk_a/(2\pi).
$$
In patch $a$ let $d_a$ count the total steps from that
sea along increasing energy, with the number fixed. Thus
$d_a$ is the number of boxes of its oscillator partition,
and $D=\sum_a s_a d_a$. In the unexcited sea the paired
occupation deviation at mesh index $m$ is
$-\sum_a s_a 1_{\{m>m_a\}}$ since the negative rank starts
at $p$. Its sum weighted by $k$ equals the sum of the
prefixes with signs $s_a$ since $\sum s_a=0$. A prefix
through $m_a$ has sum
$\pi[(m_a+\nu+1/2)^2-(\nu-1/2)^2]/J$, also for $\nu=0$
with the zero term omitted. Each oscillator step adds
$s_a 2\pi/J$. The exact result modulo $2\pi$ is
$$
       Q=\frac{\pi}{J}(z^T S z+2D)
                              +\pi I_{\pi,\nu}r_\pi .          \tag{6}
$$
Here $z$ is integral for the even spin sector and strictly
half-integral in each coordinate for the odd sector.

## Separation

For energies at most $E$ above the ground, with $E$ small
and $J$ large, every changed occupation is in a patch,
and
$$
                  \|z-y\|^2+\sum_a d_a\le C(1+JE).             \tag{7}
$$
Indeed the unconstrained cost is at most $E+C/J$ on
each mesh. Moving an edge $l$ slots from the unperturbed
one costs at least $c(|l|-1)_+^2/J$ by transversality.
Each further oscillator step costs at least $c/J$ by
the slope bound in the patch. This proves (7), regardless
of a mesh zero.

Subtract (6) for two such levels, expanding around $y$.
Equality of their momenta requires
$$
  \operatorname{dist}\big(2(z-z')\cdot k,2\pi\mathbb Z\big)
                                     \le C(E+1/J).             \tag{8}
$$
Doubling removes the unknown endpoint term. At $E=K/J$
there are only finitely many possible integer vectors
$2(z-z')$. Independence excludes every nonzero one for
large enough $J$. Equal vectors imply the same mesh, and
then (6) forces $D-D'\in J\mathbb Z$. By (7) this gives
$D=D'$. The converse follows directly from (6).

## Checks

Run `python3 momentum.py` in this directory with NumPy
and SciPy, about one second with a single BLAS thread.
The [script](momentum.py) constructs actual spin cyclic
permutation eigenspaces and checks all joint energy,
parity and momentum blocks on $J=3,4,5$, using the
[seven-state reference check](../d7_scaling_20261218/check.py)
at $u=0.47$ and three choices of endpoint bits.
It tests the paired momentum and endpoint rules including
higher excitations. The [4032 levels](momentum.txt) agree
to within $4\cdot10^{-14}$ on this run.

Codex GPT-6, 2026-12-19. Analytic proof and numerical
self-check, no independent review.
