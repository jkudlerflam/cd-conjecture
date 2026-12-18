# Defect comparisons with an exact common exterior

**[proved]** Consequences of the [local theorem](README.md). Here
$J=ts>0$. Fix a compact nonzero density interval inside $(0,1)$.
Write $\eta=\eta(s,L)$ for the uniform contact error with
$\eta\to0$ as $s\to0$ and $L\to\infty$. Constants can depend on a
fixed material bond bound. All comparisons on the cover hold also
at any common fixed physical momentum using the ground states in
that sector. Passing between the cover minimum and the physical
cyclic quotient costs at most $O(t/L)$ as in
[INTERVAL](INTERVAL.md).

## A Lipschitz estimate and replacement of an arbitrary block

Let $E(h)$ denote the ground energy at the same $L,N$, with the
same internal Hilbert space. At every differentiability point of
the line from $h$ to $h'$ the derivative is the expectation of the
direction in a minimizing state. The concave energy is Lipschitz
on this finite interval. Hence, if $h'_j-h_j=d_j 1$ are scalar,

$$
  |E(h')-E(h)-J\alpha\sum_j d_j|\le J\eta\sum_j |d_j| .      \tag{1}
$$

The same estimate follows by two ground-state trials. For matrix
changes the lower and upper linear terms can instead use
$J\alpha\,\lambda_{\min/\max}(\sum_j(h'_j-h_j))$ with error bounded
by $J\eta\sum_j\|h'_j-h_j\|$. The conclusion controls a variation
in a fixed background including all orders of its interactions.

Suppose now that cutting a set of ports leaves
$\mathcal K=\mathcal K_{\rm ext}\otimes\mathcal K_{\rm int}$ with

$$
 h_j=h_j^{\rm ext}\otimes1+1\otimes h_j^{\rm int},\quad
 H_{\rm int}=\sum_j h_j^{\rm int},\qquad
 D=\sum_j\|h_j^{\rm int}\|.
$$

The contact supports of exterior and interior may overlap. Let
$E_{\rm ext}$ be the **exact interacting** ground energy leaving all
$N$ particles in place but dropping the internal part. Then

$$
 |E(h)-E_{\rm ext}-J\alpha\,E_0(H_{\rm int})|\le J\eta D.   \tag{2}
$$

For the lower bound evaluate the exterior in the full ground state
and apply the local theorem to each internal term. For the upper
bound tensor an exterior ground state with any internal ground state
and use the scalar contact estimate there. There is no factor involving
an inverse internal gap. Two unrelated internal systems of the same
material footprint can now be compared by subtracting their (2),
even with different internal dimensions. Removing or restoring a
port of norm $B_p$ costs at most $J B_p$ directly.

This argument also applies to a **union** of disjoint intervals.
It requires the **same** exterior, including its assignment to the
cyclic labels. If two bulk runs are translated by different offsets,
one cannot identify those exteriors via (2).

## Application to the 24-state model

Use the precise parameter point, vacuum potential and distributed
on-site halves in the [candidate](../counterexample_campaign/COUNTEREXAMPLE_D24.md).
Write $b=24$, $B_p=\sqrt3|\lambda|$ and use $E_l,e_b,\gamma_b$
from the [frozen comparison](../counterexample_campaign/route_a/README.md).
Use $\rho$ near $1/2$, for example in $[19/40,21/40]$.
The common contact is
$\alpha=\rho-\sin^2(\pi\rho)/(\pi^2\rho)>0$.
All following strict conclusions assume sufficiently small $s$ and
large $L$ with the internal parameters fixed first.

Suppose a union of complete-cell intervals in a legal word can
be retiled by good $b$-cells on **each** interval. Let $m$ be the
number of sites of the union, $u$ the number of intervals and $k$
the number of wrong cells there. Write
$\Delta_l=E_l-l e_b$ for the static selector cost.
Across the old and new word cut ports touching the exterior.
Inside the old intervals cut all ports incident on a wrong cell
for a lower bound. The resulting internal static ground energy is
at least the sum over wrong cells and the ground energies of
open good runs. There is an even simpler bound sufficient whenever
the number of good cells in the union is controlled. Cut **all**
internal ports in the old word at cost $J B_p$ per bond and use
$E_l$ for every cell. On the new intervals use the product of good
vacuum states with empty data. All interior ports have zero
expectation. In particular, if the old intervals contain only wrong
cells, (2) gives

$$
 E_{\rm old}-E_{\rm new}
 \ge J\left[\alpha\sum_{\rm wrong}\Delta_l
              - C\eta m-B_p(k+4u)\right].                   \tag{3}
$$

The $4u$ allows both versions of every cut endpoint. The constant
$C$ absorbs only fixed local bond bounds and the two endpoint
contacts per interval.

More generally to avoid an unnecessary cost per good cell one
can put the **exact open interacting material chains** of the
good subruns inside $H_{\rm int}$ in (2). Write $v$ for their
thermodynamic static energy per good cell. The frozen boundary
lemma gives $|E_{\rm open}(p)-p v|\le B_p$, and $v\le E_b$.
There are at most $k+u$ such runs. In the old internal Hamiltonian
at most $2k$ ports touch wrong cells. In the new one at most $u$
open-chain errors occur. Applying (2) before subtracting and using
these bounds in **material** units gives

$$
 E_{\rm old}-E_{\rm new}
 \ge J\left[\alpha\left(\sum_{\rm wrong}\Delta_l
                      -B_p(3k+2u)\right)
                -4u B_p-C\eta m\right].                    \tag{4}
$$

For a whole ring no exterior ports are needed. The same estimate
then allows the cost of cutting one port to open the circle and
the corresponding closing port on the good comparison. Bounds (3)
and (4) overcount in that case. At $\lambda\le 2^{-20}$,
$\gamma_b>7.5\,10^{-5}$ and $B_p<1.66\,10^{-6}$.
With $\alpha>0.26$ throughout the window, the coefficient after
the indicated port costs is strictly positive for $u\le k$.
The density bound follows from $\alpha\ge\rho-1/(\pi^2\rho)$.
In particular (4) excludes all retileable clusters of wrong cells
with $m\le C_* k$ for any fixed $C_*$ in the joint limit. On
the cover the lower bound is proportional to $Jk$. In the physical
quotient take $L$ sufficiently large at fixed $J/t$ to absorb the
possible $O(t/L)$.

The length-weighted cost
$\inf_{l\ne b}\Delta_l/l>0$ follows from strict selection for each
finite $l$ and $\Delta_l/l\to-e_b>0$. Consequently (3) excludes
retileable unions of wrong cells **without any upper cutoff on
their lengths**. In (4) it suffices that the total length of good
cells inside the comparison is bounded by a fixed multiple of
the total length of wrong ones, or more generally that
$\eta m=o(\sum\Delta_l)$.

There is a further one-sided consequence even for a long **isolated**
wrong cell of length $l$ with an arbitrary residue. Replace it by
$p$ good cells and at most one cell of length in $[b,2b-1]$
on the same footprint, taking $p=\lfloor l/b\rfloor-1$ for $l\ge b$.
Use (2) with vacuum trials inside. The new static trial energy is at
most $l e_b+C_b$, since the remaining length belongs to a fixed
list. The old energy is at least $\mu_{\rm sel}-2$ before the
exterior ports. Thus
$$
 E_{\rm old}-E_{\rm new}\ge
 J\big[\alpha((-e_b)l-C_b')-4B_p-C\eta l\big].
$$
All sufficiently long cells lose, uniformly in what is outside.
An upper cutoff can therefore be imposed on any minimizing legal
word. No charge gap, no lower bound on the walker gaps of those long
cells, and no small *absolute* correction per unbounded cell were used.

## What remains in issue 1

Suppose one wrong cell has length $b-1$ and a second $b+1$,
with very many correct cells on both arcs. Any common-exterior
retiling by $b$-cells must then include at least one of those arcs.
The error $J\eta m$ in (4) need not be small compared with $J$.
The theorem supplies the common-bulk cancellation for changed
contacts and retileable footprints. It does not supply a uniform
bound on the energy of this **phase slip** between translated
exteriors. In particular, a bound on each local contact separately
does not justify summing signed differences over a macroscopic
shifted interval.
