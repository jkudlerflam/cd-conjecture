# Arbitrary physical bond perturbations beyond the inverse coupling

**[Proved, simultaneous limits.]** Use either family in
[the five-state comparison](ROBUST.md), including their
[alternating upper bonds](ALTERNATING_LIMITS.md). Keep
the spin controls fixed as there. Write $b_0=n+6$,
$L=b_0J$, $\omega=S/M^2$, $\delta_s=\omega t^4$ and
$X$ for the ideal dimensionless spin ring. For the
main statement take even $n\ge10$, and any
$$
         0<\sigma<\min(1,n/8-1)/50 .
$$
Add $\delta_s r\sum_j V_j$ to the physical interaction
with $r\downarrow0$ and any fixed Hermitian
nearest-neighbour bond of norm at most one. A site term
is allowed, and the proof extends to three consecutive
sites. There is no symmetry assumption. Use ideal
record cost $\kappa=0$ for the alternating bonds. For
the original upper penalties use $1/(1+z)=\kappa=c r$
with fixed $c>0$ or take $\kappa=O(r^{2+\sigma})$ with
$c=0$. Choose the remaining [local precision](MATCHING.md)
$\xi$ and $M$ so
$$
           \xi/t^4+r^2/M=O(r^{2+\sigma}).
                                                               \tag{41}
$$
These are additional conditions for the stronger windows.
For example on the 37-pair family take [the uniform
powers](UNIFORM_POWERS.md) at $s=1/2$, $M\ge r^{-4-2\sigma}$
and the spin schedule (34) at sufficiently small fixed $t$.
The observations below preserve the count of **five physical
states**. A general added physical term can of course change
the number of matrix elements.

Use the spin compression $V_{\rm sp}$ and analytic
junction term $D_\kappa$ defined in [the earlier
perturbation proof](ROBUST.md). Write
$$
 K=X+r V_{\rm sp}+\sum D_\kappa
         =X+r V_*+r^2 Z_*+O_{\rm norm}(J r^{2+\sigma}),
$$
where $V_*=V_{\rm sp}+c\sum D'_0$ and
$Z_*=\tfrac12 c^2\sum D''_0$. The derivatives exist by
the gapped two-leg inverse on fixed tapes. Let $Y$ retain
the constant and Wick quadratic part of $r V_*$ as in the
[general spin theorem](../majorana_even_20261219/ODD_SECOND.md).
Define $\lambda=r^{1+\sigma/2}$. Then the unrestricted
**physical** chain satisfies the following statements.

* Write $f(T)$ per $b_0$ sites, with $a_{\rm cell}$ the
  original ideal scalar of (12) or its modified version.
  In the [response notation](../majorana_even_20261219/DEFINITE.md)
  for $V_*,Z_*$,
  $$
    {f(0)-a_{\rm cell}\over\delta_s}
     = e_X+r a+r^2(B_2-Q(m))+O(r^{2+\sigma}).
                                                               \tag{42}
  $$
  When $\lambda\ll T/\delta_s\ll1$ the free-energy drop
  is $(\pi\sum |v_i|^{-1}/24+o(1))T^2/\delta_s$, with the
  original $2n$ velocities. Both entropy densities have
  the corresponding doubled coefficient times $T/\delta_s$.
* When $J\lambda\to0$, $J\to\infty$, the centred levels
  of $(J/\delta_s)(H-J f(0))$ and its exponential traces
  agree with $b_0$ copies of $J(Y-J e_Y)$ as in (15).
  For a **purely parity-changing** compression with $c=0$
  one has $Y=X$ exactly. For example take the alternating
  chain and add the site flip
  $r\delta_s\sum_j(|0\rangle\langle1|+\mathrm{h.c.})_j$.
  Only the payload flips survive in the compression.
* In physical translation-invariant states within
  $J\delta_s\varepsilon$ of the minimum,
  $$
       S(b_0\ell)=(n/6+o(1))\log\ell,\qquad
       1\ll\ell,\quad
        \ell(\sqrt\varepsilon+\lambda+1/J)\to0 .
  $$
  Use $T/\delta_s$ instead of $\sqrt\varepsilon$ for
  Gibbs states. Thermodynamic limits can be taken first.

In particular for the original record with no added
physical bond and $c=1$, the entropy window extends to
$\ell=o((1+z)^{1+\sigma/2})$ with the stated precision.
No choice of fixed finite penalties is asserted to give
the interacting infrared CFT.
## The stronger estimate before taking the spin limit

At **every** even $n\ge2$, the physical comparison with
$K$ on good cells has error at most
$$
                  C_{n,t} J\delta_s(\xi/t^4+r^2/M)              \tag{43}
$$
in the full-space lower bound and the perfect compression.
It suffices to use small $\kappa,r$ here without tying
them. To prove this, retain a fixed fraction of the
earlier prices in [the order proof](ORDER.md#complete-local-price-accounting)
and [its alternating implementation](ALTERNATING_LIMITS.md).
Before the spacing tests, any site violating the local
$P_c$ language has a nearby high, bad W, carrier, bare
wall, one-bit gap or wrong-guard test. This is precisely
the language of bits and $1AWWB0$ tiles in arbitrary
succession. Each such failure has a price at least
$c_{n,t}/M$ in physical energy units. The original
estimates leave fixed fractions of these prices.
The spacing and uncovered-site payments use order
$\omega$ per site with bounded incidence, hence one
may keep a further small fraction of $1/M$ at local
$P_c$ failures while retaining the uncovered payments.

Consider a physical entry of support on at most three
consecutive sites. If one end is on a perfect collar
and the other is locally in $P_c$, **every marker in
the interior is unchanged**. Indeed the endpoints A,B
of each AWWB span four sites, so one of them is outside
the support. That unchanged letter determines the whole
marker in either configuration. Apply this to occurrences
in both words, enlarging the collar at each end to
include all affected markers. The forced bits are then
unchanged too. Consequently the other end is still
perfect there and the entry is exactly its retained spin
entry, including at an internal edge or a tile boundary.

Extend the spin terms on good cells as in (12), using
whole cells and their immediate neighbours for the cuts.
An entry between two perfect collars agrees by the same
compression. For a discrepancy with one end on a perfect
collar, the opposite end must therefore have a local
$P_c$ failure. This includes the adjoint direction, and
retained spin terms alone cannot create failures from a
perfect collar. With **neither** end perfect in a fixed
larger window both have an uncovered payment nearby:
a region tiled by consecutive good cells is perfect
after trimming. Equivalently, first ask whether the
entire larger window is covered at one end. If so all
tests needed for the preceding argument lie in the
interior. If not at either end, both pay.

For the first type use a small fraction of $c_{n,t}/M$
at the failed end. The opposite cost is
$O_{n,t}(M r^2\delta_s^2)=O_{n,t}(\delta_s r^2/M)$
by the two-endpoint test. The second type uses a
vanishing fraction of $c\omega$ on both sides. The
circuit correction is $O_{n,t}(\delta_s |r|\xi)$ per
term. Fixed ranges and incidence give (43). This uses
a physical property of the four-letter marker and
is stronger than paying solely with an uncovered site
at order $\omega$.
## Spin conclusions

The ideal symbols have definite crossings as in
[the spin comparison](ROBUST.md#applying-the-odd-and-even-estimates).
There are $2n>16$ branches. Apply the
[arbitrary spin estimate](../majorana_even_20261219/ODD_SECOND.md)
and the [definite-velocity formula](../majorana_even_20261219/DEFINITE.md)
with perturbation parameter $r$. The number of real
pencil branches remains $2n$, and the trace per energy
in each pencil is constant. Thus both logarithms combine
to the original coefficient, the entire crossover has
the stated thermal coefficient, and the ground response
is (42) for the spin part.

The [joining comparison](MATCHING.md#thermodynamic-free-energy)
uses bounded norms of $K$ per cell. Missing junctions still
cost $O_{n,t}(\delta_s)$ each, within the uncovered
payments at sufficiently small read parameter and then
sufficiently small $r$. The physical free-energy error
in spin units is $O(r^{2+\sigma})$ plus the exponentially
small defect term, by (41) and (43). The latter vanishes
at zero temperature. This proves (42) and the thermal
limit. At the temperatures for the centred trace, the
error in scaled levels is $O(J^2 r^{2+\sigma})=o(1)$
and the defect factor again tends to zero. Thus (23)
gives the physical assertion.

For the entropy measure the records, join and average
over cell translations as in [the physical sampling
proof](ROBUST.md#applying-the-odd-and-even-estimates).
In spin units the resulting state has excess density
$O(\varepsilon+r^{2+\sigma})$ over the minimum of $K$.
The expected uncovered fraction is bounded by the same
order. Now use [the interacting interval theorem](../majorana_even_20261219/INTERACTING.md)
with the arbitrary-parity exponent. No parity measurement
precedes the spin rotation. Returning through the
sampling step costs $O_n(1)+o(1)$ since
$\ell^2(\varepsilon+r^{2+\sigma}+\xi)\to0$.
For Gibbs states the mesh bounds and the free drop
at twice the temperature give the same estimates with
$\varepsilon$ replaced by $O((T/\delta_s)^2+J^{-2}
+r^{2+\sigma})$ using (43). Here all limiting pencils
have real roots so the parity adjustment is
$O(1/J+r^2)$ in total spin energy. This completes the
transfer.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
The support threshold in the marker argument is sharp.
At four sites $1AWWB0$ can change to $100000$ within
the correct-guard language by replacing the central four
letters. Run `python3 bond_guard.py` here, under a
second. The [example enumeration](bond_guard.py) includes
adjacent tiles and nonempty tapes. It finds no change
of markers through width three and 64 at width four
on the [test string](bond_guard.txt).
