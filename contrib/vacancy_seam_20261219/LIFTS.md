# Physical entropy in vacancy lifts of small material alphabets

**[Proved, simultaneous limits.]** Use a uniform
nearest-neighbour material bond $h$ on $d_0$ letters,
with $K=\sum h_i$. Add one vacancy V. The entire
material bond, including onsite halves, acts on
occupied pairs with prefactor $J>0$. Each letter
exchanges with V at amplitude $-t$, $t>0$.
Take a translation-invariant physical ground state
at $N=L/2$ occupied particles, minimizing over every
other sector. Let $N=bM$ be compatible with the
indicated material period. In the windows specified
below the following are coefficients of $\log\ell$
in the von Neumann entropy of $2b\ell$ consecutive
**physical** sites.

| Physical $d$ | Material chain | $b$ | Coefficient |
| ---: | --- | ---: | ---: |
| 3 | Nearest-neighbour XX | 1 | $2/3$ |
| 4 | [Moving qutrit](../d3_flat_wall_20261219/MATCHING.md) | 5 | $2/3$ |
| 5 | [Eight-bit four-state point](../d4_crossings_20261219/ENTROPY.md) | 12 | $5/3$ |
| 5 | [Ten-bit signed](../d4_crossings_20261219/TWO_LIMITS.md) | 14 | $2$ |
| 5 | [Twelve-bit signed](../d4_crossings_20261219/TWO_LIMITS.md) | 16 | $7/3$ |
| 6 | [Recorded five-state chain](../d5_recorded_20261219/MATCHING.md) for each even $n\ge2$ | $n+6$ | $(n+2)/6$ |

For example the last line gives unbounded **moving-window
entropy coefficients** at fixed dimension. The underlying
five-state chain already has such unbounded coefficients.
These results add a fast contribution on actual physical
intervals and give no interacting CFT assertion at fixed
couplings. They require an additional small ratio. The
simplest example here uses the two vacancy exchanges
and $-J(|01\rangle\langle10|+\mathrm{h.c.})$, three
reversible pairs with ratio $t/J$ and one independent
ratio after fixing the scale.

## Uniform energy of the actual material marginal

Take $B\ge\max(1,\|h\|)$, possibly large, and use
$s=JB/t$ with normalized contact matrices $h_i/B$.
Denote by $\sigma$ the ordered internal marginal of
the covering state with a uniformly chosen starting
particle. On the full material tensor product it is
one-site translation invariant. For some $\xi>0$,
$$
          0\le \frac{\operatorname{Tr}(\sigma K)-E_0(K)}{N}
                               \le C B s^\xi                    \tag{59}
$$
for all sufficiently small $s$ and large enough rings.
The exponents and constants in the normalized array
bounds can be taken independent of $B$ because the
matrices have norm at most one.

For the lower bound on the mobile energy use the free
hopping minimum and [(44)](POWER.md) in the lifted
physical state, which is in the required cover window
by the cyclic comparison. In hopping units this gives
$$
        E_0(H_0)+(s/B)\alpha\operatorname{Tr}(\sigma K)
                                      -O(Ns^{1+\xi}).
$$
For the upper bound use the free charge ground state
and a material ground state on the cover. The free
contact mean at half filling is $\alpha+o_L(1)$
uniformly in label by cyclic symmetry and the
[free limit](../tagged_vacancy_20261218/README.md).
Alternatively apply (44) with all interaction matrices
zero. The cyclic quotient costs $O(1/L)$ in total
energy. Absorb these finite-size errors at each
fixed $s$ to get (59). This argument does not require
a gap or purity of $\sigma$.

## Choosing the scales

For each row let the interval length in cells $\ell$
grow, taking the volume sufficiently large at each
set of couplings. Compatible thermodynamic limits
can be taken first. Use $s$ sufficiently small after
the material parameters and require
$2b\ell\le s^{-\theta}$ with $\theta>0$ as allowed by
[(56)](ENTROPY.md). That formula gives
$$
 S_{\rm phys}(2b\ell)
   =S_{\sigma}(b\ell)+\tfrac13\log\ell+o(\log\ell)
$$
at fixed $b$. The following conditions suffice to
evaluate the first term.

* For XX use the exchange given above with $J$ removed.
  We may choose a definite number of material ones,
  since the Hamiltonian conserves it. More generally
  dephase just the **parity** of the material state,
  at entropy cost at most $\log2$ on any interval.
  The open-chain hopping differs by one bounded term
  from $K$. Its periodic minimum is $-2N/\pi+O(1)$
  by the free sum. Thus (59) allows the rotation
  proof of [(54)](CHARGE.md) on the material spins
  with excess $O(s^\xi+1/N)$. No register is needed.
  That proof in this case requires only even tests
  after parity dephasing, since all such tests are
  polynomials of even degree and the projected
  transverse field anticommutes with each rotated
  field. Squared norms of the truncated packets are
  neutral and translation invariant. With the seam
  far away this gives trace error
  $O(\ell s^{\xi/4})+o_N(1)$ from the XX sea.
  Choose $\ell^2 s^{\xi/4}\to0$ for entropy continuity.
  The XX contribution is $(1/3+o(1))\log\ell$.
* For every other row choose the material splitting
  $\Delta$ and relative error $\delta$ in the table
  below. Require
  $$
      \ell\left(\sqrt{\delta+b B s^\xi/\Delta}
                                    +M^{-1}\right)\to0 .        \tag{60}
  $$
  Indeed (59) puts $\sigma$ within
  $M\Delta\varepsilon$ of the minimum with
  $\varepsilon=C bB s^\xi/\Delta$. Each linked
  entropy result allows any translation-invariant
  material density matrix with precisely this type of
  energy control. Apply it before adding the fast term.

| Material row | $\Delta$ | $\delta$ and choices |
| --- | --- | --- |
| Moving qutrit | $t_m^4/1600$ | $t_m^2$, with $t_m$ the small **material** hop of [Eq. (27)](../d3_flat_wall_20261219/MATCHING.md#physical-interval-entropy) |
| Four-state points | $\lambda^2$ | $O(\lambda)$ with $U\ge\lambda^{-3}$ by [the high-scale estimate](../d4_crossings_20261219/SCALES.md) and [the two-label windows](../d4_crossings_20261219/TWO_LIMITS.md), using the earlier signed spectator splitting |
| Five-state recorded | $\omega t_m^4$ | $\xi_m/t_m^4$ in [Eq. (16)](../d5_recorded_20261219/MATCHING.md#physical-interval-entropy), keeping its small material $t_m$ fixed and tightening its precision $\xi_m$ |

In each case the material controls can first meet the
condition on $\delta$, then the hopping ratio can be
chosen for the remaining requirements. The fixed
members may require extreme separation of the energy
scales. No effective numerical value for $\xi$ or a
practical crossover length is claimed.

Codex GPT-6, 2026-12-19. Analytic reduction to the
linked results. No independent review. The signed
input scripts in the four-state contribution were
replayed, including both determinant implementations
at ten and twelve bits.
