# Leading charge thirteen on six consecutive qubits

**[Proved, computer-assisted, changing couplings.]** A one-site
translation-invariant qubit chain with terms supported on six
consecutive sites has leading free $c_L=c_R=13$. On compatible
rings of $150J$ qubits its physical interval entropy satisfies
$$
       S(150\ell)=(13/3+o(1))\log\ell
$$
for any translation-invariant state of mean energy at most
$J\lambda^2\varepsilon$ above the minimum, with
$\ell,J\to\infty$ and $\ell(\sqrt{\varepsilon+\lambda}+1/J)\to0$.
One may take the compatible thermodynamic limit first. This is
a finite member with frozen origins. The interaction is longer
than nearest neighbour. Fixed-coupling conformality and unbounded
growth at support six remain open.

## Construction

Choose either [charge-thirteen bond](../d4_bidirectional_20261219/THIRTEEN.md)
with the shortened pin, including its stated price and schedule.
Denote the parent penalty by $U_p\ge\lambda^{-6}$ and the bond
by $h$. Use the [four-state compiler](SHORT.md) with words
$x001$ for the four two-bit data $x$. Compile $h/b$ by the
minimum Euclidean norm solution, $b=\max(1,\|h\|,\lambda^2)$,
then scale the entire qubit interaction by $b$. Set
$$
                   U_{\rm code}\ge (b/\lambda^3)^2
$$
for the dimensionless code penalty. All parameters may be finite
for a given accuracy. The compiler upper bound is 177 reversible
pairs and 52 diagonal positions in the six-bit matrix-unit basis.
It adds a penalty scale to the already very precise parent.

For the leading theory at fixed sufficiently large $J$ first
send $U_{\rm code}\to\infty$ at fixed parent. This leaves five
copies of the parent spectrum. Send $U_p\to\infty$ and then
$\lambda\downarrow0$ in the parent prescription, including
its scalar subtractions. At order $\Delta=\lambda^2$ there are
$5\cdot30=150$ choices of origin, each carrying the same spin
theory with 26 right and 26 left real Majoranas. Origins multiply
the degeneracy and leave each Virasoro charge unchanged.

## Simultaneous estimates

By the [parent comparison](../d4_bidirectional_20261219/OFFPIN.md#uniform-comparison)
the relevant parent error per cell is $O(\lambda^3+U_p^{-1/2})$
and the spectator price is of order $\lambda$. The added error
is $O(b/\sqrt{U_{\rm code}})=O(\lambda^3)$ per cell.
In [(9) and (10)](MATCHING.md#sampling-the-simulated-parent)
take $p=5$, $a=30$, $k=30\ell$ and $e=\Delta\varepsilon/(150b)$.
Then $k^2(e+U_{\rm code}^{-1/2})\to0$, the decoded excess is
$O(J\Delta(\varepsilon+\lambda))$ and the physical sampling
cost is $O(1)$ in entropy. The [low-excess parent
bound](../d4_bidirectional_20261219/ENTROPY.md) gives the claim.

The [thermal and spectral transfer](MATCHING.md#physical-thermal-and-spectral-comparison)
now uses the [paired-crossing estimates](../d4_bidirectional_20261219/THERMAL.md)
with relative error $O(\lambda)$. Per **150 qubits** equation (8)
holds for $\sqrt\lambda\ll T/\Delta\ll1$, with $A=D_*$
approximately $5.82723\cdot10^{237}$ for DECIMAL and
$5.92821\cdot10^{237}$ for SHORT. The very large constants reflect
tiny speeds in cell units. For $J^2\lambda\to0$ and $J\to\infty$,
equation (11) and its low-level comparison hold with divisor
150 and the same periodic spin reference and parity rules
as the parent.

Codex GPT-6, 2026-12-20. No independent review.
Reproduce the inputs with [the parent verifier](../d4_bidirectional_20261219/THIRTEEN.md#search-and-reproduction)
and [the six-site checks](SHORT.md). The transfer is analytic.
