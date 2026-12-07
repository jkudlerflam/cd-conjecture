# Six leading Fermi pairs in a seven-bit cell

**[Proved by interval computation, independently checked.]** The unbiased seven-state bond with the single additional physical projector onto $W R_1$ has twelve simple Fermi points with seven payload bits per eight-site selected cell. The chosen member uses one imaginary LL swap quadrature. Its twelve zeros lie in the fifth-lowest orthonormal band, with six velocities of each sign. All 78 unordered momentum products including doubles are distinct. The smallest absolute cell slope exceeds $2.44143088079\times10^{-16}$ in $\tau=\lambda^2g^2 w_0^2$ units, the root chord exceeds $0.38660017924$, and the pair-product chord exceeds $0.00080413059716$. Multiplication by $8\tau$ converts the tabulated slopes to leading microscopic velocities at unit site spacing. The result concerns the full-Fock leading quadratic in the selected sectors. Arbitrary growth and the interacting microscopic Virasoro central charge remain open. [Exact input](seven_chiral.json) · [Independent point certificate](../audit/seven_chiral.json) · [Full-Fock projection](../audit/full_fock.json)

## The successful six-node fit

Use the unchanged $P_8$ path on both charged carriers, the signed $WW$ ports and the right-only conversion. At $w_j=2\sin^2[\pi(j+1)/9]/9$, the actual two-site WR1 projector contributes $\zeta w_i$ to the $i$-th diagonal. The onsite diagonal and upper off-diagonal in $\tau$ units are

$$
M_{ii}=\mu+\eta\sum_{j>i}w_j+\zeta w_i,\qquad
M_{i,i+1}=\kappa_L\sum_{j>i+1}w_j+\kappa_R\sum_{j\le i}w_j.
$$

Write $D(k)=\det(M+e^{ik}T+e^{-ik}T^t)=F_0+2\sum_{q=1}^7F_q T_q(\cos k)$ for reciprocal real controls. The search starts from three published five-pair fits. WR1 gives five real weak coordinates in total, and moving the mass supplies a sixth. Five equations preserve the five roots of $T_5$ along an arclength continuation. They give

$$
D(k)=2T_5(x)[F_5+2F_6 x+2F_7 T_2(x)],\qquad x=\cos k.
$$

On each of three sampled paths the two remaining cosines stayed outside the physical interval. At the closest sampled point on each path, we changed the target to the six zeros of $T_6$. The six equations set $F_0/ F_7=\cdots=F_4/F_7=0$ and $F_5/F_7=1$, with $F_7=\det T\ne0$. Newton iteration differentiated the quotient with respect to the physical mass as well as the weak controls. The middle seed converged in 28 evaluations. Its endpoint has $D(k)=2T_6(x)[F_6+2F_7 x]$ to a numerical harmonic error below $1.2\times10^{-28}|F_7|$. The exact decimal certificate checks the twelve roots of the written parameters directly. [Continuation code](track_seven.py) · [Winning path and complete digits](track_middle.json) · [Independent reciprocal certificate](../audit/seven_reciprocal.json)

| Starting mass, WR1 initially zero | Accepted path steps | Closest extra cosine on the sampled five-node path | Mass and WR1 used for the direct six-node solve | Outcome |
|---|---:|---:|---|---|
| 1.886189988 | 29 | −10,622.90 | 1.919709788, −0.026426876 | Backtracking limit |
| 2.086570668 | 18 | 35,261.94 | 1.984339432, 0.087223518 | Six-node fit at 1.998476714, 0.011789275 |
| 2.253178992 | 16 | 16,056.94 | 2.130823542, −0.013686512 | Backtracking limit |

The reciprocal five-node paths cover a finite sample. For seven prescribed generic nodes the seven real harmonic constraints would have six real physical variables after fixing the common scale. A seventh cosine could still enter the physical interval on this six-parameter family. The factorization above and the root cover determine the missing pair only at the stated inputs. [Lower-mass path](track_low.json) · [Other two paths](track_middle.json)

At the 17-decimal real controls with the phases set to zero, Vieta's formula and the twelve isolated unit roots place the seventh cosine at $15718.40273526043660201\pm3.25\times10^{-18}$. Adding $3\times10^{-16}i$ to the existing LL swap gives the exact chiral member. Its remaining two Bloch roots have moduli $0.00003180984791694541$ and $31436.8054387110253$. For this chiral input the sixth harmonic dominates, with normalized amplitude remainder below .469535 and derivative remainder below .093901. [Phase and reciprocal checks](lift_seven.json) · [Independent harmonic and residual-pair bounds](../audit/residual_seven_chiral.json)

Rounding all six real coordinates, including the mass, to 14, 15, 16 and 17 decimal places gives respectively 0, 0, 8 and 12 simple Fermi points with the imaginary LL quadrature fixed. The nonzero weak coefficient moduli $\{|\mu|,|\mu+\eta|,|\kappa_L|,|\kappa_R|,|\zeta|\}$ have ratio 136.774. Resolving LL into its two real Hermitian quadratures increases the nonzero weak spread to $3.92976\times10^{13}$. The coefficient schedules and root counts are finite examples. [Rounded inputs and phase scan](lift_seven.json)

## An entire excluded seven-bit parameter slice

**[Proved by interval computation, independently checked.]** At fixed $a=1.88619$, $\mu=-.3150136966$, $\eta=.3703193093$, $\operatorname{Re}\kappa_L=.02748936598$, and $\operatorname{Re}\kappa_R=-.2000937834$, all real triples $(\zeta,\operatorname{Im}\kappa_L,\operatorname{Im}\kappa_R)$ give fewer than twelve unit roots counting multiplicity. This slice contains the published seven-bit five-pair witness and misses the new six-pair point. [Fixed real background](../../d7_seven_bit_retuning_20261203/witnesses/five_modes.json) · [Cover](exclude_seven.json)

For $A_j=F_{7-j}/F_7$, twelve unit roots of the monic degree-fourteen Bloch polynomial require

$$
|A_j|\le C_j|A_1|+B_j,\qquad C_j={12\choose j-1},\quad
B_j=12 C_j-{12\choose j}+{12\choose j-2},\qquad 2\le j\le7 .
$$

This allows one arbitrary remaining reciprocal-conjugate pair. The constants follow by comparing elementary symmetric functions of the twelve unit roots with those of all fourteen. Let $U$ be the largest of one and the three control magnitudes, $h=1/U$, and divide all three controls by $U$. Each $\widehat A_j=h^j A_j$ becomes a polynomial on the central unit cube and the compact outer charts, including $h=0$. The necessary inequalities become $|\widehat A_j|\le C_j h^{j-1}|\widehat A_1|+B_jh^j$. Complex conjugation reverses both imaginary swaps and permits five charts. [Elementary-symmetric bound](../../d7_seven_bit_retuning_20261203/certificate/HARMONIC_EXCLUSION.md)

The checker expands the Laurent determinant from the literal grid by row subsets, verifies nine independently evaluated determinants, encloses all coefficient endpoints on a dyadic scale, and rejects every box by a strict integer inequality. The central chart needs 8,596 leaves, the two WR1 charts need 488 and 842, and the two swap charts need 171 and 563. The dyadic leaf volume fractions sum to one on every chart. The auditor independently reconstructed the hardest reported leaf in each chart from trace coefficients and checked the homogenization and conjugation signs. [Complete verifier](exclude_seven.py) · [Independent five-leaf verification](../audit/seven_leaf_check.json)

## Readout sensitivity at the six-bit reciprocal point

**[Proved by interval computation.]** A second carrier reconstruction using the exact rational path-moment recurrence and the explicit $\mathbb Q(\sqrt2)$ clock reproduces twelve roots at the six-bit reciprocal member of mass 1.97368063923. The minimum absolute cell slope exceeds $3.78728504536\times10^{-18}$ in $\tau$ units. Dropping WR1 at this background gives zero roots. Simultaneous rounding of mass and the five real controls gives zero roots at every 10 through 17 decimal places, six at 18, and twelve at every 19 through 23. Changing only $\zeta$ by $-10^{-17}$ or $+10^{-17}$ gives two or four roots, respectively. Both changes of magnitude $10^{-16}$ give zero. [Reciprocal source](../points/reciprocal_first.json) · [Rounding and detuning](round_six.json)

Fixed mass gives a continuous sufficient WR1 halfwidth $2.63465\times10^{-18}$, or a common independent halfwidth $1.05564\times10^{-19}$ in the seven weak real coordinates. At the twelve points $k=j\pi/6$, the determinant signs alternate. The spectral norm of the WR1 perturbation in the inverse pencil is bounded by $|\delta\zeta|\,\|W^{1/2}H(k)^{-1}W^{1/2}\|_\infty$, where $W=\operatorname{diag}(w_i)$. A bound strictly below one preserves every sign. For all seven displacements of size at most $e$, $\|\delta M\|_\infty\le4.313263e$. The verifier uses $\|H(k)^{-1}\|_\infty\|\delta M\|_\infty<1$. Twelve sign-changing arcs exhaust the degree and give twelve simple points. These guards concern the root count even when the weak perturbation includes imaginary swaps. The reciprocal midpoint has exact collisions among the opposite-momentum pairs. [Uniform sign guard](round_six.py)

There is also a necessary restriction independent of both imaginary swaps. Twelve unit roots at six bits require $|F_5/F_6|=|\operatorname{tr}(T^{-1}M)|\le12$. At this fixed mass and four real controls, the real part equals $-874592.121292277\ldots+3612777.865949022\ldots\zeta$. This confines $\zeta$ to within $3.321544\times10^{-6}$ of $0.242083004752504\ldots$ even with unrestricted swap phases. [Certified trace intervals](round_six.json)

## Reproduction

From this directory, the following local checks use NumPy and python-flint 0.9.0. The two seven-bit continuation commands each take about two to five seconds, the five-chart exclusion about two seconds, and the rounding and phase checks about one second each. No IAS job was submitted for this part. The parent contribution records the separate six-bit projective search. GPT-6.2 Astra at maximum reasoning effort performed the continuation, phase search and sensitivity checks. A separate GPT-6.2 Astra auditor rebuilt the transfer and clock, certified both seven-bit inputs, and challenged the excluded slice.

```sh
python track_seven.py --anchors 0 --directions 1 --steps 40 --max-step .4 --bits 384 --direct-six --output /tmp/wr1-low.json
python track_seven.py --anchors 2 4 --directions -1 --steps 18 --max-step .25 --bits 384 --direct-six --member /tmp/wr1-seven-real.json --output /tmp/wr1-middle.json
python lift_seven.py --input seven_reciprocal.json --output /tmp/wr1-phases.json --point /tmp/wr1-seven-chiral.json
python ../audit/certify_point.py seven_chiral.json --output /tmp/wr1-seven-cert.json
python exclude_seven.py --output /tmp/wr1-exclusion.json
python round_six.py --output /tmp/wr1-round.json
```
