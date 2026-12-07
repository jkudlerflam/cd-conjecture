# Independent WR1 leading-band audit

**[Proved and checked, two finite members.]** The two rounded chiral inputs below each have six left-moving and six right-moving simple Fermi points in the leading full-Fock symbol. At each input all 78 unordered products of the twelve unit phases, including doubles, are distinct in all 3,003 comparisons. These statements concern a seven-physical-state nearest-neighbour Hamiltonian projected onto its selected cell and expanded to its leading quadratic order. The energy unit is $\tau=\lambda^2 g^2 w_0^2$. For site spacing one, multiply cell slopes by $(n+1)\tau$ to obtain leading velocities per microscopic wave number. A thermodynamic matching or interacting compact-CFT conclusion requires further control.

| Payload bits and literal source | Minimum root chord above | Minimum pair chord above | Minimum absolute orthonormal cell slope above in $\tau$ units | Negative and positive spectators at every root |
|---|---:|---:|---:|---:|
| [Six-bit chiral](../points/six_chiral.json) | .2442874646872 | .0050871208021 | 2.72101226427e−18 | 1 and 4 |
| [Seven-bit chiral](../continuation/seven_chiral.json) | .3866001792498 | .00080413059716 | 2.44143088079e−16 | 4 and 2 |

The [six-bit certificate](six_chiral.json) exhausts degree twelve. At seven bits the Bloch polynomial has degree fourteen. Its other two roots have moduli in $(0.00003180984791694540860,0.00003180984791694540862)$ and $(31436.80543871102528,31436.80543871102530)$. Here the sum of all Fourier amplitudes other than $2|F_6|$ is smaller than $0.469535\,(2|F_6|)$ and the derivative remainder is smaller than $0.093901\,(12|F_6|)$. [Seven-bit certificate](seven_chiral.json) · [Residual moduli and sixth harmonic](residual_seven_chiral.json)

The [six-bit reciprocal point](reciprocal_first.json) has twelve simple roots, minimum absolute cell slope above 3.78728504536e−18, and sum of all other amplitudes below $1.987\times10^{-39}(2|F_6|)$. Its sixth harmonic exhausts the physical harmonic degree. The [seven-bit reciprocal point](seven_reciprocal.json) has twelve simple roots and minimum absolute slope above 2.69216281259e−16. Its sixth-harmonic amplitude and derivative remainders are each below $6.3620\times10^{-5}$ in the respective normalizations. The two reciprocal points have exact opposite-momentum product collisions. [Seven-bit reciprocal residuals](residual_seven_reciprocal.json)

## Independent reconstructions

The clock is the open unbiased path with $w_j=2\sin^2((j+1)\pi/(n+2))/(n+2)$. Its six-bit probabilities are affine in $\sqrt2$. The seven-bit probabilities are quadratic in the root $x\in(3/2,7/4)$ of $x^3-3x+1=0$. Enumerating all 448 six-bit and 1,024 seven-bit W words gives the projected WR1 occupation profile $w_i$ and the original field/exchange profiles on every spectator configuration. The common carrier uses the balanced WW ports, equal real active walks and a single right conversion. Those hypotheses give the automatic leading onsite cancellation and concatenated-cell Jordan–Wigner hopping. [Literal projection](physical_wr1.py) · [Full-Fock outputs](full_fock.json) · [Carrier and sign reduction](../../d7_larger_n_20261129/audit/README.md)

The first calculation encloses the two-carrier square-grid inverse directly. It uses the physical corner $(n,0)$ and computes $T=-2U^{\mathsf T}RV$ from the row and column restrictions of $R e_{(n,0)}$. For the orthonormal Bloch matrix $h(z)=M+zT+z^{-1}T^{\mathsf T}$ and a rotated Cayley coordinate $q$, interpolate $P(q)=\det[(1+q^2)h(z)]$. Bernstein subdivisions certify all real zeros with multiplicity, including the two unbounded ends of the Cayley line. At a simple root the cofactor $C(q)$ is the sum of the $(n-1)$-orbital principal determinants of $(1+q^2)h(z)$. The physical cell derivative is $P'(q)/(2C(q))$. The remaining eigenvalue signs follow from Descartes variations of the real-rooted energy characteristic polynomial after removing its exact factor of energy. The calculations use 768-bit Arb intervals and 144-bit real-root brackets. [Root/velocity verifier](certify_point.py)

For six bits a second computation solves the physical carrier exactly over rational numbers by transfer through successive grid rows, checks each row equation, then encloses $T$ in dyadics. It combines the hopping and square-root clock errors before rational interpolation and sign isolation over both $|\tan(k/2)|\le1$ and $|\cot(k/2)|\le1$. Its 384-bit clock and 88-bit root intervals reproduce the twelve roots, slopes, spectator inertias and product separations. It depends only on Python's standard library. [Second verifier](rational_six.py) · [Rounded chiral result](rational_six_chiral.json) · [Reciprocal result](rational_reciprocal_first.json)

For each seven-bit point, Vieta subtraction of the twelve real Cayley roots leaves a conjugate pair $x\pm iy$ with $y>0$. The smaller Bloch modulus is $\sqrt{(x^2+(1-y)^2)/(x^2+(1+y)^2)}$ and the other is its reciprocal. All recovered intervals exclude the unit circle. [Residual verifier](seven_residual.py)

## Local uniqueness for six prescribed seven-bit cosines

At the real seven-bit input, impose the six fixed cosine nodes $\cos((2j+1)\pi/12)$, $0\le j<6$. The physical variables are $a,\mu,\eta,\mathrm{Re}\,\kappa_L,\mathrm{Re}\,\kappa_R,\zeta$. A contraction on the closed independent halfwidth $10^{-22}$ box proves a unique simultaneous solution and a nonsingular Jacobian throughout. We reproduced the original adjugate calculation with contraction below .758469. A separate calculation builds the carrier and its derivative in the tensor sine basis, differentiating each eigenvalue denominator of the square-grid Green function. It sums seven determinants with one column replaced to obtain each directional derivative, including when the original Bloch matrix is singular. All 36 derivative enclosures overlap at the centre and throughout both tested boxes. This second implementation gives contraction below .000525955 and maximum-norm preconditioned centre residual below $8.422\times10^{-44}$. A nested halfwidth $10^{-37}$ box contains the same unique solution. The six prescribed cosines sum to zero, so its remaining cosine is $-\operatorname{tr}(T^{-1}M)/2$, enclosed by $15718.40273525972015134\pm3.68\times10^{-18}$. These bounds use exactly the six stated node constraints in the local real WR1 family. [Independent derivative check](local_node_check.py) · [Enclosures](local_node_check.json) · [Adjugate calculation](../local_nodes.py)

## Sufficient simultaneous widths

Each of $(\mu,\eta,\zeta,\mathrm{Re}\,\kappa_L,\mathrm{Re}\,\kappa_R,\mathrm{Im}\,\kappa_L,\mathrm{Im}\,\kappa_R)$ may change independently by the weak halfwidth, while the physical carrier mass changes independently by the mass halfwidth. The bounds concern the normalized leading symbol.

| Input | Weak halfwidth | Mass halfwidth | Root chord throughout above | Pair-product chord throughout above |
|---|---:|---:|---:|---:|
| [Six-bit box](stability.json) | 2.22e−22 | 6.5e−22 | .2423343399200 | .00118087126777 |
| [Seven-bit box](stability_seven.json) | 2.3e−21 | 1.16e−20 | .3863560386253 | .00031584934807 |

Rotate each nominal root centre by both signs of an angle whose half-angle tangent is $1/2048$ or $1/16384$, respectively. At each of the 24 resulting guards, enclose the determinant sign and bound the smallest absolute eigenvalue from below by the reciprocal inverse row-sum norm. The signs are opposite at each pair of guards. The least guard gaps exceed $1.92307354\times10^{-21}$ and $2.12450296\times10^{-20}$.

For simultaneous weak changes of size $\epsilon$, the diagonal row contribution is bounded by the absolute field profiles times $\epsilon$. Either exchange changes in modulus by at most $\sqrt2\epsilon$, giving a row budget for the Hermitian tridiagonal matrix. For mass $a$ above the path radius, $R'=-2R^2$ and $R''=8R^3$, and $R$ is entrywise nonnegative. Each $-T_{ij}$ is a sum of triple products of entries of $R$. Hence $T_{ij}$ is increasing and concave. Its derivative for $a\ge a_0-b$ is bounded by the entrywise secant from $a_0-2b$ to $a_0-b$ with $b=10^{-4}$. The symmetric row sum bounds the mass Lipschitz constant of the Bloch matrix. The computed weak/mass constants are below 4.313263/1.461124 and 4.436882/.910766. Adding both perturbations costs less than the smallest guard gap in each case.

The guard signs therefore persist, and each of the twelve disjoint arcs with opposite guard signs contributes at least one unit root by continuity. At six bits this reaches the maximum degree. At seven bits the same mass secant bounds $\|\delta T\|$ itself. A Neumann inverse bound gives $|\delta\operatorname{tr}(T^{-1}M)|<.127911$, with $|\mathrm{Re}\operatorname{tr}(T^{-1}M)|>31436.6775$ throughout. Fourteen unit roots would require the latter to be at most fourteen. Finite nonunit roots occur in reciprocal-conjugate pairs, and $\det(T)$ stays nonzero, so the twelve sign changes again exhaust the unit roots counted with multiplicity. Thus every root throughout either box remains simple. Moving a root within its guard arc changes its phase by at most the guard chord radius. Subtracting four such radii from the minimum separation of the pair products of the centres yields the displayed bounds. [Simultaneous verification](stability.py)

## Other exclusions and reproduction

At two of the original six-bit five-pair anchors, the first two harmonics exclude a sixth pair even with arbitrary WR1 and both imaginary swaps and with four real control displacements. The separate seven-bit sign-cover calculation has 10,660 leaves at one different anchor. We independently checked its hardest full leaf on each of the five charts from the first two inverse traces, with the exact cubic clock. [Six-bit exclusion](BOX_EXCLUSION.md) · [Five seven-bit leaf checks](seven_leaf_check.json) · [Full seven-bit calculation](../continuation/exclude_seven.py)

The audit was performed by OpenAI Codex worker `/root/wr1audit`, GPT-6.2 Astra with max reasoning. No cluster job was required for these certificates. From this directory run with Python 3 and python-flint 0.9.0. The exact six-bit row-transfer checks take a few seconds each. The Arb point and guard checks each take less than a second on the development machine.

```sh
python certify_point.py ../points/reciprocal_first.json -o reciprocal_first.json
python certify_point.py ../points/six_chiral.json -o six_chiral.json
python rational_six.py ../points/reciprocal_first.json -o rational_reciprocal_first.json
python rational_six.py ../points/six_chiral.json -o rational_six_chiral.json
python certify_point.py ../continuation/seven_reciprocal.json -o seven_reciprocal.json
python certify_point.py ../continuation/seven_chiral.json -o seven_chiral.json
python seven_residual.py ../continuation/seven_reciprocal.json > residual_seven_reciprocal.json
python seven_residual.py ../continuation/seven_chiral.json > residual_seven_chiral.json
python stability.py ../points/six_chiral.json rational_six_chiral.json -o stability.json
python stability.py ../continuation/seven_chiral.json seven_chiral.json -o stability_seven.json
python seven_leaf_check.py > seven_leaf_check.json
python local_node_check.py > local_node_check.json
```
