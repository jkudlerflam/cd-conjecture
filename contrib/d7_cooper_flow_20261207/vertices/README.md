# Physical vertices of the reciprocal five-channel seed

**Six of the ten pair-transfer operators have a negative first-order shift of their Gaussian scaling dimension.** The largest decrease is for channels 1 and 5. In cell units the exact calculation gives

$$
 -290445310306.059933210
 \le [g^2](\Delta_{15}-2)
 \le -290445310306.059933020 .
$$

The bracket selects the coefficient of $g^2$ in the forward-interaction Gaussian theory, evaluated at the reciprocal free Fermi points. Pair transfers also enter the bare Hamiltonian and their coupled flow determines the weak-coupling trajectory. [Full one-loop calculation](../flow/) · [Exact physical vertices and velocity intervals](forward.json)

## Physical input and full-Fock scope

Use the Hermitian, one-site translation-invariant nearest-neighbour seven-state bond on $\{L0,L1,R0,R1,W,A,B\}$ in equal seven-site frozen cells with six payload modes. The W and B walks have amplitude $-1$, and the A walk has the extra sign of the crossed occupation. The conversion of $AR1$ to $BR0$ and its Hermitian conjugate have amplitude $g$. The antisymmetric AB/BA port has magnitude $|\lambda|$. The active mass is 2.036580773717873. The weak controls are

| Quantity | Value |
|---|---:|
| $\mu$ | 0.0757138454526473 |
| $\eta$ | −0.01417061978855009 |
| $\kappa_L$ | 0.058813128188646854 |
| $\kappa_R$ | 0.004143871117145559 |

Each field or exchange carries the common physical factor $t_0=\lambda^2g^2v_0^4$, with $v_0^2=(2-\sqrt2)/16$. The two nonzero bit fields are $t_0\mu$ and $t_0(\mu+\eta)$. The spread 18.2713 applies to the two bit fields and two real exchanges. The walk, port and conversion have their own scales. At order $\lambda^2$ a port returning to the all-W space on a ring of at least three selected cells must use the same interface twice. This calculation uses its coefficient through four conversions at that interface. Selection of this geometry in a microscopic ground sector requires the head chemical potential and scale conditions. [Physical bond](../../d7_microscopic_checks_20261129/literal/README.md) · [Seed](../../d7_larger_n_20261129/audit/input_n6_pilot.json) · [Frozen-geometry selector](../../d7_campaign_20261129/NONZERO_PORT.md)

**Why the two-particle data suffice at this order.** In the active pair, multiply a physical word by the occupancy parity preceding each A head *in its own cell*. This makes each bare walk and hence its real square-grid Green operator independent of occupations. A conversion then contributes a creation or annihilation operator in the within-cell Jordan–Wigner order. The prefix change in the gauge is precisely the parity string through the bit immediately before the converted bit. At the endpoint $(n,0)$ the AB port branch contributes the additional left-cell parity $P=(-1)^{N_L}$. The BA branch contributes unity. The signs of the two bare port amplitudes are scalars.

Order all left orbitals before all right orbitals. A right-cell conversion is its global canonical fermion times $P$, and a left-cell conversion is already its global canonical fermion. For a fixed path of head species let $r$ count right conversions and $a_\text{in},a_\text{out}$ indicate a left A at the two endpoints. Moving all parity factors to one side gives scalar signs because $P$ anticommutes precisely with left odd factors. The resulting parity power is $P^{r+a_\text{in}+a_\text{out}}$. Right-head A toggles on each right conversion and both endpoints contain exactly one A. Hence $r=a_\text{in}+a_\text{out}\pmod2$ and all parity powers cancel. Each conversion changes the bit count with the A-head count, whose initial and final values agree. Every four-conversion term therefore has degree at most four in the global fermions, with equal numbers of creations and annihilations. Extending the two-cell order to a chain cancels preceding-cell parity in each even monomial. A periodic Jordan–Wigner seam can be treated at fixed total parity. The three charge blocks $2q$ with $q=0,1,2$ determine the scalar, quadratic and quartic coefficients on every occupation. This also controls possible contractions upon normal ordering at finite density. [Bare two-conversion derivation](../../d7_larger_n_20261129/audit/README.md) · [Physical two-particle archive](../../d7_microscopic_checks_20261129/data/cooper/)

## Antisymmetry, normalization and momenta

For a Fermi wave write $J_p=(u_p,e^{ip}u_p)$, where the six-component Bloch eigenvector has norm one. The vertex in units $g^2t_0$ per cell is $\langle J_p\wedge J_q|W_4|J_r\wedge J_s\rangle$ on canonical orbital pairs $a<b$. For an $M$-cell ring the summed interface matrix element carries $1/M$ and the momentum Kronecker delta. In a forward channel put

$$
 A_{ab}=J_p(a)J_q(b),\qquad B_{ab}=J_p(b)J_q(a).
$$

The direct and exchanged contributions in this *ordered-orbital convention* are $A^\dagger W_4 A+B^\dagger W_4 B$ and $2\Re(A^\dagger W_4 B)$. The physical forward coupling is their difference. The output includes both components. Exchanging the external fermions gives $\Gamma_{pq;qp}=-\Gamma_{pq;pq}$. Adding a second independent exchange with that amplitude would double-count the interaction. For $p=q$ the wedge is exactly zero.

The right mover of channel $i$ is at momentum $s_i k_i$. The positive speed $v_i$ in the table is the magnitude of the physical derivative in units $t_0$ with respect to *cell* momentum.

| Channel | $k_i>0$ | $s_i$ | $10^{16}v_i$ |
|---:|---:|---:|---:|
| 1 | .357852171578 | − | 2.0432279504 |
| 2 | .896885708359 | + | 2.0144675884 |
| 3 | 1.620467516782 | − | 1.9069867993 |
| 4 | 2.146459728423 | + | 1.8688191879 |
| 5 | 2.882627840374 | − | 1.8087697216 |

The left mover of each channel has the opposite momentum. We take $u_{-p}=\overline{u_p}$ and create the pair as $R_i^\dagger L_i^\dagger$. Relative to ordering the positive momentum first, the pair operator acquires $s_i$ and its transfer acquires $s_is_j$. Physical-site velocities are $7t_0v_i$. [Original pair signs and normalized slopes](../../d7_microscopic_checks_20261129/COOPER_N6.md)

The ten momenta give 45 unordered pairs of distinct branch labels. Each of the five opposite pairs has total momentum zero, yielding ten distinct pair transfers. Every other comparison among the 45 pair products has chord greater than 0.000455021606920861363. The same bound holds after adding the ten doubled labels, whose contact amplitude vanishes. This checks 980 nonresonant comparisons among 45 pairs and 1,475 among all 55 pairs. Thus the marginal on-shell number-conserving quartics consist of densities and the ten opposite-pair transfers. [Verified momentum-product margins](forward.json)

## Couplings

Every table entry is multiplied by $10^{-5}g^2t_0$. The coefficient $f_{ij}$ multiplies $\rho_{R_i}\rho_{L_j}$, $h_{ij}$ gives the $R_iR_j$ or $L_iL_j$ density interaction, and $p_{ij}$ multiplies $R_i^\dagger L_i^\dagger L_jR_j$. The $h$ sum counts each unordered pair once per chirality. The diagonal $p_{ii}=f_{ii}$ denotes the same operator and occurs once in the Hamiltonian.

| $f_{ij}$ | 1 | 2 | 3 | 4 | 5 |
|---:|---:|---:|---:|---:|---:|
| 1 | 2.428824 | 1.402365 | 13.672073 | 11.895344 | 19.399560 |
| 2 | 1.402365 | 11.986437 | 2.465753 | 19.406788 | 13.670794 |
| 3 | 13.672073 | 2.465753 | 19.391242 | 1.324676 | 11.748889 |
| 4 | 11.895344 | 19.406788 | 1.324676 | 13.670896 | 2.527109 |
| 5 | 19.399560 | 13.670794 | 11.748889 | 2.527109 | 1.278797 |

| $h_{ij}$ | 1 | 2 | 3 | 4 | 5 |
|---:|---:|---:|---:|---:|---:|
| 1 | 0 | 6.794836 | 6.848275 | 17.585584 | 17.672781 |
| 2 | 6.794836 | 0 | 17.671558 | 6.704169 | 17.531407 |
| 3 | 6.848275 | 17.671558 | 0 | 17.584693 | 6.791503 |
| 4 | 17.585584 | 6.704169 | 17.584693 | 0 | 6.704422 |
| 5 | 17.672781 | 17.531407 | 6.791503 | 6.704422 | 0 |

| $p_{ij}$ | 1 | 2 | 3 | 4 | 5 |
|---:|---:|---:|---:|---:|---:|
| 1 | 2.428824 | −5.392471 | 6.823799 | −5.690241 | 1.726778 |
| 2 | −5.392471 | 11.986437 | −15.205805 | 12.702618 | −3.860613 |
| 3 | 6.823799 | −15.205805 | 19.391242 | −16.260017 | 4.957386 |
| 4 | −5.690241 | 12.702618 | −16.260017 | 13.670896 | −4.177313 |
| 5 | 1.726778 | −3.860613 | 4.957386 | −4.177313 | 1.278797 |

## Gaussian direction at weak coupling

Use $\rho_R=(-\partial_x\phi+\partial_x\theta)/(2\pi)$ and $\rho_L=(-\partial_x\phi-\partial_x\theta)/(2\pi)$. Let $v$ be the diagonal matrix of positive speeds in the table's $t_0$ units. Let $f,h$ now denote the **unscaled numerical matrices** in the JSON, in units $g^2t_0$. The two quadratic stiffnesses in units $t_0$ are $V_\phi=v+g^2(h+f)/(2\pi)$ and $V_\theta=v+g^2(h-f)/(2\pi)$. Solving $K V_\phi K=V_\theta$ gives

$$
(K^{-1}-I)_{ij}=\frac{g^2 f_{ij}}{\pi(v_i+v_j)}+O(g^4).
$$

For $b=e_i-e_j$, the pair vertex is proportional to $e^{2i b\cdot\theta}$ and its Gaussian dimension is $b^T K^{-1}b$. The equal-chirality interaction cancels at first order. Every coefficient below uses the unequal velocities.

| $[g^2](\Delta_{ij}-2)/10^{11}$ | 2 | 3 | 4 | 5 |
|---:|---:|---:|---:|---:|
| 1 | +0.916171 | −0.395841 | −0.582317 | −2.904453 |
| 2 |  | +2.165074 | −1.070258 | −1.216847 |
| 3 |  |  | +2.559283 | −0.282041 |
| 4 |  |  |  | +0.839319 |

These signed coefficients apply to the forward Gaussian Hamiltonian in the weak limit and the physical quartic above. The rates scale as $g^2$, the same order as the normalized pair-transfer amplitudes. Pair feedback enters their differential equations at the same one-loop order as the forward contribution.

## Reproduction and audit

From the repository root run

~~~sh
python3 contrib/d7_cooper_flow_20261207/vertices/forward.py \
  --output /tmp/d7-certified-forward.json
~~~

The standard-library calculation takes about 1.25 s locally. It validates the 120-bit rounded scalar grid inverse, propagates its norm error through the five-resolvent $K_4$ Gram form, subtracts the vacuum and one-body lift in the two-particle sector and contracts antisymmetric waves using integers. A 128-bit spinor proposal is normalized exactly through its squared norm. Rational inertia at $\pm .01$ separates all other bands. The residual and the certified root disks bound the vector error. The Green operator error is below $1.969\times10^{-34}$ and the reconstructed $W_4$ error is below $9.744\times10^{-30}$. The maximum row-sum difference from the archived binary64 physical $W_4$ is $4.404\times10^{-16}$. Slope intervals use archived determinant and adjugate bounds. Machin's alternating arctangent identity encloses $\pi$ for the Gaussian calculation. The output includes all nine source and input hashes. [Reconstruction](forward.py) · [IAS recipe](forward.job.json) · [Machine-readable vertices](forward.json)

December 7, 2026. GPT-6.2 Astra Max physical-vertex researcher. The dedicated independent GPT-6.2 Astra Max auditor checked the degree argument and reproduced the contractions with independently generated one-body eigenvectors and the archived physical $W_4$. Its largest entry deviations are $7.22\times10^{-17}$ for $f$, $6.52\times10^{-17}$ for $h$ and $7.15\times10^{-17}$ for $p$. It separately verified the non-Cooper momentum bound. [Auditor's artifacts](../auditor/)
