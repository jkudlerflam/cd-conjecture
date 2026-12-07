# Five-channel one-loop flow

**[Proved for the one-loop equations.]** The physical leading quartic of the real reciprocal six-bit seed drives pair transfer between channels 2 and 4 to strong coupling. With $h=10^{11}g^2$ and $s=h\log(\Lambda/E)$, the pole of the one-loop ODE obeys

$$
  0.6201768517494201 < s_* < 0.620176857601763 .
$$

The coefficient of the logarithmic crossover scale is $s_*/10^{11}\simeq 6.2017686\times10^{-12}$ in units of $1/g^2$. A validated flow enters a region where the magnitude of every other pair transfer divided by the 2–4 amplitude tends to zero. This conclusion uses the leading physical vertex, its ten Fermi states and a linearized, weakly interacting continuum. The microscopic gap and Virasoro central charge remain open. [Physical vertex intervals](../vertices/forward.json) · [Pole and channel proof](ESCAPE.md)

## Continuum normalization

Use one clock cell as the unit of length. Energies of the leading one-body symbol come in units of $t_0=\lambda^2g^2 v_0^4$. The positive speeds $v_i$ here are its cell derivatives in units of $t_0$, in channel order of increasing positive momentum. The right movers are at $(-k_1,+k_2,-k_3,+k_4,-k_5)$. Their speeds in units $10^{-16}t_0$ are $2.043228,2.014468,1.906987,1.868819,1.808770$. Left speeds have the opposite sign. A change to physical-site length multiplies both the velocities and the continuum interaction coefficients by seven.

For $Q_i^\dagger=R_i^\dagger L_i^\dagger$, write the opposite-chirality interaction as

$$
  \int dx\left[\sum_{i,j} f_{ij}\rho_{Ri}\rho_{Lj}
     + \sum_{i<j} c_{ij}(Q_i^\dagger Q_j+Q_j^\dagger Q_i)\right] .
$$

Here $f,c$ denote the intensive coefficients divided by $t_0$. They equal $g^2$ times the corresponding entries of the supplied vertex table. The normalized $1/M$ in the matrix element on $M$ cells matches this convention. Each $f_{ij}$ already includes direct and exchange contractions with their relative fermion sign. The diagonal $Q_i^\dagger Q_i=\rho_{Ri}\rho_{Li}$ is counted once in $f_{ii}$. Reversing the order of the two creation operators in channel $i$ flips the corresponding off-diagonal $c_{ij}$. Simultaneous row and column flips leave the flow covariant. The same-chirality couplings multiply $\rho_{Ri}\rho_{Rj}+\rho_{Li}\rho_{Lj}$ for $i<j$. At this order they enter the Gaussian velocities. The logarithmic shell with two co-propagating lines vanishes. Their corrections to the pair dimensions begin beyond the linear forward shift.

All 55 unordered two-momentum sums, including repeats, were checked modulo $2\pi$. The only coincident sums are the five distinct opposite pairs at zero total momentum, giving ten unordered collisions. Distinct noncoincident sums have chord distance greater than $0.00045502160$. This closes the list of leading quartics for the specified roots. [Kinematic and signed forward data](../vertices/forward.json)

## Current algebra

Choose $J_{R,ij}={:}R_i^\dagger R_j{:}$, with the same order for $L$. Then $Q_i^\dagger Q_j=J_{R,ij}J_{L,ij}$. In the imaginary-time OPE the two single contractions of $J_{R,ij}(x,\tau)J_{R,kl}(0,0)$ give

$$
 \delta_{jk}G_{R,j}J_{R,il}-\delta_{il}G_{R,i}J_{R,kj},
 \quad G_{R,j}=[2\pi(v_j\tau-i x)]^{-1},
 \quad G_{L,j}=[2\pi(v_j\tau+i x)]^{-1}.
$$

The angular integral of $G_{R,i}G_{L,j}$ in a logarithmic shell is $B_{ij}\,d\ell$, where $B_{ij}=1/[\pi(v_i+v_j)]$. The Wilson cumulant contributes a minus sign. The two orders of distinct vertex insertions remove its factor of $1/2$. A $c_{ij}c_{ji}$ contraction reduces $f_{ii}$ by $B_{jj}|c_{ij}|^2d\ell$ and increases $f_{ij}$ by $B_{ij}|c_{ij}|^2d\ell$. The intermediate channel in $c_{ik}c_{kj}$ reduces $c_{ij}$ by $B_{kk}c_{ik}c_{kj}d\ell$. Inserting one density and one pair produces both signs of the forward term below. This accounts for the particle-particle and crossed particle-hole logs. Our two-channel reduction agrees with the spinless ladder equations (19) in Le Hur and Rice. [Independent normalization reference](https://arxiv.org/pdf/0812.1581#page=14)

Set $F_{ij}=B_{ij}f_{ij}$, $P_{ij}=c_{ij}/(2\pi\sqrt{v_iv_j})$ for $i\ne j$, $P_{ii}=0$ and $\rho_{ij}=4v_iv_j/(v_i+v_j)^2$. Reciprocity makes $F,P$ real symmetric. Put $D_{ij}=F_{ii}+F_{jj}-2F_{ij}$. With a dot denoting $d/d\ell$, the dimensionless one-loop equations are

$$
 \dot F_{ii}=-\sum_{j\ne i}P_{ij}^2,\qquad
 \dot F_{ij}=\rho_{ij}P_{ij}^2\quad(i\ne j),\qquad
 \dot P_{ij}=-D_{ij}P_{ij}-\sum_{k\ne i,j}P_{ik}P_{kj}.
$$

The pure-density manifold has zero beta. In a single spinless channel the Cooper and Peierls contributions cancel. In two channels $D=D_{12}$, $P=P_{12}$ satisfy $\dot D=-2(1+\rho_{12})P^2$, $\dot P=-DP$, so $D^2-2(1+\rho_{12})P^2$ is constant. In any number of channels, $F_{ii}+\sum_{j\ne i}F_{ij}/\rho_{ij}$ is constant for every $i$. The independent full-index contraction uses the unsimplified current tensor. [Tensor audit](../auditor/current_audit.py)

The linearized Gaussian shift is $\Delta_{ij}-2=D_{ij}+O(h^2)$. The bare shifts are negative for $13,14,15,24,25,35$, and positive for the other four edges. The largest negative coefficient occurs on 1–5, with $D_{15}/h=-2.90445310$. On 2–4, $D_{24}/h=-1.07025801$ and $P_{24}/h=1.04195653$. Its *initial* derivative $d(P_{24}/h)/ds=-0.88990998$ includes three products of transfers through the other channels. Thus even the ultimately dominant pair first decreases. The full nonlinear flow fixes its fate.

## Weak thresholds and the relative phase

The one-loop beta is homogeneous of degree two. For $X=(F,P)/h$ the same polynomial gives $dX/ds$. The initial maximum absolute coordinate is $1.61837098$. Standard-library RK4 with four successive step scales gives the following first threshold times. These examples use the frozen leading continuum inputs. A pointwise finite-$g$ band and density matching is a separate calculation. [Output and step-size convergence](flow.json)

| Physical $g$ | $h$ | Physical threshold $\lVert(F,P)\rVert_\infty$ | $s$ at threshold | $\log(\Lambda/E)$ |
|---:|---:|---:|---:|---:|
| $10^{-7}$ | $10^{-3}$ | 0.01 | 0.57036715 | 570.37 |
| $10^{-7}$ | $10^{-3}$ | 0.1 | 0.61517930 | 615.18 |
| $10^{-8}$ | $10^{-5}$ | 0.01 | 0.61967681 | 61967.68 |
| $10^{-8}$ | $10^{-5}$ | 0.1 | 0.62012684 | 62012.68 |

All four thresholds are reached by positive $P_{24}$. For instance, when $P_{24}/h=100$, the largest other transfer is $0.03897\,P_{24}$. At $P_{24}/h=10^4$ its ratio is $0.01208$ or smaller. The limiting ratios $F_{22}/P_{24}$ and $F_{44}/P_{24}$ both equal $-1/\sqrt{2(1+\rho_{24})}\simeq-0.500176$. The limiting $F_{24}/P_{24}$ is $\rho_{24}/\sqrt{2(1+\rho_{24})}\simeq+0.499472$. All other pair and density ratios tend to zero. This formal large-amplitude limit characterizes the first direction to leave weak coupling as $h\to0$. At a fixed small exit threshold $\varepsilon$, the largest companion pair amplitude is $O(\varepsilon(h/\varepsilon)^{27/883})$ by the invariant-region proof. [Exact cone and ratio bound](ESCAPE.md)

In bosonization the transfer and its Hermitian conjugate give a cosine of $2(\theta_2-\theta_4)$ up to a constant phase. It preserves the total charge and targets one relative mode at the first strong-coupling scale. Pinning this relative phase is the usual strong-coupling interpretation. A nonperturbative relative gap, the fate of the other modes after this crossover and the final microscopic central charge require further information.

The cutoff $\Lambda$ must lie in the linearized pocket regime. The exponential scale $\Lambda\exp[-s_*/(10^{11}g^2)]$ is a one-loop crossover estimate. Higher beta coefficients, higher orders in the port and conversion, sea self-energies and the ultraviolet matching affect any physical gap scale. At fixed total filling the common chemical potential can shift, and the individual pockets can exchange charge. Fixing the bare common field specifies a different ensemble. Reciprocity keeps the opposite pairs momentum matched while ten simple crossings survive. The extremely slow velocities make the persistence of those crossings at finite coupling an independent condition. This flow concerns the selected equal-length sector and the leading two-port, fourth-conversion-order quartic.

## Reproduction

From the repository root, these standard Python commands reproduce the real ODE and its rigorous interval certificate.

```sh
base=contrib/d7_cooper_flow_20261207
python3 "$base/flow/one_loop.py" "$base/vertices/forward.json" \
  --meshes 0.02 0.01 0.005 0.0025 --output /tmp/d7-cooper-rk4.json
python3 "$base/flow/certify_escape.py" "$base/vertices/forward.json" \
  --output /tmp/d7-cooper-escape.json
```

The unrestricted RK4 calculation takes under one second locally. The integer interval calculation takes several seconds. Both carry the physical vertex input digest. The flow derivation, integrators and cone proof were produced December 7, 2026 by the GPT-6.2 Astra Max flow researcher and checked separately by the dedicated GPT-6.2 Astra Max auditor.
