# Independent audit of the reciprocal five-channel flow

**[Checked, leading quartic and one-loop continuum flow.]** Six of the
ten pair transfers start on the relevant side of the Gaussian dimension
threshold. The full one-loop equations run toward a strong transfer
between channels 2 and 4. Independently integrating the chiral current
tensor gives a formal pole at \(10^{12}g^2\log(E_0/E)=6.20177\).
The leading bare defect is largest in channel \(1\leftrightarrow5\).
The intervening flow is essential to identifying the first strong
channel. The microscopic central charge remains undetermined.
[Physical input](../../d7_larger_n_20261129/audit/input_n6_pilot.json) ·
[Independent output](current_audit.json)

## Physical and kinematic checks

The cell has seven sites, with six payload bits in the selected uniform
W-head sector of the nearest-neighbour \(d=7\) chain. We use the four
real controls and carrier mass of the archived reciprocal seed. The
one-body energies are in \(t_0=\lambda^2g^2v_0^4\) units, with endpoint
probability \(v_0^2=(2-\sqrt2)/16\). A bare scattering amplitude per cell
is \(g^2t_0\Gamma\). The two-cell quartic kernel is the vacuum-normal-ordered
coefficient at this port and conversion order. A ring matrix element
between two normalized momentum pairs has the additional factor \(1/M\)
for \(M\) cells. Converting a velocity and continuum contact vertex from
cell length to site length multiplies both by seven.
[Archived physical kernel](../../d7_microscopic_checks_20261129/data/cooper/n6_reciprocal.json) ·
[Previously audited clock and port normalization](../../d7_microscopic_checks_20261129/auditor/N6_COOPER.md)

I reconstructed the Bloch states at the rational root box centers with
65-digit sine-product Green functions. In order of increasing positive
root \(k_i\), the five right movers have momenta
\((-k_1,+k_2,-k_3,+k_4,-k_5)\). For each pair the left wave is the
complex conjugate. I formed exterior products of the amplitudes on
two physical cells, with the relative Bloch phase included, and
contracted the archived literal 66-by-66 two-particle coefficient.
Each ordered-wedge matrix element already contains direct and exchange.
There is one coefficient for each diagonal \(R_i^\dagger L_i^\dagger
L_iR_i\). The common diagonal of the Cooper and forward tables must
enter the Hamiltonian once. The literal and independently rational
forward, same-chirality and Cooper coefficients agree within
\(7.22\times10^{-17}\) in \(\Gamma\). The velocities agree to the
displayed binary64 values. The rational coefficients provide the
more accurate signs and input error bounds.
[Rational vertices](../vertices/forward.json) · [Comparison](current_audit.json)

I also checked kinematic closure directly using exact rational centers
in each Cayley chart. The chord error for a root is at most the box width
because both circle maps have derivative norm at most two. Add the two
root errors for a product of unit phases. Among 55 unordered products,
including repeated incoming or outgoing labels, the ten distinct-pair
comparisons between the five opposite pairs coincide. All 1,475 other
comparisons have chord strictly above \(0.0004550216\). Pair transfer is
the only nonforward scattering with four distinct Fermi labels at this
order. This is a statement about the ten leading roots. Momentum gaps
at finite coupling require separate control of Fermi-point motion.
[Root certificate](../../d7_larger_n_20261129/audit/certificate_n6_pilot.json) ·
[Exact exclusion check](current_audit.py)

At fourth conversion order the full-Fock operator has fermionic degree
at most four. To check the vertices researcher's degree argument, gauge
away the A walk by the bit parity strictly to the left of the head
in its cell. The gauged \(A R1\leftrightarrow B R0\) conversion is a
single within-cell Jordan–Wigner fermion. Its proportionality sign
depends on head data alone. The gauged resolvent acts on clock
coordinates independently of all occupations. In the global order
with the left cell first, a right conversion acquires the left-cell
parity \(P_L\). Either port endpoint contributes \(P_L\) exactly when
its left head is A. Moving these parities to the end of a path produces
only fixed signs from odd left conversions. Their net exponent is
the sum of the two left endpoint A indicators and the number of right
conversions. Its parity vanishes, since right conversions toggle A
and each endpoint has exactly one A across the two heads. Each conversion
adds or removes a bit together with an A. An endpoint-to-endpoint path
conserves number and has at most four global fermion factors. This argument
uses the two-active-head return at order \(\lambda^2g^4\). At this order
finite-density normal ordering can change the scalar and quadratic terms.

## One-loop contraction and Gaussian check

Write the coefficient \(G_{ab;cd}\) of
\(:J_R^{ac}J_L^{bd}:\), where \(J^{ac}=\psi_a^\dagger\psi_c\).
It is the amplitude from \(R_cL_d\) into \(R_aL_b\), with each pair
created right first. The single-contraction current OPE has two terms,
\(\delta_{ce}J^{ag}G_c(x)-\delta_{ag}J^{ec}G_a(x)\) for
\(J^{ac}(x)J^{eg}(0)\), where \(G_c(x)\) is the chiral free propagator.
Let \(B_{mn}=1/[\pi(v_m+v_n)]\), with \(v_m\) the positive cell speed.
The opposite-chirality space-time loop gives \(B_{mn}\,d\ell\).
In a momentum shell the frequency integral gives
\(1/[(v_m+v_n)|p|]\), with both signs of \(p\) included. The second
cumulant has a minus sign and a factor \(1/2\). The two vertex orderings
cancel the latter. Applying the chiral OPE on both sides gives

\[
 \frac{dG_{ab;cd}}{d\ell}
  =\sum_{mn}B_{mn}\bigl(G_{an;md}G_{mb;cn}
                    -G_{ab;mn}G_{mn;cd}\bigr).
\]

The exchange and Cooper contractions cancel for a lone density coupling.
A same-chirality pair of propagators puts both frequency poles on the
same side and yields no shell logarithm. The code generates every term
directly from this equation and tests closure for all \(5^4\) outputs.
It evolves all 45 resonant ordered entries, keeping the two
orientations of \(F_{ij}\) and \(C_{ij}\) separate.
For two channels the contraction reproduces the four spinless ladder
equations with their unequal velocity denominators.
[Ledermann and Le Hur, Eq. (10)](https://arxiv.org/pdf/cond-mat/9910187) ·
[Full tensor implementation](current_audit.py)

For comparison with the reduced flow, define the dimensionless
\(F_{ij}=B_{ij}G_{ij;ij}\) and \(P_{ij}=\sqrt{B_{ii}B_{jj}}G_{ii;jj}\)
for \(i\ne j\), with \(P_{ii}=0\). Time reversal implies \(F_{ij}=F_{ji}\).
The source Hamiltonian admits real \(P\) in the stated convention.
Writing \(\rho_{ij}=4v_iv_j/(v_i+v_j)^2\) and
\(D_{ij}=F_{ii}+F_{jj}-2F_{ij}\), the contractions reduce to

\[
 F'_{ii}=-\sum_{j\ne i}|P_{ij}|^2,\qquad
 F'_{ij}=\rho_{ij}|P_{ij}|^2,\qquad
 P'_{ij}=-D_{ij}P_{ij}-\sum_{m\ne i,j}P_{im}P_{mj}.
\]

The Gaussian problem gives an independent normalization. With \(v\)
the diagonal speed matrix, \(f\) the dimensional mixed-chirality
forward matrix and \(h\) its same-chirality counterpart,
\(V_N=v+(h+f)/(2\pi)\) and \(V_J=v+(h-f)/(2\pi)\).
The positive inverse Luttinger matrix satisfies \(L V_J L=V_N\).
To first order, \((v_i+v_j)\delta L_{ij}=f_{ij}/\pi\). The vertex
\(\exp[2i(\theta_i-\theta_j)]\) thus has dimension \(2+D_{ij}\)
to this order. The full positive Gaussian matrix root, including \(h\),
reproduces all ten derivatives. Errors on halving the central-difference
step go from \(1.11\times10^{-7}\) to \(2.77\times10^{-8}\) to
\(6.92\times10^{-9}\) in \((\Delta-2)/(10^{12}g^2)\).
[Comparisons at three step sizes](current_audit.json)

## Perturbative scale and the dominant pair

Set \(\epsilon=10^{12}g^2\), \(s=\epsilon\log(E_0/E)\), and divide
the initial \(F,P\) by \(\epsilon\). The resulting variables obey
the same homogeneous equations in \(s\). Their initial largest
absolute mixed-forward and pair entries are 0.16183710 and 0.13708301.
The initial dimension defect divided by \(\epsilon\) is \(-0.29044531\)
for \(1\leftrightarrow5\) and \(-0.10702580\) for \(2\leftrightarrow4\).
Pairs 13, 14, 15, 24, 25 and 35 have negative defects.
[Detailed signed results](current_audit.json)

I checked the gradient-flow criterion used to certify runaway. For
independent entries \(i<j\) define

\[
 U=-\tfrac12\sum_{i<j}D_{ij}|P_{ij}|^2
   -\sum_{i<j<k}\mathrm{Re}(P_{ij}P_{jk}P_{ki}).
\]

Each cyclic product is invariant under rephasing the channel pairs,
including an exchange of pair creation order. For the real source
the Euclidean coordinates
\(x=(F_{ii}/\sqrt2,\ F_{ij}/\sqrt{\rho_{ij}},\ P_{ij})\) give
\(x'=\nabla U\). Euler's identity \(x\cdot\nabla U=3U\) and
Cauchy–Schwarz imply
\((U/\|x\|^3)'\ge 0\). If \(U(s_0)>0\), integrating
\(\|x\|'\ge 3U(s_0)\|x\|^2/\|x(s_0)\|^3\) forces finite-time
escape by \(s_0+\|x(s_0)\|^2/[3U(s_0)]\).
My numerical \(U\) goes from \(-0.00655274\) initially to
\(+0.00043109918\) at \(s=2\), where \(\|x\|^2=0.15107118\).
The flow researcher's separate interval calculation bounds the same
trajectory with integer outward rounding. I checked its Picard tube,
the convolution recurrence for the unsymmetrized bilinear map, and
the use of the tube to bound the last Taylor coefficient.
[Interval integrator](../flow/certify_escape.py)

The independent ODE evolves the full current tensor \(y\) in
the rescaled time \(dt=\|y\|\,ds\), with unit direction and
\(\log\|y\|\) as dependent variables, and integrates \(ds/dt\).
Two tolerances differing by a factor of 20 return
\(s_\star=6.201768575205\) and \(6.201768575215\).
Their agreement measures numerical convergence. The strong-coupling
scale predicted by the one-loop calculation has leading logarithm
\(\log(E_0/E_{\rm strong})\sim 6.20177/(10^{12}g^2)\) as
\(\epsilon\to0\). The perturbative theory reaches its boundary
before the mathematical pole. \(E_0\) is the ultraviolet cutoff of
the linearized patches. Matching this scale to a microscopic gap
requires additional control.

### Certified limiting direction of the one-loop equations

The separate interval solver in units \(s/10=10^{11}g^2\ell\) reproduces
byte for byte on rerun. At \(s/10=79/128\), put \(P=P_{24}>0\) and
\((A,B,C)=(-F_{22},-F_{44},F_{24})/P\). The interval enclosure puts
these three ratios strictly inside \([0.45,0.55]\), all other pair
ratios below 0.033982 in absolute value, and all other forward or
diagonal ratios below 0.009781. The independent 45-entry numerical
tensor also lies in every corresponding certified interval.
[Cone entry and rational wall checks](cone_audit.json) ·
[Verified trajectory](../flow/escape.json)

I independently verified forward invariance with bounds \(M=0.05\)
on the other pair ratios and \(H=0.025\) on the other density ratios.
Write \(r=P'/P^2=A+B+2C-\sum_{j\ne2,4}(P_{2j}/P)(P_{j4}/P)\) and
\(d\tau=P\,ds\). Throughout this cone,
\(717/400\le r\le883/400\). At the lower and upper \(A,B\) walls,
their derivatives in \(\tau\) are respectively at least \(413/8000\)
and at most \(-267/8000\). The corresponding bounds for \(C\) are
\(693/8000\) and \(-767/8000\). The other density walls have strictly
inward derivatives since their source is at most \(4M^2<rH\).

Let \(m(\tau)\) be the maximum absolute spectator pair ratio. An edge
sharing a single dominant endpoint has one triangle source involving
\(P_{24}/P=1\) and two bounded by \(M m\). Its upper Dini derivative
at a maximizing edge is at most \((0.55+3H+1+2M-r)m\le-27m/400\).
An edge with two spectator endpoints receives three triangle terms
bounded by \(Mm\), giving \((4H+3M-r)m\le-617m/400\).
Hence \(m\to0\) and \(m\le m_0(P/P_0)^{-27/883}\). The positive lower
and upper bounds on \(r\) force a finite pole in \(s\) and
\(\tau\to\infty\). All spectator densities then decay in ratio as their
forcing tends to zero and their damping is at least \(717/400\).

The ratio equations imply \((A-B)'=-r(A-B)+o(1)\) and
\((C-\rho_{24}A)'=-r(C-\rho_{24}A)+o(1)\) in \(\tau\).
Both differences tend to zero. Thus
\(A'=1-2(1+\rho_{24})A^2+o(1)\). Trapping \(A\) on each side of the
unique positive equilibrium proves convergence to the isolated
two-channel direction. This is an analytic asymptotic statement about
the interval-initialized one-loop equations.
[Independent rational bounds](cone_audit.py)

Put
\(\rho=\rho_{24}=0.9985932643\), \(a=[2(1+\rho)]^{-1/2}=0.5001759348\),
and \(\delta=s_\star-s\). The isolated 2,4 equations have the
singular solution

\[
 P_{24}=a/\delta,\quad F_{22}=F_{44}=-a^2/\delta,\quad
 F_{24}=\rho a^2/\delta .
\]

The tensor flow's last sampled \(F/P_{24}\) agrees with this direction
within \(8\times10^{-15}\). For a spectator \(j\), linearizing about
this ray gives a matrix with diagonal \(a^2\) and off-diagonal \(-a\),
divided by \(\delta\), on \((P_{2j},P_{4j})\). Its exponents are
\(a^2+a=0.75035190\) and \(a^2-a=-0.24999997\).
Relative to \(P_{24}\), even a growing transverse component decreases
as \(\delta^{0.24964810}\) at linear order. At the first strong scale
\(\delta=O(\epsilon)\), its physical coupling under this one-loop
asymptotic is \(O(\epsilon^{0.24964810})\).
This identifies a candidate relative-field locking operator
\(\cos[2(\theta_2-\theta_4)+\varphi]\) in the effective description.
The sign of a single \(P_{24}\) depends on the pair convention.
The common charge drops out of every such difference. Other relative
modes can have further scales after this pair becomes strong.

The audit linearizes at the limiting Fermi sea. Fixing total filling
constrains the sum of the signed Fermi-point shifts. It does not fix all
five radii individually. Holding the input chemical potential fixed
instead gives a different sea-normal-ordered quadratic correction.
Time reversal preserves opposite pairs as long as the five pockets
survive. Applying the leading flow to the finite-coupling microscopic
chain requires control of that reconstruction, higher port/conversion
orders, selection of the proposed sector, and infrared matching. A
formal one-loop runaway establishes neither the number of surviving
unitary compact Virasoro modes nor their microscopic central charge.

## Reproduction and provenance

GPT-6.2 Astra, max reasoning, dedicated auditor, 2026-12-07. The
physical Green reconstruction reused the previous independently written
audit routine. The vertex contractions, full-tensor OPE generator,
Gaussian covariance and desingularized ODE here were implemented
independently of the two researchers' current implementations.
Repeating the 65-digit band calculation at 80 digits yields identical
cell slopes, three bare tables, and numerical pole at the saved
binary64 precision. The local audit runs in under one second with
NumPy, SciPy and mpmath.
No IAS job was submitted by the auditor. From the repository root run

```sh
dir=contrib/d7_cooper_flow_20261207
python3 "$dir/auditor/current_audit.py" --compare "$dir/vertices/forward.json" --output /tmp/d7-current-audit.json
python3 "$dir/auditor/cone_audit.py" --output /tmp/d7-cone-audit.json
```

The optional comparison runs after the independent integration. The
JSON records source digests, numerical package versions, solver
tolerances, and both trajectories.
