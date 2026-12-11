# d = 4 nearest-neighbour chains: largest known c, bounds, starting points

Status: draft, adversarially checked 2026-12-11 (see [../adversary/ATTACK.md](../adversary/ATTACK.md) C6); corrections applied in place and marked *Correction*.

Literature agent, 2026-12-11. Scope: translation-invariant (TI), Hermitian, strictly nearest-neighbour (NN) chains on (C^4)^⊗L,
the Latorre–Sierra bound c ≤ d − 1 = 3. Complements `lit.md` §2(c), which already lists SU(4)_1 (c = 3), spin-3/2
Takhtajan–Babujian SU(2)_3 (c = 9/5) and the unrealized Sp(4)_2 ≅ SO(5)_2 (c = 4).

Tags. [read] = abstract or relevant pages opened (via the WebFetch tool; arxiv.org was reachable that way, but not from the
shell). [recalled] = memory or search-snippet only. [own] = my arithmetic, checked by the script described in §6, not from
the literature. X ≡ S_i·S_{i+1} for spin 3/2. P_J = projector onto total spin J of the bond. P = swap, K = symplectic
contraction (K = 4 P_0 on spin-3/2, [own, numerically checked]).

## 0. Summary table

| model | NN bond Hamiltonian h_{i,i+1} | c | unitary | strictly d=4 NN TI? | ref | tag |
|---|---|---|---|---|---|---|
| SU(4) ULS (spin-3/2 / spin-orbital / ladder rung) | +P = P_3+P_1−P_2−P_0 = −(9/8)[X − (44/81)X² − (16/81)X³] + const | **3** (SU(4)_1) | yes | yes | Sutherland 1975; 2311.08099 | [read] |
| Kugel–Khomskii region V (incl. SO(4) ladder J_4 ≥ 4J_1) | (S·S + x)(T·T + y), x, y below SU(4) pt. | **3** (≈ SU(2)_2×SU(2)_2, two velocities) | yes | yes (site = spin⊗orbital) | Itoi–Qin–Affleck cond-mat/9910109; Azaria et al. cond-mat/9903047; Fuji et al. 2602.17029 | [read] |
| Sp(4)=SO(5) spin-3/2 line, J_0 < J_2 | −(J_0 P_0 + J_2 P_2) | gapless; c not stated (3 near SU(4)? see §1.1) | yes | yes | Hung–Wang–Wu 1103.1926; Wu cond-mat/0409247 | [read] |
| Sp(4) integrable point | P + K/3 = −(2/3)(P_0 + 3P_2) + 1 | ≈ 3 [numerical, adversary C6]; the earlier "2" over-read Martins' abstract | yes | yes | Martins cond-mat/0012159 | [numerical] |
| Spin-3/2 Takhtajan–Babujian | P_1 + (3/2)P_2 + (11/6)P_3 ∝ −X + (8/27)X² + (16/27)X³ | 9/5 (SU(2)_3) | yes | yes | LS 2403.17242 table | [read]+[own] |
| Spin-3/2 bilinear–biquadratic–bicubic, LL phase / DM–LL line | J X + K X² + L X³ | 1 (SU(2)_1); tetramer phase "maybe critical" | yes | yes | Chen–Hu–Pan–Wang 2311.08099 | [read] |
| Spin-3/2 J_1–J_2–J_3 | J_1 X + J_2 S_{i−1}·S_{i+1} + 3-site | 9/5 (SU(2)_3 lines) | yes | **no** (NNN + 3-site) | Chepiga–Affleck–Mila 2002.08982 | [read] |
| Spin-1/2 Hubbard, generic filling | −t Σ_σ(c†c+h.c.) + U n↑n↓ − μ n (JW → NN on d=4) | 2 (U ≠ 0); 1 at half filling U>0; 2 at U=0 | yes | yes (after JW; fermionic sign stays NN) | Frahm–Korepin 1990; Essler et al. book | [recalled] |
| SO(4) (vector = (½,½)) Reshetikhin / decoupled S and T chains | S·S + T·T | 2 (SO(4)_1 = SU(2)_1²) | yes | yes | Tu–Zhang–Xiang 0806.1839 (general n) | [recalled] |
| Generalized two-leg ladder (rung = site) | J_1, J_⊥, J_d, J_rr, J_11, J_dd | 3 at SU(4) point; self-dual lines c = 1 | yes | yes | Lecheminant–Totsuka cond-mat/0405275 | [read] |
| Ladder with cyclic exchange | J(legs+rungs) + K(P_□ + P_□⁻¹) | no gapless phase reported (all gapped) | yes | yes | Läuchli–Schmid–Troyer cond-mat/0206153 | [read] |
| Z_4 clock / parafermion, Ashkin–Teller, 4-state Potts | −J(Z†Z′+h.c.) − f(X+X†) (+AT term) | ≤ 1 for NN | yes | yes | Li–Yang–Tu–Cheng 1407.3790; Rossini–Vicari 2601.18922; LS table | [read] |
| Two decoupled qubit chains (XX/Heisenberg each) | h_A ⊗ 1 + 1 ⊗ h_B | 2 | yes | yes | trivial | [own] |
| γ-matrix chain (Siew–Chandrasekharan–Kaul) | J Σ_μ γ^μ_iγ^μ_{i+1} + h γ^5 | 1 (SU(2)_1) | yes | yes | 2406.04120 | [read] |
| Two coupled golden chains (N=2) | 3-site golden terms + K H¹H² + penalty U | ≈1.77 max | yes | **no** (3-site, constraint by penalty) | Antunes–Rong 2507.14280 | [read] |
| so(5)_2 anyon chain | fusion-path projectors | ≤ 8/7 | yes | **no** (constrained, MPS site d=6) | Finch et al. 1404.2439 | [read] |
| U_q[sl(2\|2)^(2)] extended Hubbard (d = 4) | integrable, γ-deformed EKS | "c = −1" | **no** | yes | Malvezzi–Martins 0910.2500 | [read] |
| EKS (sl(2\|2)) / BGLZ (gl(2\|1), 4-dim) models | integrable extended Hubbard | not found; at γ=0 quadratic dispersion (EKS) | yes | yes | Bracken et al. cond-mat/9410026; 0910.2500 | [read], c unknown |

**Answer to Q1.** The largest c known for any TI, Hermitian, strictly NN chain with d = 4 is **c = 3**, at the SU(4)_1
Uimin–Lai–Sutherland point and in the extended gapless region around it (Kugel–Khomskii region V; the J_0 ≤ J_2 side of the
Sp(4) line is a plausible further example, see §1.1). Every c = 3 example I found is SU(4)_1 = SO(6)_1 (six Majoranas) or a
marginal deformation of it. I found no d = 4 NN example with 3 < c, and none with 9/5 < c < 3 other than the c = 2 points
(decoupled chains, Hubbard, the Sp(4) integrable point).

## 1. Model families with a 4-dimensional site

### 1.1 Spin-3/2 with SU(2) or Sp(4) ≅ SO(5) symmetry

- Two spin-3/2s decompose as J = 3, 1 (symmetric, 7 + 3 = 10) and J = 2, 0 (antisymmetric, 5 + 1 = 6). So P = P_3 + P_1 − P_2 − P_0
  [own, checked], and the generic SU(2)-invariant bond is J X + K X² + L X³ (three parameters up to scale; 2-sphere).
- Sp(4) ≅ Spin(5) acts on the 4 = spin-3/2 multiplet, and 4⊗4 = 1 ⊕ 5 ⊕ 10 with 1 = (J=0), 5 = (J=2), 10 = (J=1,3). So the
  Sp(4)-invariant NN bonds form a one-parameter family (up to scale and constant) h = −(J_0 P_0 + J_2 P_2) [Wu, Hu, Zhang,
  PRL 91, 186402 (2003), cond-mat/0302165, recalled; Hung–Wang–Wu 1103.1926, read]. Cold-atom origin: J_0 = 4t²/U_0,
  J_2 = 4t²/U_2, one F = 3/2 fermion per site [read, 1103.1926].
- Special points on that line:
  - J_0 = J_2: SU(4) ULS, c = 3 [read].
  - J_2 = 0: −P_0 is a Temperley–Lieb point with loop weight 4 (SU(4) acting as 4 ⊗ 4̄ on alternating sites), dimerized and gapped
    [own; consistent with the dimerized phase of 1103.1926].
  - J_0 : J_2 = 1 : 3: the integrable sp(4) (C_2) fundamental chain. I verified numerically that R(u) = u(u+3)·1 + (u+3)P − uK
    satisfies Yang–Baxter on spin-3/2 and gives h = P + K/3 = −(2/3)P_0 − 2P_2 + 1 [own]. Martins cond-mat/0012159 [read] studies
    this chain at "J_0/J_1 = J_0/J_2 = 1/3" and finds that **c = N = 2 for Sp(2N) = Sp(4)**, described by 2N Majoranas, *not* the
    Sp(4)_1 WZW value N(2N+1)/(N+2) = 5/2. The sign that makes it the "antiferromagnetic" point is [own, by analogy with
    Sp(2) = SU(2), where +h is the AF Heisenberg chain].
  - Phase diagram [read, 1103.1926]: dimerized for J_0 > J_2; "gapless spin liquid" with four-site periodicity and exponent ≈ 1.5
    for J_0 ≤ J_2. No central charge is given there, and Wu's bosonization (cond-mat/0409247) [read] identifies the gapless phase
    with the SU(4) Heisenberg model and also gives no c.
  - *Correction (adversary C6).* Martins' abstract gives no coupling ratio or regime, only "2N Majoranas"; the ratio 1:3 and the sign above are this survey's own. Numerically, the critical sign h = −(2/3)P_0 − 2P_2 reads c_mid(8,16) = 3.44 and c_mid(16,32) = 3.15 on open DMRG chains, against 3.18 / 3.00 for SU(4) at the same settings, so c = 2 is excluded at these sizes and the point is consistent with the c = 3 gapless phase (c = 5/2 not strictly excluded). The opposite sign has a degenerate, frustration-free ground state. The tension below is resolved in favour of c ≈ 3.
  - **Tension [own, now resolved; see correction above].** If the whole J_0 < J_2 region were a single SU(4)_1-like phase with c = 3, the integrable point with c = 2
    could not lie inside it. So either the c = 2 claim refers to a different sign or regime, or the J_0 < J_2 side holds a
    c = 3 → c = 2 transition. This should be resolved numerically. It is cheap (one parameter) and directly relevant: it tells
    us whether Sp(4)-invariant deformations can *raise* c anywhere.
- General BBB spin-3/2 [read, Chen–Hu–Pan–Wang 2311.08099]: the phases are FM, dimer, Luttinger liquid (SU(2)_1-like), stripe-Q,
  tetramer (possibly critical, "needs further analysis"), and a small nematic sliver near φ/π ≈ 1.80. It contains two SU(4) points,
  FM-type and AF-type. The AF SU(4) bond is P ∝ −X + (44/81)X² + (16/81)X³, which matches the "81, −44, −16" form quoted there
  up to overall sign [own check]. No c > 3 is reported.
- Takhtajan–Babujian spin 3/2: h = Σ_J H_J P_J with harmonic numbers H_J = 1, 3/2, 11/6 for J = 1, 2, 3, giving
  h ∝ −X + (8/27)X² + (16/27)X³ [own; the recipe reproduces X − X² at spin 1]. It is SU(2)_3, c = 9/5 [read, LS table].
  Chepiga–Affleck–Mila 2002.08982 [read] find SU(2)_3 lines (c = 9/5) ending at multicritical end points, but only with
  J_2 and three-site J_3, so not strictly NN.
- Why SU(2)_k with k > 3 is not expected at spin 3/2: an SU(2)_k critical point of a spin-s chain is generically reached with
  k ≤ 2s, and half-integer s requires odd k (LSM/anomaly) [recalled, Affleck–Haldane 1987]. So SU(2)-symmetric spin-3/2
  chains plausibly cap at 9/5 unless extra sectors close simultaneously.

### 1.2 SU(2)×SU(2) spin–orbital (Kugel–Khomskii) and ladders with the rung as the site

- h = (S·S + x)(T·T + y) [read, Itoi–Qin–Affleck cond-mat/9910109; Chen–Wang–Li–Zhang cond-mat/0606194]. At x = y = 1/4,
  4h = P_S P_T = P, the SU(4) point [own]. Equivalently J_1 S·S + J_2 T·T + K(S·S)(T·T) with SU(4) at J_1 = J_2 = K/4
  [read, Azaria–Gogolin–Lecheminant–Nersesyan cond-mat/9903047].
- Itoi–Qin–Affleck [read]: phase V is an extended gapless region. Its fixed line is SU(4)_1 at the SU(4) point and two SU(2)_2 WZW
  models (c = 3/2 + 3/2 = 3) with different velocities elsewhere. The IV–V transition is generalized KT. A tricritical point
  II/IV/V has orbital velocity → 0, so it is not a CFT. Azaria et al. [read] find a critical region flowing to SO(6)_1 (c = 3)
  and massive regions with exponentially small gaps.
- Chen–Wang–Li–Zhang [read] map eight phases. x = y = 1/4 is "a multicritical point with four neighboring phases" and a
  local maximum of spin–orbital entanglement. No c > 3 is reported.
- Other SU(4)-type results: Li–Ma–Shi–Zhang, PRL 81, 3527 (1998), SU(4) theory of spin-orbital systems; Yamashita–Shibata–Ueda,
  PRB 58, 9114 (1998), DMRG at the SU(4) point (c = 3) [both recalled, not opened].
- Generalized ladder [read, Lecheminant–Totsuka cond-mat/0405275]. All four-spin couplings between rungs are NN in the rung
  index, so this is a d = 4 NN chain. The phases are an SU(4)_1 point (c = 3), four SO(6) Gross–Neveu massive phases, and
  self-dual lines with c = 1. The "SO(4) ladder" J_4 ≥ 4J_1 regime is a gapless SU(4)_1-type phase [read, 2602.17029 citing
  earlier work].
- Cyclic-exchange ladder [read, Läuchli–Schmid–Troyer cond-mat/0206153]: all phases gapped; no c given.
- Structural remark [own]: every c = 3 point above is SO(6)_1, six Majoranas. Deformations that preserve some subgroup
  (Sp(4) = Spin(5), SO(4) = Spin(4), U(1)s) can only *gap* Majoranas, splitting 6 → 5 + 1, 4 + 2, and so on. This is consistent
  with c = 3 being the top of the observed hierarchy, and it suggests that c > 3 needs a UV point *not* in the SU(4)_1 basin.

### 1.3 Electrons: spin-1/2 Hubbard and supersymmetric extensions (d = 4 per site)

- Hubbard, h = −t Σ_σ (c†_{iσ}c_{i+1,σ} + h.c.) + (U/2)(n_i↑n_i↓ + n_{i+1↑}n_{i+1↓}) − (μ/2)(n_i + n_{i+1}). With Jordan–Wigner ordering
  (i↑, i↓, i+1↑, …), hopping strings cross at most one mode of the same or the neighbouring site, so the spin chain is NN on
  C^4 [own]. It is Bethe-ansatz solvable. At generic filling the spin and charge Luttinger liquids give c = 1 + 1 = 2 with
  v_c ≠ v_s; at half filling with U > 0 the charge sector is gapped and c = 1 (Frahm–Korepin PRB 42, 10553 (1990); Essler et al.,
  *The One-Dimensional Hubbard Model*) [recalled]. U = 0 gives c = 2, which saturates the free-fermion NN bound c ≤ log₂ d = 2
  (lit.md §2(a)).
- SU(4) Hubbard at quarter filling has a 16-dimensional site (four flavors) [read, 2412.07900 setup], so it is **not** d = 4.
  The d = 4 object is its strong-coupling limit, the Sp(4)/SU(4) spin-3/2 chain of §1.1.
- EKS (gl(2|2) extended Hubbard) and BGLZ (gl(2|1), 4-dim site) are integrable NN d = 4 chains [read, cond-mat/9410026, abstract
  level]. I found no central charge. The Bethe ansatz for gl(2|2) has three nesting levels, so up to three gapless modes is
  conceivable at generic filling [own speculation]. Malvezzi–Martins 0910.2500 [read] report c = −1 for the q-deformed
  U_q[sl(2|2)^(2)] version (non-unitary), with quadratic dispersion at γ = 0. **Low-cost check: ED of EKS/BGLZ at generic filling.**

### 1.4 Z_4 clock, parafermions, Ashkin–Teller, two-qubit sites

- NN Z_N parafermion/clock chains for N = 4, 5, 6 give c = 1 for both signs; NNN terms are needed for c = 2 at N = 3
  [read, Li–Yang–Tu–Cheng 1407.3790].
- LS list the 4-state Potts and Ashkin–Teller chains with c = 1 [read, 2403.17242 table]. The quantum AT line has c = 1
  [read, Rossini–Vicari 2601.18922].
- Fateev–Zamolodchikov Z_4 is c = 1 (Z_4 parafermion = orbifold boson at a special radius); the chiral clock gives c ≤ 1 [recalled].
- Two-qubit site, decoupled: c = c_A + c_B ≤ 2 [own]. With Kugel–Khomskii coupling it reaches SU(4)_1 (c = 3) above.
- Free-fermion cap: the free-fermion NN bound c ≤ log₂ d (lit.md §2(a), [own]; scope: chains quadratic in JW Majoranas, see ../search_clock and adversary C1) caps every
  Jordan–Wigner-free d = 4 chain at **c = 2**.

### 1.5 Anyonic and constrained chains

- su(2)_k golden-type chains are three-site in the fusion-path basis. As tensor-product chains they need constraints
  [read, lit.md §2(e); Blakeney–Corcoran–de Leeuw 2605.28946].
- so(5)_2 anyon chain: c = 1 regions and c = 8/7 points; its MPS realization uses a 6-dim blocked site with penalties
  [read, Finch–Frahm–Lewerenz–Milsted–Osborne 1404.2439]. Finch–Flohr–Frahm 1710.09620 [read] map Z_n clock models
  (odd n only) to so(n)_2 anyons, which is not d = 4.
- Two coupled golden chains (2 qubits per site, d = 4): c ≈ 1.6, 1.77 and 1.35 (coset (SU(2)_3×SU(2)_3)/SU(2)_6)
  [read, Antunes–Rong 2507.14280]. The terms are three-site and the constraint is a penalty, so not strictly NN. Even so,
  c < 2.

### 1.6 SU(N) staggered/adjoint, chiral Haldane

- Roy–Quella-type chiral Haldane phases use the adjoint, d = N² − 1 = 15 for SU(4) [read, 1512.05229 title/abstract]. Not d = 4.
- SU(4) 4–4̄ staggered chains are TL loop weight 4, gapped, at the J_2 = 0 end of §1.1.

## 2. Upper bounds on c at fixed d

- Latorre–Sierra 2403.17242 [read] give heuristics only: (i) S ~ (c/3) log L ≤ L log d, which they call "too coarse";
  (ii) composition f(d_1) + f(d_2) ≤ f(d_1 d_2), satisfied by f = d − 1 and saturated asymptotically by log d;
  (iii) blocking, giving c ≤ d² − 1 for NNN; (iv) an RG/c-theorem analogy c_max,UV ≥ c_max,IR, not a proof;
  (v) the table, where only SU(N)_1 ULS saturates.
- Free fermions [own, lit.md §2(a)]: c ≤ M r / 2 for M Majoranas per site and range r. For NN with d = 2^{M/2}, c ≤ log₂ d
  (= 2 at d = 4). This is far *below* d − 1, so any c > 2 at d = 4 is necessarily interacting.
- Sugawara/LSM lower bounds (Yao–Hsieh–Oshikawa 1805.06885) give c ≥ d − 1 for SU(d)-fundamental chains, forcing SU(d)_1
  there [lit.md §3(b)]. This does not cap c.
- Entanglement/LR heuristic s(T) = πcT/(3v) ≤ log d gives c ≲ 3 v log d/(πT_*) and needs a crossover scale [lit.md §3(c),
  own]. No rigorous version found.
- Searches for any theorem bounding c by a function of d (entanglement, Lieb–Robinson, area law, MPS bond-dimension scaling)
  found nothing beyond the above. 2410.19051 [read] concerns embezzlement and does not relate c to d.
- **Claims of c > d − 1 at fixed d:** Kumar–Pujari–D'Emidio 2506.16424 (non-unitary loop model, non-integer N) [read in
  lit.md]; anyonic chains if d is read as the quantum dimension [lit.md §2(e), own]; this project's own d = 2 and d = 7
  candidates (README). Range > 1 trivially gives c = r(d − 1). For d = 4 strict NN unitary chains, **none**.

## 3. Is c > 3 known at d = 4? Does c rise with a parameter?

- **No known d = 4 NN realization of a unitary c > 3 CFT.** Specifically:
  - Sp(4)_2 ≅ SO(5)_2 (c = 4): none found. The natural Sp(4) TB-analogue would need the 5 or 10 at each site. On the 4, the
    integrable point reads c ≈ 3 numerically (adversary C6), not more.
  - SU(2)_k with k ≥ 4 at spin 3/2: not expected (k ≤ 2s); SU(2)_3 (9/5) is the maximum reported.
  - SU(4)_1 ⊗ Ising (3.5), SU(4)_1 ⊗ anything: none found.
  - Two copies of SU(2)_2: c = 3 (KK region V), not more.
- **c rising with a tunable parameter.** In the families surveyed, c changes only in steps between phases, with a maximum at the
  most symmetric point (SU(4)), e.g. c = 3 at the SU(4) point → 1 on the self-dual lines of the generalized ladder, → 2 at the
  integrable Sp(4) point, → 0 in the dimer phases. I found no d = 4 family in which c increases monotonically with a parameter
  beyond 3. Families where c grows with a parameter exist only with growing range (c = r(d − 1)) or growing d.

## 4. Recommended starting points for d = 4 numerics

Rationale: the literature max is 3, and all c = 3 points sit in the SU(4)_1 basin. To beat 3 one needs a point where *new*
sectors close that SO(6)_1 cannot describe, e.g. multicritical points where an SU(2)_3-type sector (9/5) and other gapless
sectors coexist, or where two different symmetric chains collide. Concrete, cheap starting points:

1. **The Sp(4) line h(φ) = −(cos φ P_0 + sin φ P_2)**, φ ∈ [0, 2π). It is a one-parameter scan. Resolve the c = 3 vs c = 2
   tension at tan φ = 3 (§1.1), and look for multicritical points at the gapless/ferro and gapless/nematic boundaries.
   P_0 and P_2 as polynomials in X are given in §6.
2. **Spin-3/2 BBB sphere h = cos θ cos φ X + cos θ sin φ X² + sin θ X³** around the *tetramer* phase that 2311.08099 flags as
   possibly critical, and around the TB point (−X + (8/27)X² + (16/27)X³). Look for points where SU(2)_3 meets the
   SU(4)-type c = 3 phase or the LL phase, i.e. a candidate multicritical point. A collision of an SU(2)_3 (9/5) sector with
   decoupled extra modes is the most direct literature-motivated route to c > 3.
3. **Kugel–Khomskii plus Sp(4)/SO(4)-breaking extensions**: h = (S·S + x)(T·T + y) + λ[(S·T)_i (S·T)_{i+1}-type or
   σ^a⊗τ^b mixed terms]. In two-qubit Pauli form per site (S = σ/2 on qubit 1, T = τ/2 on qubit 2):
   h = (¼ Σ_a σ^a_iσ^a_{i+1} + x)(¼ Σ_b τ^b_iτ^b_{i+1} + y). Explore near the II/IV/V tricritical point (orbital velocity → 0),
   where a non-CFT point might be the parent of new critical lines.
4. **Integrable d = 4 points not characterized in c**: EKS (gl(2|2)) and BGLZ (gl(2|1) 4-dim) extended Hubbard models at
   generic filling, by ED with momentum resolution. Three Bethe levels → possibly three gapless modes. If c = 3 with an
   *extra* weakly coupled sector, this is a lead.
5. **Hubbard-type d = 4 with interactions designed to keep both charge and spin gapless and add a third mode**, e.g. the
   Hubbard chain plus pair hopping or bond-charge terms (Hirsch/Simon–Aligia), staying NN. The baseline is c = 2.

Practical: use c from E_0 finite-size scaling and from S(ℓ) under periodic BC, both pinned to a velocity. Report
c_E and c_S separately, because velocity splitting (KK region V, Hubbard) biases naive fits.

## 5. Claims I am unsure of

- Martins' c = 2 for Sp(4) [read, conclusion only], versus the "gapless for J_0 ≤ J_2" statement of Hung–Wang–Wu [read]. The
  identification J_0 : J_2 = 1 : 3 is confirmed by my YBE check, but the sign (which of ±h is the critical one) is [own].
- c = 3 throughout KK region V: from Itoi–Qin–Affleck [read]. Later papers [recalled] debate parts of region V; I did not open them.
- EKS/BGLZ central charges: unknown, not found.
- 2602.17029's statement that the J_4 ≥ 4J_1 SO(4) ladder phase is SU(4)_1 comes via a WebFetch summary [read, summary level].
- Hubbard c values are textbook [recalled]. The Jordan–Wigner NN claim is [own].

## 6. Formulas and check script

Spin-3/2, X = S_i·S_{i+1} (eigenvalues −15/4, −11/4, −3/4, 9/4 for J = 0..3). Projectors as a X + b X² + c X³ + d·1 [own,
numerically verified by `spin32_checks.py` in this folder (numpy, <1 s)]:

| | a | b | c | d |
|---|---|---|---|---|
| P_0 | 0.322917 | −0.069444 | −0.055556 | 0.257813 |
| P_1 | −0.73125 | 0.225 | 0.1 | −0.632813 |
| P_2 | 0.239583 | −0.236111 | −0.055556 | 1.289063 |
| P_3 | 0.16875 | 0.080556 | 0.011111 | 0.085937 |

Check script outline: build spin-3/2 S^a, X = Σ_a S^a⊗S^a, P_J by Lagrange interpolation in X, swap P, K = J⊗J with
J_{m,−m} = (−1)^{3/2−m}. Verify P = P_3 + P_1 − P_2 − P_0 and K = 4P_0, then check Yang–Baxter for
R(u) = u(u+3) + (u+3)P − uK (residual 1e−14). Fit h = P + K/3 = −(2/3)P_0 − 2P_2 + 1 and the TB polynomial.

## References opened (arXiv)

2403.17242 (Latorre–Sierra); 2311.08099 (Chen–Hu–Pan–Wang); cond-mat/9910109 (Itoi–Qin–Affleck);
cond-mat/9903047 (Azaria–Gogolin–Lecheminant–Nersesyan); cond-mat/0606194 (Chen–Wang–Li–Zhang); cond-mat/0405275
(Lecheminant–Totsuka); cond-mat/0206153 (Läuchli–Schmid–Troyer); 2602.17029 (Fuji–Capponi–Devos–Lecheminant);
1103.1926 (Hung–Wang–Wu); cond-mat/0409247 (Wu); cond-mat/0012159 (Martins); 1812.03618 (sp(4) open chain, no c);
2002.08982 (Chepiga–Affleck–Mila); 1407.3790 (Li–Yang–Tu–Cheng); 2601.18922 (Rossini–Vicari); 2406.04120
(Siew–Chandrasekharan–Kaul); 2507.14280 (Antunes–Rong); 1404.2439, 1710.09620 (Finch et al.); 2605.28946
(Blakeney–Corcoran–de Leeuw); 0910.2500 (Malvezzi–Martins); cond-mat/9410026 (Bracken–Gould–Links–Zhang);
1107.0171 (Nonne et al.); 2412.07900 (Milner–Feiguin); 2410.19051 (not relevant); 2602.23187 (spin-1 zigzag, d = 3, c = 3
from SU(2)_2², not NN).
