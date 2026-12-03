# The Rényi-2 twist and the velocity-weighted bound: exact seam identities, a resolution-length inequality with constants, and why it does not close the bound

A heuristic relates the Rényi-2 replica twist to A = Σ_a c_a v_a ≤ π M log₂ d: the product of two ring ground states is a "sharp twist" of energy q_L ≤ 4M, a twist resolved at length ε_a in sector a costs about κ c_a v_a/(8ε_a), hence Σ_a c_a v_a/ε_a ≲ (32/κ)M and A ≲ M·ε_max. This folder makes each step exact or gives it honest definitions and constants, tests the result on free fermions and by exact diagonalization, and determines what the argument can and cannot prove.

Labels: **[proved]** follows from the lattice definitions alone. **[proved | IR]** follows by a short computation from the infrared assumption (IR) of §2. **[numerical]**, **[heuristic]** as usual. **[recalled]** marks a closed form taken from memory; each one is tested here against a direct computation.

## Claim

Setting for everything below. A translation-invariant nearest-neighbour chain with Hermitian bond h on C^d ⊗ C^d. Rings H_L = Σ_x h_{x,x+1} with ground energy E_L = L e_L and a ground state ψ_L that is a translation eigenstate, T ψ_L = e^{iP_L} ψ_L. ρ_r is its reduced density matrix on r consecutive sites, σ = ρ_1, S₂(r) = −ln Tr ρ_r². M is the gauge-optimized bond half-spread (half the difference between the largest and smallest eigenvalue of h, minimized over the redefinitions h → h + g⊗1 − 1⊗g that leave every ring Hamiltonian unchanged). D(L) = E_{2L} − 2E_L. No symmetry, reality or reflection assumption unless stated.

1. **Exact lattice layer [proved].** Two rings with the copies swapped across one bond are the ring of length 2L (C126). On the product state Ω = ψ_L ⊗ ψ_L:
   - the seam energy is q_L = 2[tr(h σ⊗σ) − e_L], twice the correlation energy of a bond, and D(L) ≤ q_L, 0 ≤ q_L ≤ 2M‖ρ₂ − σ⊗σ‖₁ ≤ 2M·min{2, √(2 I_L)}, with I_L the mutual information of neighbouring sites (eq. (4));
   - translating the seam by r sites is the same as swapping the copies on r sites, so the interval purities Tr ρ_r² are the Fourier transform of the momentum distribution of Ω on the doubled ring (eqs. (5), (6)); there is one lattice twist, and its space-time correlator is eq. (12);
   - the seam energy is shared equally by all momenta: each momentum component of Ω carries energy q_L/L above 2E_L whatever its weight (eq. (8)); this diagonalizes the variational problem in the space of translated seams (eq. (9)), whose minimum is C114's coherent bound at zero momentum;
   - the energy distribution of Ω in the doubled ring has mean q_L and second moment ⟨V²⟩ ≤ 16M², and the imaginary-time function Φ_L(τ) = −ln⟨Ω|e^{−τ(H_{2L}−2E_L)}|Ω⟩ is concave with D(L) ≤ Φ_L′(τ) ≤ Φ_L(τ)/τ ≤ q_L (eq. (11)).
2. **Infrared dictionary [proved | IR; numerical on XX to 1e-6].** Under (IR) the correlator (12) has the cylinder form (13) with one length, the Rényi-2 length ε̄₂ defined by Tr ρ_ℓ² → (ε̄₂/ℓ)^{c/4}. Consequences: the seam overlap p₀(L) = |⟨0_{2L}|Ω⟩|² = (2πε̄₂/L)^{c/4}; the parameter-free ratio p₀(L)/Tr ρ_r² → [2 sin(πr/L)]^{c/4}; the energy of the seam cooled for imaginary time τ is Σ_a (π c_a v_a/4L) coth(π v_a τ/L), which is c/(4τ) with no velocity in it for τ ≪ L/v and πA/(4L) for τ ≫ L/v; the first excited seam level of sector a sits at 2πv_a/L with weight c_a/4; on the infinite chain Φ_∞(τ) → (c/4) ln(v̄_g τ/ε̄₂) with v̄_g the c-weighted geometric mean velocity. The arithmetic mean that enters A appears only in finite-size energies.
3. **Main inequality.** Define the twist cutoff Λ_* as the largest Λ with ⟨Ω|e^{−τ(H_tw−2E)}|Ω⟩ ≤ (Λτ)^{−c/4} for all τ > 0 on the infinite chain. Then **[proved]**

       c Λ_* ≤ 4e q_∞ ≤ 16e M.

   Under (IR), Λ_* = v̄_g/ε_* with ε_* = ε̄₂ e^{4δ_t/c} ≥ ε̄₂ the time-like resolution length (δ_t ≥ 0 is the largest amount by which Φ_∞ falls below its asymptote), so **[proved | IR]**

       c v̄_g ≤ 4e q_∞ ε_* ≤ 16e M ε_*,     A ≤ 16e ρ ε_* M,     ρ = v̄_A/v̄_g ≥ 1,

   with v̄_A = A/c the arithmetic mean. The heuristic's shape factor is κ = 4q_∞ε̄₂/(c v̄_g) ≥ e^{−1−4δ_t/c}. On XX: ε̄₂ = 0.09933, δ_t = 0.1444, ε_* = 0.1770 sites, κ = 0.2529 ≥ 0.2065, and 4e q_∞ ε_* = 1.225 against A = 1.
4. **Where log d enters [proved].** Only through S₂(ℓ) ≤ ℓ ln d, as a lower bound on the spatial resolution length, ε_s ≥ ℓ d^{−4ℓ/c} for every ℓ (eq. (26)), about c/(4e ln d) at large c. It does not enter the upper bound on A.
5. **The argument does not close the bound.** Every exact inequality bounds the resolution lengths from below; A ≤ C M would need an upper bound on ρ ε_*, and there is none in terms of d.
   - The Rényi-2 length is too small **[proved | IR; numerical]**: for XX stacked with a gapped Ising chain (d = 4) A, c, v are fixed while ε̄₂ and κ tend to zero as the gap closes (κ = 0.052 at correlation length 50, 2.7e-7 at 10¹²). The heuristic's κ is not bounded below.
   - The resolution lengths are unbounded at d = 2, c = 1 **[proved | IR; numerical]**: for XX in a field, ε̄₂ = 0.0993/sin k_F and ε_* ≈ 0.13/sin k_F diverge at low density while A/M = 2 sin k_F tends to zero. So the hypothesis "ρ ε_* ≤ ℓ₀(d)" is false; the bound holds there because the sector is slow.
   - What survives is a necessary condition **[proved | IR]**: a chain with A > C M must have ρ ε_* > C/(16e) sites, that is, a fast sector whose twist crosses over to its conformal form only beyond that length.
   - The C125 spectral countermodel satisfies every twist inequality that can be evaluated in it **[proved]**, with a crossover length 91 times the minimum the necessary condition demands. Nothing here excludes it.
6. **Free fermions [proved].** For number-conserving quadratic chains the seam is a pair of copy fluxes: the 2L ring with boundary phase φ′ is two L rings with phases φ′/2 and φ′/2 + π. For spin chains (Jordan–Wigner) D(L) = E_L(φ₀+π/2) + E_L(φ₀−π/2) − 2E_L(φ₀); for XX, D(L) = 2|E_L|(1 − cos(π/2L)). The formula D = E_L(π) − E_L(0) holds for fermion rings with a fixed periodic boundary condition, where it gives πv/(2L), twice πA/(4L). In the doubled infrared theory a conserved current that mixes the copies exists only in free-fermion sectors **[proved | IR]**, so interacting chains have no such rotation in the infrared either.

## Status

Mixed. Items 1, 4, 6 and the lattice form of 3: proved. Item 2 and the infrared form of 3: proved from (IR), and verified numerically on free fermions and on small interacting rings. Item 5: the route is refuted as a proof of A ≤ C(d) M, since its hypothesis is false at d = 2; what remains is the conditional theorem of §4 read as a necessary condition on counterexamples. A proof that fast sectors (v of order M) cannot have long twist crossovers would upgrade it to the bound; none is known, and none can come from the identities of §1 alone.

## How it was established and checked

- Author(s): Claude Fable 5.2 (one agent session, 2026-12-03), starting from a heuristic by J. Kudler-Flam and the coordinating agent.
- AI assistance: all derivations, scripts and text.
- Checked by: the author's own numerics only (§6). The exact identities were checked by exact diagonalization on ten bonds including complex and non-reflection-symmetric ones; the infrared formulas against exact free-fermion results up to L = 2048. A second agent (Claude Opus 5.5, the coordinator) checked the proof of the Lemma (22), reproduced the seam identity and the formula for q_L with separate code (`audit/seam_check.py`: random complex d = 2 bond, L = 4, spectra equal to 3e-14), and reran `ed_identities.py`, `free_flux.py` and `dilute_xx.py` with output identical to the stored logs. No human has read the argument. Not checked independently: the recalled closed forms (the Jin–Korepin constant and its filling dependence, and the Ising product formula), each of which is tested against a direct computation here.

## Argument or method

### 1. Exact lattice layer

**E1. The twisted sector is the doubled ring** (the two-copy case of C126, §9.89; restated for notation). Write (x, α) for site x of copy α = 1, 2. Cutting the bond (L, 1) in both copies and reconnecting crosswise gives

    H_tw = H_L ⊗ 1 + 1 ⊗ H_L + V,
    V = h_{(L,1),(1,2)} + h_{(L,2),(1,1)} − h_{(L,1),(1,1)} − h_{(L,2),(1,2)}.          (1)

Relabelling (x, α) → x + (α − 1)L turns H_tw into H_{2L}. The copy swap is T^L, with T the one-site translation of the doubled ring, and H_tw commutes with T. So the twisted-sector spectrum is the spectrum of H_{2L}; its swap-even part is the set of momenta k with e^{ikL} = 1, and D(L) is the twisted ground energy measured from 2E_L. V is unchanged by h → h + g⊗1 − 1⊗g, so ‖V‖ ≤ 4M.

Signs. For spin chains there are none. For a fermion chain with the same periodic boundary condition at both lengths the statement holds as written. For fermions obtained from a spin chain by Jordan–Wigner the boundary sign of a ring with N particles is (−1)^{N+1}; the doubled ring has 2N particles and is always antiperiodic, whatever the two rings were. This is the signed copy cycle of C126 and it changes the free-fermion formula by a factor of two (§5).

**E2. Seam energy.** Since (H_L⊗1 + 1⊗H_L − 2E_L)Ω = 0,

    (H_{2L} − 2E_L) Ω = V Ω,                                                        (2)

    q_L := ⟨Ω|V|Ω⟩ = 2 [tr(h σ⊗σ) − e_L].                                          (3)

The crossed bonds join sites of different copies, whose joint state is σ⊗σ. So q_L is twice the energy a bond gains from the correlations between its two sites. Bounds:

    D(L) ≤ q_L,     0 ≤ q_L ≤ 2M ‖ρ₂ − σ⊗σ‖₁ ≤ 2M · min{2, √(2 I_L)},     ⟨Ω|V²|Ω⟩ ≤ 16M².      (4)

Proofs. D ≤ q_L is the variational principle on the doubled ring. q_L ≥ 0 because the product state σ^{⊗L} on the L ring has energy L tr(hσ⊗σ) ≥ E_L. For the upper bound, ρ₂ − σ⊗σ is traceless with both one-site marginals zero, so tr[h(σ⊗σ − ρ₂)] is the same in every gauge; in the optimal gauge the bond minus its midpoint has norm M. The last step is Pinsker's inequality, with I_L = 2S(σ) − S(ρ₂) in nats. This sharpens C114's q_L ≤ 4M (§9.79): for d = 2 the mutual information is at most 2 ln 2, so q_L ≤ 3.33M. D(L) itself can be negative on short or frustrated rings (three examples in §6).

**E3. Moving the seam is swapping an interval.** Let S_r be the swap of the two copies on r consecutive sites next to the seam. Then T^r Ω = e^{2iP_L r} S_r Ω, and

    ⟨Ω|T^r|Ω⟩ = e^{2iP_L r} Tr ρ_r²,     0 ≤ r ≤ L.                                 (5)

For P_L = 0 this is C114's Gram identity (its eq. (21)). Read on the doubled ring it says more: the one-bond seam of H_tw and the interval swap that measures a purity are one object seen along time and along space. With Π_k the projector on momentum k of the doubled ring,

    w_k := ‖Π_k Ω‖² = (1/L) Σ_{r=0}^{L−1} Tr ρ_r² e^{−i(k−2P_L) r} ≥ 0,     e^{ikL} = 1,     Σ_k w_k = 1.      (6)

So Ω has weight only on swap-even momenta, and the purities Tr ρ_r² of a translation-invariant ring state form a positive-definite sequence: their Fourier transform is the momentum distribution of the seam state.

**E4. Equipartition of the seam energy.** Let W be the seam term at a bond (crossed minus straight), so that V = W at the bond (L, 1). For 1 ≤ r ≤ L − 1 the interval swap S_r exchanges crossed and straight at that bond: S_r W S_r = −W. Both are Hermitian, hence ⟨Ω|W S_r|Ω⟩ is imaginary. With (2) and E3,

    K(r) := ⟨Ω|(H_{2L} − 2E_L) T^r|Ω⟩,     Re[e^{−2iP_L r} K(r)] = q_L δ_{r,0},     0 ≤ r < L.            (7)

(For P_L = 0 this is eq. (23) of C114's proof; the anticommutation gives it in one line.) Fourier transforming, the energy carried by the momentum-k part of Ω, m₁(k) := ⟨Ω|Π_k (H_{2L} − 2E_L)|Ω⟩, obeys

    m₁(2P_L + p) + m₁(2P_L − p) = 2 q_L / L     for every p,
    m₁(k) = q_L / L     for all k if h is real or reflection-symmetric, and always at p = 0, π.          (8)

Every momentum component of the sharp seam carries the same energy, however small its weight.

**E5. The band of translated seams.** The L states T^r Ω span a space with at most one state per swap-even momentum, Π_k Ω. Restricted to that space the Hamiltonian is therefore diagonal in k, and for real or reflection-symmetric bonds with P_L = 0

    E_{2L}^{min}(k) − 2E_L ≤ m₁(k)/w_k = q_L / Σ_{r=0}^{L−1} Tr ρ_r² cos(kr).                           (9)

Here E^{min}_{2L}(k) is the lowest level of the doubled ring at momentum k. This is the twist analogue of the single-mode (Bijl–Feynman) bound, with the purity structure factor in the denominator. At k = 0 it is C114's coherent reconnection inequality D ≤ q_L/S_L, which C114 also showed to be the minimum over the span for real bonds (its eq. (24)). The momentum reading gives the whole band: no superposition of translated sharp seams has energy below min_k m₁(k)/w_k **[proved]**, and since Σ_k w_k = 1, an energy of order 1/L would need a single momentum to hold a finite fraction of the weight, which a state with growing entanglement does not have.

**E6. Energy distribution of the seam.** Let p_n = |⟨n|Ω⟩|² over the eigenstates of H_{2L}, with ω_n = E_n(2L) − 2E_L ≥ D(L), and

    F_L(τ) := ⟨Ω|e^{−τ(H_{2L} − 2E_L)}|Ω⟩ = Σ_n p_n e^{−τ ω_n},     Φ_L := −ln F_L,
    Σ p_n = 1,     Σ p_n ω_n = q_L,     Σ p_n ω_n² = ⟨Ω|V²|Ω⟩ ≤ 16M².                                  (10)

Φ_L is concave with Φ_L(0) = 0 and Φ_L′(0) = q_L, so

    D(L) ≤ Φ_L′(τ) ≤ Φ_L(τ)/τ ≤ q_L,     Φ_L(τ) ≤ D(L) τ + ln(1/p₀),     p₀ ≤ w_{k₀}.                 (11)

Φ_L′(τ) is the energy above 2E_L of the normalized state e^{−τH_{2L}/2}Ω, the seam cooled for imaginary time τ/2. p₀ is the weight on the doubled-ring ground state, of momentum k₀; for k₀ = P_L = 0, p₀ ≤ S_L/L with S_L = Σ_r Tr ρ_r².

**E7. The lattice twist correlator.** Combine E3 and E6:

    F_L(τ, r) := e^{−2iP_L r} ⟨Ω|e^{−τ(H_{2L} − 2E_L)} T^r|Ω⟩ = ⟨Ω|e^{−τ(H_tw − 2E_L)} S_r|Ω⟩.           (12)

F_L(0, r) = Tr ρ_r², F_L(τ, 0) = F_L(τ), and |F_L(τ, r)| ≤ F_L(τ, 0) by the Cauchy–Schwarz inequality. In the two-copy picture this is the correlator of two branch points at Euclidean separation (r, τ): the cut runs along time at the seam bond for a time τ (evolution with H_tw) and then along space over r sites (the swap S_r). Its Fourier transform in r is the energy distribution of Π_kΩ and is positive.

### 2. Infrared dictionary

**(IR)** The chain is critical with a unique ring ground state. At long distances it is described by decoupled conformal sectors a with central charges c_a and velocities v_a, c = Σ c_a. The lattice correlator (12) at separations large compared with the lattice spacing is the correlator of the product of the sector twist fields, each of dimension c_a/8 (the lowest operator of the swap-twisted sector), with one overall normalization and corrections that vanish at large separation.

Because of E3 and E7 there is one lattice operator, so the same normalization governs purities, seam overlaps and seam energies. On a ring **[proved | IR]**

    F_L(τ, r) ≃ Π_a [ (π ε_a/L)² / ( sin²(πr/L) + sinh²(π v_a τ/L) ) ]^{c_a/8}.                        (13)

Only the combination ε̄₂ := Π_a ε_a^{c_a/c} is defined by the chain; the individual ε_a are defined for literal stacks, where everything factorizes. Special cases, all **[proved | IR]**:

    Tr ρ_ℓ² ≃ (ε̄₂/ℓ)^{c/4}     (infinite chain; this defines the Rényi-2 length ε̄₂),                  (14)

    p₀(L) ≃ (2π ε̄₂/L)^{c/4},                                                                           (15)

    p₀(L) / Tr ρ_r²(ring L) → [2 sin(πr/L)]^{c/4}     (no free parameter; 2^{c/4} at r = L/2),          (16)

    Φ_L(τ) ≃ Σ_a (c_a/4) ln[ (L/(π ε_a)) sinh(π v_a τ/L) ],                                            (17)

    Φ_L′(τ) ≃ Σ_a (π c_a v_a/(4L)) coth(π v_a τ/L)  →  c/(4τ) for τ ≪ L/v_max,   πA/(4L) for τ ≫ L/v_min,   (18)

    F_L(τ, r) ≃ p₀ e^{−D(L)τ} Π_a |1 − e^{−2π(v_a τ − i r)/L}|^{−c_a/4}.                               (19)

Equation (19) says the seam populates the tower of the twist field: levels D + (2π/L) Σ_a v_a (n_a + n̄_a) at momenta (2π/L) Σ_a (n_a − n̄_a), with weights Π_a binom(n_a + c_a/8 − 1, n_a) binom(n̄_a + c_a/8 − 1, n̄_a) relative to p₀. The first level of sector a has total weight c_a/4 at energy 2πv_a/L, so the seam state resolves the pairs (c_a, v_a) one by one. On the infinite chain

    Φ_∞(τ) ≃ (c/4) ln(Λ̄ τ),     Λ̄ := v̄_g/ε̄₂,     v̄_g := Π_a v_a^{c_a/c},
    weight of the seam below energy ω:   N(ω) ≃ (ω/Λ̄)^{c/4} / Γ(1 + c/4).                              (20)

What is exact in the CFT and what the lattice must supply. Exact: the exponents, the functional forms (13) and (17) to (19), the ratio (16), the level weights, and the equality of the space-like and time-like normalizations. Lattice input: the single length ε̄₂, the seam energy q_∞, and the size of the corrections (the deficits of §3). Three different averages of the velocities occur: none in the purities (14), the geometric mean in (20), and the arithmetic mean, which is A/c, only in the finite-size energies (18) at τ ≫ L/v. This is the precise form of the observation that ground-state entanglement cannot see velocities: the short-time cost c/(4τ) of a cooled twist cannot either.

Relation to the heuristic's regulator. A twist smeared by Euclidean evolution over ε_h/v has F(τ) = (1 + vτ/2ε_h)^{−c/4}. Its Rényi-2 length is ε̄₂ = 2ε_h and its seam energy is c v/(8ε_h) = c v/(4ε̄₂). The lattice seam is not of this form: its energy is lower by the factor κ of eq. (24), 0.253 for XX.

### 3. Lengths and the main inequality

Work on the infinite chain (limits of F_L, Φ_L, q_L at fixed τ; they are assumed to exist).

**Twist cutoff [lattice definition].**

    Λ_* := inf_{τ>0} e^{4Φ_∞(τ)/c} / τ,     so that F_∞(τ) ≤ (Λ_* τ)^{−c/4} for all τ, with the largest such constant.      (21)

**Lemma [proved].** For any chain and any number c > 0,

    c Λ_* ≤ 4e q_∞ ≤ 16e M.                                                                              (22)

Proof. By (11), Φ_∞(τ) ≤ q_∞ τ, so Λ_* ≤ inf_τ e^{4q_∞τ/c}/τ = 4e q_∞/c. Then q_∞ ≤ 4M by (4).

The constant 4e is optimal for a statement that uses only the mean of the seam's energy distribution (a seam with all its weight at one energy saturates it). A pure power-law distribution, F = (1 + Λτ)^{−c/4}, has cΛ_* = 4q.

**Resolution lengths [proved | IR].** Under (IR), e^{4Φ_∞/c}/τ → Λ̄ at large τ, so Λ_* ≤ Λ̄. Define

    δ_t := sup_τ [ (c/4) ln(Λ̄τ) − Φ_∞(τ) ] ≥ 0,     ε_* := v̄_g/Λ_* = ε̄₂ e^{4δ_t/c} ≥ ε̄₂.                (23)

ε_* is the time-like resolution length: the smallest ε for which the cooled seam obeys F_∞(τ) ≤ (ε/(v̄_g τ))^{c/4} at every τ. Equivalently, by Chebyshev's inequality, it controls the low-energy weight of the seam at every scale, N(ω) ≤ (4e ω ε_*/(c v̄_g))^{c/4}. δ_t ≥ 0 by definition, since the difference vanishes at large τ; it is strictly positive whenever κ < 1/e, as on XX. With (22),

    c v̄_g ≤ 4e q_∞ ε_* ≤ 16e M ε_*,     κ := 4 q_∞ ε̄₂/(c v̄_g) ≥ e^{−1−4δ_t/c}.                         (24)

This is the precise form of "Σ_a c_a v_a/ε_a ≲ (32/κ)M". For literal stacks, where each sector has its own q_a, ε_a, κ_a,

    4 q_∞ = Σ_a κ_a c_a v_a/ε_a,     A = 4 q_∞ Σ_a (q_a/q_∞)(ε_a/κ_a) ≤ 4e q_∞ Σ_a (q_a/q_∞) ε_{*a}.     (25)

So A/(4e q_∞) is at most the average of the time-like resolution lengths of the sectors, weighted by their share of the seam energy **[proved | IR, stacks]**. For a general chain the sectors cannot be separated and only the geometric mean is available, which costs the factor ρ of §4. The second consequence drawn in the heuristic, that unbounded c at fixed M forces a small energy window, is the Lemma: Λ_* ≤ 16eM/c **[proved]**.

**The spatial side and log d [proved].** Define the spatial resolution length ε_s := sup_ℓ ℓ e^{−4S₂(ℓ)/c} = ε̄₂ e^{4δ_s/c}, with δ_s the largest amount by which S₂(ℓ) falls below (c/4) ln(ℓ/ε̄₂). Since S₂(ℓ) ≤ ℓ ln d,

    ε_s ≥ ℓ d^{−4ℓ/c} for every integer ℓ ≥ 1;     ε_s ≥ c/(8√e ln d) when c ≥ 4 ln d;     c ≤ 4ℓ ln d / ln(ℓ/ε_s) for ℓ > ε_s.     (26)

This is the only place the local dimension enters, and it bounds a resolution length from below. (For XX, ε_s = 0.1188 and ℓ = 1 gives c ≤ 1.30.) Together with (24), both resolution lengths are bounded from below, ε_s by c/ln d and ε_* by c v̄_g/q_∞, and nothing in §1 bounds either from above.

**Where the seam energy sits [proved; proved | IR].** Let Y_L(τ) := Σ_{r=0}^{L−1} F_L(τ, r), which is L times the return amplitude of the zero-momentum part of Ω (P_L = 0). By (8), −Y_L′(0) = q_L exactly, and −Y_L′(τ) decreases with τ. In the scaling regime with one velocity, from (13),

    −Y_∞′(τ) ≃ 2√π v [Γ(c/8 + 1/2)/Γ(c/8)] (ε̄₂/(vτ))^{c/4}.                                           (27)

The energy of the zero-momentum component is therefore spread over energy scales as ω^{c/4−1} dω, which is dominated by the largest energies. For c < 4 its norm is the opposite: a fraction p₀/w₀ → 2^{c/4} / [(1/π)∫₀^π du (sin u)^{−c/4}] (0.969 for c = 1) is the twisted ground state itself. This is why coherent superposition fails (C114's obstruction on XX): the zero-momentum seam is 97% ground state, and the remaining 3% carries the whole energy q_L/L at lattice-scale energies. With (14), S_L ≃ L (πε̄₂/L)^{c/4} (1/π)∫₀^π du (sin u)^{−c/4}, so the coherent cost is L^{3/4} q_L/S_L → 0.6940 for XX, the number C114 found numerically (about 0.695).

### 4. The conditional theorem and the status of its hypothesis

**Theorem T [proved | IR].** With v̄_A := A/c and ρ := v̄_A/v̄_g ≥ 1 the ratio of the c-weighted arithmetic and geometric mean velocities,

    A = Σ_a c_a v_a ≤ 4e ρ q_∞ ε_* ≤ 16e ρ ε_* M.                                                       (28)

**Hypothesis H(ℓ₀).** ρ ε_* ≤ ℓ₀; in words: v̄_A ≤ ρ v̄_g, and the one-bond seam cooled for any imaginary time τ has lost norm at least as fast as a conformal twist of width ℓ₀/ρ, F_∞(τ) ≤ (ℓ₀/(ρ v̄_g τ))^{c/4} for all τ > 0. Then A ≤ 16e ℓ₀ M. The conjectured constant would need ℓ₀ ≤ (π/16e) log₂ d = 0.072 log₂ d sites.

How tight. On XX, ρ = 1 and 4e q_∞ ε_* = 1.225 against A = 1, so the first inequality loses 22%; the second gives A ≤ 7.70M against the true 2M, because q_∞ = 0.32 × 4M. XX already has ε_* = 0.177 > 0.072, so this route cannot give the conjectured constant even where H holds. At large c the theorem is lossy by construction: ε_* ≥ ε̄₂, and (26) makes the right side of (28) grow like cM/ln d (for the SU(N) swap chain, c = N − 1 and A → 2π).

Status of H.

(a) **Not derivable from the exact layer.** E1 to E7 and (IR) give only lower bounds on ε_* ((24), and (26) through ε̄₂). An upper bound on ε_* is an upper bound on F_∞(τ), that is, a lower bound on twisted-sector energies in the seam state; variational arguments go the other way. A positive energy distribution with mean ≤ 4M and the tail (20) exists for every value of A, for instance the power law F = (1 + Λτ)^{−c/4} with ε̄₂ = ε_* = c v̄_g/(4q): its resolution length simply grows like A/M.

(b) **The Rényi-2 length is the wrong length [proved | IR; numerical].** Stack XX (J = 1) with the Ising chain −Σ(ZZ + gX), g > 1, at d = 4. Every seam quantity of a stack factorizes. The infrared theory is the XX sector alone for every g > 1, so A = c = v = 1, while the gapped factor multiplies all long-distance purities by its saturated value P_∞(g):

    ε̄₂(stack) = ε̄₂(XX) · P_∞(g)⁴,     q_∞(stack) = q_XX + 2⟨ZZ⟩,     κ(stack) = 4 q_∞ ε̄₂.            (29)

P_∞ → 0 like ξ^{−1/8} as the Ising gap closes, so ε̄₂ and κ tend to zero at fixed A and d = 4, with M ≤ 1/2 + √(1 + g²), and δ_t ≥ (c/4)[ln(1/κ) − 1] → ∞. Numbers in §6: κ = 0.345 at ξ = 0.9, 0.052 at ξ = 50, 2.7e-7 at ξ = 10¹². Hence "A ≲ M ε with ε the Rényi-2 regulator and κ of order one" is false as a statement about the ground-state entanglement length. The time-like length does not collapse here: c v/(4e q_∞) ≤ ε_*(stack) ≤ ε_*(XX), that is, between 0.048 and 0.177 sites for every g > 1. This is lesson 2 of `specs/_Cd_target.md` (near-critical massive modes) in the twist language. In the gapped factor the saturated purity equals the saturated seam overlap to eight digits, so the one-normalization statement of §2 holds for massive sectors as well.

(c) **H is false as a d-only statement, already at d = 2 and c = 1 [proved | IR; numerical].** Take XX in a field along z, with Fermi momentum k_F. The field commutes with the Hamiltonian and drops out of every seam quantity. Then v = J sin k_F, q_∞ = (2J/π) sin k_F, M = J/2, and by the Jin–Korepin formula at general filling [recalled; reproduced to six digits in §6]

    ε̄₂(k_F) = ε̄₂(π/2)/sin k_F = 0.0993/sin k_F,     Λ̄ = J sin² k_F/0.0993,     κ = 0.2529/sin k_F.          (30)

The Rényi-2 length is the interparticle spacing up to a constant and the conformal window is the Fermi energy. ε_* ≥ ε̄₂ diverges at low density (measured: ε_* = 0.177, 0.205, 0.348, 0.673 at k_F = π/2, π/4, π/8, π/16, tending to about 0.13/sin k_F), while A/M = 2 sin k_F → 0. Theorem T holds but is empty there: c v → 0 while 4e q_∞ ε_* stays near 0.9 J. With (b): A/(M ε̄₂) is unbounded above in the spectator family and tends to zero in the dilute one, so the ground-state length ε̄₂ controls A in neither direction, and ε_* only from above.

(d) **Unbounded c at fixed d [proved inequality; heuristic for the cells].** ε_* ≥ ε̄₂ = ε_s e^{−4δ_s/c} ≥ [c/(8√e ln d)] e^{−4δ_s/c}. If the spatial deficit per unit central charge stays bounded along a family with c → ∞ at fixed d, then ε_* grows linearly in c. The cell constructions are such families (c = n at d = 9); their δ_s has not been computed. As in (c), the conclusion A ≤ C M holds for them because they are slow, by the velocity budget of §9.210 and §9.211 (at d = 9, n = 9 the velocities lie within a factor 76 and A_free = 3.92e-22 b E_u). They satisfy every inequality here with enormous room, (22) because Λ_* ≤ v̄_g/ε̄₂ is tiny, and (28) is empty for them.

(e) **Unequal velocities.** ρ is not bounded at fixed d: XX(J = 1) ⊗ XX(J₂) at d = 4 has ρ = (1 + J₂)/(2√J₂). For literal stacks (25) avoids ρ; for a general chain the sector lengths are not defined.

(f) **The C125 countermodel [proved].** The spectral countermodel of §9.88 (`codex/work_C125/PROOF.md` §5) specifies ring partition functions only: E(L), hence D(L) = M/2 for L ≤ ℓ/2 and πnv/(4L) for L ≥ ℓ, with crossover ℓ = 2πA/(3M). It has no bond, no reduced density matrices and no seam state, so q, the purities, F and ε_* are not defined in it. The twist inequalities that can be evaluated are satisfied: D(L) ≤ q_L ≤ 4M requires only D ≤ 4M, and the thermal form |2 ln Z_L − ln Z_{2L}| ≤ 4βM of ‖V‖ ≤ 4M is verified in C125's own eq. (18). The main inequality (24) only requires a resolution length of at least A/(16eM), and the countermodel's crossover length is 2πA/(3M), larger by 32πe/3 = 91. So a completion of the countermodel with ε_* of the order of its crossover length would satisfy everything in §1 to §3, and would meet the necessary condition (31) with that factor to spare. The only statement it contradicts is H, which is false anyway. The twist argument therefore cannot prove the bound.

**What Theorem T does give [proved | IR].** Read backwards, (28) is a necessary condition on any counterexample: a chain with A > C M has

    ρ ε_* > C/(16e) sites,                                                                               (31)

so its one-bond seam, cooled for some imaginary time τ, keeps more norm than a conformal twist of width C/(16e ρ) would, F_∞(τ) > (C/(16e ρ v̄_g τ))^{c/4}. Equivalently the seam has more weight at some low energy ω than the conformal law allows for that width. The four cases above sort as follows: the dilute chain and the cells are slow with a long crossover, the spectator stack is fast with a short one, and the C125 scenario is fast with a long one. Only the last violates the bound, and it is not a chain.

Summary. H is the statement that the twisted sector has no long crossover: the cooled one-bond seam must look like a conformal twist of bounded width at every time scale. It is sufficient for A ≤ C M and false in general. The open question it leaves is whether a fast sector (v of order M) can have a long twist crossover. That is lesson 3 of `specs/_Cd_target.md` and the obstruction met in C99/C100 (§9.69), C106 (§9.77), the reconnection lemma (§9.86) and C125 (§9.88), now with a sharp, measurable definition (ε_*, or the low-energy weight N(ω) of the seam).

### 5. Free fermions, and what an interacting chain lacks

**Flux form of the seam [proved].** Take a number-conserving quadratic fermion chain and a ring of n cells with boundary condition c_{n+1} = e^{iφ} c_1, with single-particle momenta (2πm + φ)/n. For the doubled ring with phase φ′, even m gives the L ring with phase φ′/2 and odd m the L ring with phase φ′/2 + π:

    spec h_{2L}(φ′) = spec h_L(φ′/2) ∪ spec h_L(φ′/2 + π).                                              (32)

In the two-copy picture: the hopping commutes with any U(2) rotation of the copy index, the seam replaces the boundary phases of the two copies by a 2×2 cycle with eigenvalues ±e^{iφ′/2}, and in its eigenbasis the twisted system is two decoupled rings. The swap is e^{iπ(1−τ_x)/2}, connected to the identity inside U(2).

For a spin chain the rings sit at φ₀ = π(N + 1) and the doubled ring at φ′ = π, so the two copies see fluxes φ₀ ± π/2:

    D(L) = E_L(φ₀ + π/2) + E_L(φ₀ − π/2) − 2E_L(φ₀),     XX:  D(L) = 2|E_L| (1 − cos(π/2L)),           (33)

when the 2N particles split evenly between the two rings, as they do for XX.

To leading order D(L) = (π²/4L)·𝒟 with 𝒟 = L ∂²E_L/∂φ² the flux stiffness, so A = π𝒟 = ½ Σ_F |v_F|. For a fermion ring with the same periodic boundary condition at both lengths φ′ = 0, the fluxes are 0 and π and D = E_L(π) − E_L(0) → πv/(2L) on closed shells, twice πA/(4L): the doubled periodic ring with an even number of particles is not in its lowest flux sector. The conjecture's D(L) is the spin-chain quantity, eq. (33).

**Spreading the flux [proved; C126, C129].** Because the rotation is generated by a sum of local charges, the angle can be spread over all L bonds. For nearest-neighbour hopping the uniformly twisted ground state gives D(L) ≤ 2|T_L|(1 − cos(π/2L)) ≤ (π²/4L)|t|, with T_L = L t < 0 the hopping energy of the ring. For XX this is an equality, eq. (33). This is C126's copy-rotation bound D(L) ≤ π²M/(4L), A ≤ πM, and the Drude form of §9.71. The sharp A ≤ 2M of §9.71 uses the band structure and is stronger; nothing here improves it.

**What an interacting chain lacks.**

(i) No copy rotation in the infrared **[proved | IR]**. A continuous family of symmetries of the doubled infrared theory that reaches the swap needs a conserved current that mixes the copies. Currents of the form J⊗1 ± 1⊗J do not mix them. A mixing current is a product φ₁⊗φ₂ of holomorphic fields with weights adding to one, so both have weight ½, and a field of weight (½, 0) is a free fermion that decouples. Hence the swap lies in a continuous rotation only for free-fermion sectors, and there only with the Jordan–Wigner sign bookkeeping above. C126 found the same in the ultraviolet (the Heisenberg stabilizer is disconnected and fractional swaps cost at least 1/3). A check: the flux stiffness of a Luttinger liquid is vK/π, so a pair of fluxes ±π/2 costs πvK/(4L), while the swap twist costs πv/(4L) for every K.

(ii) Spatial smearing by superposition is exhausted **[proved]**. By E5 the best superposition of translated seams has energy min_k m₁(k)/w_k, and by (27) the energy of each momentum component sits at lattice-scale energies.

(iii) Cooling is always available but converts the problem into itself **[proved; proved | IR]**. The cooled seam is the dynamically smeared twist. Its energy Φ_L′(τ) falls from q_L to D(L), with Φ_L′(τ) − D(L) ≤ ln(1/p₀)/τ, and by (18) it is c/(4τ), with no velocity in it, until τ reaches L/v. As a trial state it gives D(L) ≤ Φ_L(τ)/τ, which needs an upper bound on Φ_L at times beyond (L/v) ln L, and the only one the lattice supplies is Φ_L ≤ q_L τ. Theorem T uses cooling in the other direction: it compares that lattice bound with a lower bound on Φ_∞ at the short time τ = c/(4q_∞) and reads the velocity off the coefficient of the logarithm. The lower bound on Φ_∞ is H.

So an interacting chain needs neither an approximate symmetry, which does not exist, nor a better trial state built from sharp seams. It needs a reason why a fast sector cannot have a long twist crossover, in the sense of (31).

### 6. Numerical checks

All **[numerical]**; scripts and logs are in this folder.

**Exact identities, `ed_identities.py`.** Dense or sparse exact diagonalization of H_L and H_{2L}: XX, XXZ at Δ = ±0.5, Heisenberg (L = 4, 6); XXZ with a DM term (complex bond; L = 4, 6); a random complex bond at d = 2 (L = 5) and a random real one (L = 6); SU(3) swap and a random complex bond at d = 3 (L = 3; the latter has P_L = −2π/3); the stack XXZ(Δ = 0.5, J = 1) ⊗ XX(J = 0.4) at d = 4 (L = 3, 4). Every identity holds to 1e-13 or better: E1 (operator equality, 7e-15), E2 (3e-14), the gauge invariance of V, the two upper bounds of (4), E3 including the phase (2e-15), E4 (3e-14 on Re K; the pair sums of (8) on the two complex non-reflection-symmetric bonds, where single momenta deviate by up to 14%), the second moment (4e-14), and the inequalities of E5 to E7. Values:

| bond | L | q_L/4M | ‖ρ₂ − σ⊗σ‖₁ | L·D/M | p₀ | S_L/L | ⟨V²⟩/16M² |
|---|---|---|---|---|---|---|---|
| XX | 6 | 0.333 | 0.889 | 1.636 | 0.5659 | 0.5815 | 0.236 |
| XXZ Δ = 0.5 | 6 | 0.395 | 0.923 | 2.146 | 0.5754 | 0.5864 | 0.322 |
| XXZ Δ = −0.5 | 6 | 0.284 | 0.823 | 1.042 | 0.5412 | 0.5706 | 0.189 |
| Heisenberg | 6 | 0.467 | 0.934 | 2.618 | 0.5783 | 0.5878 | 0.450 |
| SU(3) swap | 3 | 0.667 | 1.333 | 4.183 | 0.5397 | 0.5556 | 0.583 |
| stack, d = 4 | 4 | 0.402 | 1.134 | 2.122 | | | 0.256 |

For the stack, q and D equal the sums over the two factors to 1e-8. D(L) < 0 occurs for the random complex bonds and the odd-length stack.

**The dictionary on XX, `xx_twist.py`** (exact free fermions; v = 1, M = 1/2, q_∞ = 2/π).

- Rényi-2 length: the Jin–Korepin constant [recalled] gives ε̄₂ = 0.0993265830; the direct purities at ℓ = 1024, 1025 give 0.09932660.
- Seam overlap (15) and ratio (16):

  | L | 4L·D/π | p₀ | p₀/(2πε̄₂/L)^{1/4} | p₀/Tr ρ²_{L/2} (→ 2^{1/4} = 1.189207) |
  |---|---|---|---|---|
  | 8 | 1.022880 | 0.527453 | 0.998034 | 1.142508 |
  | 64 | 1.000351 | 0.314234 | 0.999969 | 1.182635 |
  | 512 | 1.000005 | 0.186850 | 1.000000 | 1.188375 |
  | 2048 | 1.0000003 | 0.132123 | 1.000000 | 1.188999 |

  The overlap follows (15) with the length taken from the purities and no fit. The ratio converges as 1/L.
- Identities at L = 64: (5) to 2e-14, q_L = 2/(L sin(π/L)), (7) to 4e-15.
- Time-like correlator: Φ_L(τ)/τ ≤ q throughout; Φ − (1/4) ln(τ/ε̄₂) → −0.114/τ at large τ (L = 2048); δ_t = 0.14439 at τ = 0.638; δ_s = 0.04481. Hence Λ̄ = 10.068, ε_* = 0.1770, ε_s = 0.1188, κ = 0.252933 ≥ e^{−1−4δ_t} = 0.206474. The leading form alone cannot hold down to τ = e/Λ̄, where it would give Φ/τ = 0.926 > q.
- Finite-size form (17) at L = 256: agreement to 1e-4 for τ ≥ 128, through the crossover to D(L)τ.
- Space-time form (13) at L = 512: ratios between 0.988 and 1.037 at τ = 4 and between 0.994 and 1.008 at τ = 16, with the (−1)^r alternation of the known Rényi-2 oscillation.
- Energy flux (27), L = 256: −Y′ = 0.6366 at τ = 0 (= q_L), then 0.3879, 0.3217, 0.2700, 0.2285, 0.1950 at τ = 1, 2, 4, 8, 16 against 0.3814, 0.3195, 0.2696, 0.2284, 0.1950 from (13).
- First seam level (19): weight relative to p₀ = 0.251031, 0.250257, 0.250064, 0.250016, 0.250004 at L = 32 … 512, against c/4.
- Two velocities, XX(J = 1) ⊗ XX(J = 0.3), L = 512: L·D = 1.021023 against π(v₁+v₂)/4 = 1.021018; Φ matches (17) with two velocities to 1e-5 at τ = 2048.

**Interacting rings, `universal_ratio_ed.py`** (XXZ in the S^z = 0 sector up to 2L = 24). The half-ring ratio (16) oscillates with L mod 4 through the known parity-odd Rényi correction, so the estimate uses the two cuts r = L/2 and L/2 − 1:

| Δ | c from (16) at L = 8, 10, 12 | L·D at L = 12 (πA/4) | ε̄₂ (24-site ring) | κ |
|---|---|---|---|---|
| −0.5 | 1.005, 0.995, 1.000 | 0.5129 (0.5101) | 0.0829 | 0.2804 |
| 0 | 1.037, 1.011, 1.014 | 0.7933 (0.7854) | 0.0990 (exact 0.0993) | 0.2522 (exact 0.2529) |
| 0.5 | 1.049, 1.020, 1.021 | 1.0335 (1.0203) | 0.1046 | 0.2417 |
| 1 | 1.058, 1.028, 1.028 | 1.2572 (1.2337) | 0.1052 | 0.2375 |

κ stays within 11% of the XX value at these four points; at Δ = 1 the estimates carry logarithmic corrections. Critical Ising (c = 1/2, single cut, L = 4 to 11): the estimate of c rises from 0.384 to 0.454, consistent with 1/2 at 1/L accuracy but not a precision test. SU(3) swap at L = 3, 6: too small to test (16) (period-three oscillations); L·D = 3.519 at L = 6 against 3.290. The time-like deficit δ_t was computed only for XX.

**Free-fermion fluxes, `free_flux.py`.** Eq. (32) on a random two-band chain with complex hopping: 4e-15. Eq. (33) for XX at L = 4 … 256: both forms agree with the ring energies to 1e-14; the spread bound exceeds D by a relative 1e-2 at L = 4 and 3e-6 at L = 256. Periodic fermion rings: L[E_{2L} − 2E_L] = L[E_L(π) − E_L(0)] = 1.6077, 1.5838, 1.5719, 1.5708 at L = 6, 10, 34, 258, against π/2.

**Gapped spectator, `spectator.py`.** XX ⊗ Ising(g), eq. (29). The Ising factor is computed from the Majorana covariance matrix of rings of 40 correlation lengths (at least 200 sites), validated against the exact diagonalization at g = 1 (three numbers to 6 digits). The block purity, the seam overlap p₀ and the corner-transfer-matrix product formula for the half-infinite Ising chain [recalled] agree to 8 digits in every row.

| g | ξ | P_∞ | q_∞(stack) | ε̄₂(stack) | κ(stack) |
|---|---|---|---|---|---|
| 3 | 0.91 | 0.971194 | 0.975 | 0.0884 | 0.345 |
| 1.5 | 2.47 | 0.867996 | 1.348 | 0.0564 | 0.304 |
| 1.1 | 10.5 | 0.676141 | 1.697 | 0.0208 | 0.141 |
| 1.02 | 50.5 | 0.515454 | 1.847 | 0.00701 | 0.0518 |
| 1 + 1e-6 | 1e6 | 0.137221 | ≤ 1.910 | 3.5e-5 | ≤ 2.7e-4 |
| 1 + 1e-12 | 1e12 | 0.024385 | ≤ 1.910 | 3.5e-8 | ≤ 2.7e-7 |

The last two rows use the product formula alone; the local slope d ln P_∞/d ln ξ reaches −0.1250 there (it is still −0.17 at ξ = 50 because of the known ξ^{−1/2} correction).

**Dilute XX, `dilute_xx.py`.** Eq. (30). ε̄₂ from infinite-chain purities near ℓ = 2048, averaged over one period of the 2k_F oscillation; δ_t and ε_* from the cooled seam on rings of L = 2048 (at the largest τ the correlator agrees with (17) to 2e-3 or better).

| k_F | ε̄₂ sin k_F | ε̄₂ | κ | δ_t | ε_* | c v | 4e q_∞ ε_* | A/M |
|---|---|---|---|---|---|---|---|---|
| π/2 | 0.099327 | 0.0993 | 0.253 | 0.1444 | 0.177 | 1.000 | 1.225 | 2.00 |
| π/4 | 0.099327 | 0.1405 | 0.358 | 0.0947 | 0.205 | 0.707 | 1.004 | 1.41 |
| π/8 | 0.099327 | 0.2596 | 0.661 | 0.0730 | 0.348 | 0.383 | 0.921 | 0.77 |
| π/16 | 0.099327 | 0.5091 | 1.297 | 0.0699 | 0.673 | 0.195 | 0.909 | 0.39 |

### 7. Not done

- δ_t and ε_* for an interacting chain (needs the imaginary-time correlator at sizes beyond the exact diagonalization used here).
- ε_* for C106's d = 4 free chain, whose thermal window collapses at fixed v/M. Both of its regimes have c = 2, so its twist crossover is expected to stay short [heuristic].
- δ_s for the cell families, on which item (d) of §4 depends.
- A finite-size version of Theorem T that would replace ρ by sector-resolved data from the seam levels (19).
- No human check; the second-agent check covers only the items listed under "Checked by".

## Reproducing

Python 3 with numpy and scipy only (run here with Python 3.9, numpy 1.21, scipy 1.7 on a 12-core laptop). Each script pins its BLAS threads (at most 6) and writes a `.json` next to it; the `.log` files are the printed output of the runs quoted above.

| command | runtime | output |
|---|---|---|
| `python3 ed_identities.py` | 2 min (6 threads) | `ed_identities.json`, every identity of §1 on the ten bonds |
| `python3 xx_twist.py` | 3.5 min (6 threads) | `xx_twist.json`, the XX tables of §6 |
| `python3 universal_ratio_ed.py 12` | 6.5 min (6 threads, a few GB); `10` instead of `12` takes 30 s | `universal_ratio_ed.json` |
| `python3 free_flux.py` | 3 s | `free_flux.json` |
| `python3 spectator.py` | 25 s (4 threads) | `spectator.json` |
| `python3 dilute_xx.py` | 3 min (6 threads) | `dilute_xx.json` |

`xx_core.py` holds the free-fermion helpers used by `xx_twist.py` and `dilute_xx.py`.

## Relation to the rest of the repository

This addresses the open problem "a general finite C(d)" in the velocity-weighted paragraph of STATUS.md and of the README's "Proofs, and a replacement bound". It does not change "Where things stand": the bound stays open, and STATUS.md is not edited.

- It builds on C114 (§9.79, `codex/work_C114/`): the seam energy, the Gram identity and the coherent bound are the k = 0, P_L = 0 cases of E2 to E5; and on C126 (§9.89, `codex/work_C126/`): the twisted sector, the copy rotation for quasi-free chains and the isolated swap for Heisenberg.
- The free-fermion statements agree with §9.71 (`contrib/fable_bound_freefermion/`) and with C129's twist bound (§9.91) and do not improve A ≤ 2M.
- The negative result is the same obstruction as §9.69 (crossover-limited bounds), §9.70 (no finite κ on the two-site route), §9.77, §9.86 (the reconnection lemma is equivalent to the target) and §9.88 (C125), expressed as one measurable length ε_*. It adds two definite false statements (the Rényi-2 length does not control A, and the resolution lengths are not bounded in terms of d; items (b), (c) of §4) and two definite true ones (the Lemma (22) and the necessary condition (31)).
- Lessons 2 and 3 of `specs/_Cd_target.md` apply unchanged: near-critical massive modes are what make ε̄₂ and ε_* differ, and H is a bounded-crossover assumption of the kind lesson 3 rules out.
