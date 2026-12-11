# Fermionic form of Lemma E on the ring (replaces construction §7, Proposition 4)

**Status (December 11, 2026): complete for this round, not yet audited.** Part of
[d8_lemmaE_20261211](../README.md). Provenance: Claude Opus 5.5 subagent, December 11, 2026.

**Tags.** [proved]: full proof in this file, using only statements tagged proved in
[construction/](../construction/README.md) (Lemmas 1–2, Theorems 1–3, Corollary E), cited as [read].
[numerical]: checked by a script in this folder. [recalled]: from memory. [heuristic].

## Summary

Proposition 4 of construction §7 claimed that, in each parity sector, every cluster word becomes a
product of local fermion operators. This is false as stated on the ring. The adversarial audit
showed that hops across the closing bond do not commute with the string s_{<x}
([sweep5](../../adversarial_audit_20261211/sweep5/lemmaE_construction.md), `jw_ring.py`). The
proof (and the E5 fix in [ATTACK.md](../adversary/ATTACK.md)) has a second gap: odd operators of
*other* polymers anticommute with the string, so transported strings produce signs between
polymers.

The correct statement, proved here, is the following.

> **Corollary R (Lemma E, fermionic form, ring) [proved].** Assume the hypotheses of Corollary E
> (or, abstractly, of Theorem 3, with a code that is the Jordan–Wigner image of a local fermion
> ring). Then for β ≥ β₀ and all J,
>
>   Tr e^{−βH} = e^{−βJs₀} · ½ Σ_{s=±1} ( ⟨T_F exp 𝒲^F_{s,A}⟩_{s,A} + s ⟨T_F exp 𝒲^F_{s,P}⟩_{s,P} ),
>
>   ⟨X⟩_{s,A} := Tr_F[e^{−βH_s} X],  ⟨X⟩_{s,P} := Tr_F[(−1)^N e^{−βH_s} X],  H_s := F_s(H_code^{(K)}).
>
> Here:
> - H_s is the code Hamiltonian written with local Jordan–Wigner fermions. Every term that crosses the cut bond (J,1) carries the twist sign: antiperiodic for s = +1, periodic for s = −1.
> - T_F is fermionic time ordering. A permutation of odd operators carries its sign.
> - Each 𝒲^F_{s,b} is a convergent sum of time-ordered words. **Every constituent of every word is a local fermion polynomial supported in the slice X_e of its event. Every word is even.**
> - The bounds are those of Theorem 3: the clusters through a spacetime point have total norm ≤ 4ε/Δ_min, with the same exponential decay.
> - 𝒲^F_{s,P} = 𝒲^F_{s,A}, except that each polymer whose string net crosses τ = 0 an odd number of times gets the sign −1. Both depend on s only through the twist sign of operators that touch the cut.
>
> The only non-local remnant of the "1/J twist physics" is the pair of global labels (s, b), that is,
> the four spin structures of the torus. There is no non-local vertex. On an open chain the
> s-dependence disappears and the formula reduces to the single term ⟨T_F exp 𝒲^F⟩_A.

The two ⟨·⟩ are traces of a twisted local fermion model with local even insertions. By the standard
Wick/Grassmann identification [recalled], each one is a Gaussian Grassmann integral with
the corresponding (space, time) boundary conditions:
(anti)periodic in space for s = ∓1, antiperiodic (A) or periodic (P) in time. The prefactor
½(Z_{+,A} + Z_{+,P} + Z_{−,A} − Z_{−,P}) is the usual spin-structure sum of a fermionized spin ring.

The main tool is a **string net** for each polymer. This is a mod-2 1-chain inside the polymer's own
spacetime footprint, with boundary at its odd events. Paths may branch and run backward in time
(Definition 2). Two facts make the construction work:
- **Twist constancy (Lemma R2).** The string net turns the closing-bond twist, which changes during odd excursions, into the constant label s.
- **Cross signs are Koszul signs (Lemma R3).** The signs exchanged between polymers are exactly the fermionic reordering signs. The proof counts strand pairs, an intersection-number argument.

No grading of the defects is used. In particular the semionic heads of Lemma C (charge ±1, so
i^Q = ±i) are allowed.

Numerically [numerical, `check_families.py`]:
- the per-family identity (Theorem R) holds to ≤ 1.1e-14 relative error on 51 families. These cover rings L = 4–7, XX and interacting XXZ with next-nearest-neighbour hops across the cut, and random odd and even event operators. They include the auditor's L = 5 configuration (481.750452634548 on both sides), excursions across τ = 0, cut-crossing slices, U-turn string nets with three strands, winding cells, and a polymer whose odd content is split between two defects with another polymer in between;
- three negative controls fail as they should: a string jumping outside its slice; the same jump with the operator fitted on the wider support, which is off by exactly −1; and dropping the Koszul sign, also off by −1;
- `global_check.py` checks the whole partition function of a defect model with u = −1 to 3e-16 (L = 4–6). It shows that the code parity is not conserved while code parity × (−1)^{#defects} is, and that the code-parity twist is wrong by about 3%.

---

## 0. Diagnosis: what fails, and the questions raised by the audit

1. **Closing bond.** On a ring, the code part of the exact sector propagator, H_code − H^∂_S, contains the cut-crossing terms. Their parts that are odd on both sides of the cut anticommute with s_{<x} = ∏_{i<x} p_i. In fermion language the cut term is k^{(0)} + P·B (Lemma R0). Here P is the code parity, and P flips during an odd excursion. So the twist seen by the code changes for the duration of every odd excursion. The auditor's 481.75 vs 238.75 is exactly this. Our formula reproduces 481.75 (§8).
2. **Signs between polymers.** Even on an open chain, the string s_{<x} of one polymer anticommutes with odd operators of a compatible polymer placed to the left of x. Proposition 4's assertion that such operators commute with the string is false. The resulting signs are not local a priori. Lemma R3 shows they equal the Koszul signs that make even fermionic words commute.
3. **Does a defect cell carry fermion number?** No, not in the code factor. In the doubling (construction §2), a defect cell's code factor is the frozen copy ω_i. Here ω_i is the all-zero code word: charge 0, even, invisible to P and to the strings. (The exception is a cell that is a defect at all times and is touched by no b-event. Its code factor is traced freely with weight d_c^{−u}. Nothing acts on it, and P counts it honestly; see the P-sector remark in §5.) The fermion number removed by an excursion sits in the auxiliary charge. That charge carries no Z₂ grading compatible with the code (Lemma C: heads have odd charge, so i^Q ∈ {±1, ±i}).
4. **Is the code parity conserved by H̃?** No. P⊗1 commutes with H_code⊗1, with 1⊗D^aux and with −k_X⊗Q_X. It fails to commute with the odd blocks of L_X(b_X):
   - creations and annihilations o_X that move a payload fermion between code and defect;
   - v-blocks that change the payload of code cells inside X.

   H̃ conserves the doubled charge 𝒬 = Q_code + Q_aux, hence the Z₄ operator Θ = i^𝒬 = P · ∏_i i^{Q_aux,i}. Since Q_code = 2N, i^{Q_code} = P. Θ is not a code operator. What *is* true, and suffices, is the following:
   - every polymer word has an even number of odd code constituents, since a code-neutral word conserves N;
   - along every history, P(τ)·(−1)^{#strands(τ)} is constant (Lemma R2(i)).

   This constant is the label s.
5. **"Odd excursions couple non-locally to the cut sign" (audit).** True at the operator level, and removed by the gauge. In the string-net gauge the coupling is confined to the global labels s and b. Its only polymer-level trace is the local sign (−1)^{n_γ(0)} in the P sectors.

## 1. Setting

The setting is that of construction §§1–3 [read]:
- **Cells.** Cells i ∈ Λ = {1, …, J} on a ring. The code space is 𝒞_Λ = ⊗𝒞_i, with a cell parity p_i, a unitary involution with p_i = (−1)^{N_i} on the n payload bits.
- **Fermions.** Jordan–Wigner order: cells 1, …, J, and the bits inside each cell. The cut is the bond (J,1). The string is s_{<x} := ∏_{i<x} p_i and the code parity is P := ∏_i p_i. The fermions c_{i,α} are defined by the usual Jordan–Wigner formula. A **local fermion operator on X** (X an interval of the ring) is a polynomial in the c's of the cells of X.
- **Parity.** An operator a on 𝒞_X has parity π(a) ∈ {0,1} if p_X a p_X = (−1)^{π(a)} a, where p_X := ∏_{i∈X} p_i.
- **Linear order.** For a set X of cells, m(X) is its least cell in the order 1 < … < J. A slice **crosses the cut** if X ∋ J, 1. Then X = R ∪ L, with L = X ∩ [1, b] and R = X ∩ [r, J], where b < r.
- **Code terms.** Every k_X of H_code is even (construction §6 [read]: k_X conserves N_X).

**Lemma R0 (Jordan–Wigner on intervals) [proved].** Let a be an operator on 𝒞_X with parity π.

- (a) If X does not cross the cut, a = s_{<m(X)}^{π} â, with â a local fermion operator on X of parity π.
- (b) If X crosses the cut, write a = a^{(0)} + a^{(1)}, with a^{(0)} = (a + p_R a p_R)/2 and a^{(1)} = (a − p_R a p_R)/2. Then a^{(0)} is a local fermion operator on X, and a^{(1)} = P·B with B a local fermion operator on X. Both have parity π. For q = ±1 put F_q(a) := a^{(0)} + qB. Then Π_q a = Π_q F_q(a), where Π_q := (1+qP)/2 projects onto the parity at the *output* side. For π = 0, also a Π_q = F_q(a) Π_q.
- (c) Let f be a local fermion operator on a proper interval X ≠ Λ, of parity π, and let q = ±1. Then f is determined by Π_{(−1)^π q} f Π_q, and ‖f‖ = ‖Π_{(−1)^π q} f Π_q‖. In particular ‖F_q(a)‖ ≤ ‖a‖.

*Proof.*
- (a) This is the standard Jordan–Wigner identity: strings of sites inside X cancel in pairs, and one string s_{<m(X)} is left exactly when π = 1.
- (b) a^{(0)} is even on R, so it has parity π on L and is a sum of products (operator on R of R-parity 0) ⊗ (operator on L of L-parity π). The R-part has no string, and the L-part starts at cell 1, so it has no string either. a^{(1)} is a sum of products r ⊗ l with r odd on R. Write r = s_{<r₀} r̂ = P·p_R·r̂ with s_{<r₀} = P·p_R, where r₀ := m(R) and r̂ is local. The L-part again needs no string. So a^{(1)} = P·B with B = p_R r̂ l local. P sits at the output side; this gives the formula.
- (c) Put the fermionic tensor product 𝒞_X ⊗̂ 𝒞_{X^c} in a Jordan–Wigner order that starts at X. This changes nothing for local operators of X. Then f = f_X ⊗ 1. Since X^c ≠ ∅, the restriction to {P = q} contains every input parity of X, and the claim follows. Then F_q(a) is the local operator that agrees with a on the sector of output parity q, so its norm is at most ‖a‖. ∎

For a Hamiltonian H = Σ k_X with even terms, F_s(H) := Σ F_s(k_X) is the twisted fermion ring. A
direct check, also done numerically: for a hop across the cut, F_s multiplies the hopping amplitude by −s.
So s = +1 is antiperiodic and s = −1 periodic, matching the twist (−1)^{N−1} of reduction §1.

## 2. String nets

Work at the **skeleton level** of Lemma 2 [read]. A history is a sequence of b-events. Each b-event e
has time τ_e and slice X_e, and contributes a code operator a_e: a code matrix unit with definite parity
π_e, since the product basis has definite charge per cell. Between events the code evolves with the
exact sector propagator e^{−u(H_code − H^∂_{S(τ)})}, where S(τ) is the defect set.

A *skeleton component* is a connected component of the skeleton footprint: the union of the
defect intervals and the b-event slices, with ∂-events not yet expanded. Every skeleton component c
has an even number of odd events. Its word is code-neutral (Theorem 1 [read]), so it conserves N, and
the number of odd constituents is even.

**Definition 2 (string net).** A string net for c is a finite mod-2 1-chain Ψ_c in the closed footprint of c. It is made of two kinds of pieces:
- *vertical pieces* {x}×[t, t'] along defect intervals of c;
- *horizontal pieces* inside event slices X_e×{τ_e}. A piece in a slice that crosses the cut may pass through the cut bond.

Its boundary must be exactly the set of points (m(X_e), τ_e) for the odd events e of c.

For τ that is not an event time of c:
- the *strands* of c at τ are the cells x such that Ψ_c ∩ ({x}×{τ}) has odd multiplicity;
- n_c(τ) := #strands mod 2;
- G_c(τ) := ∏_{x ∈ strands} s_{<x}.

**Lemma R1 (existence; canonical choice) [proved].** String nets exist. They can be chosen by a fixed rule that depends only on the component's own data.

*Proof.* The incidence graph G(c) of events and defect intervals (construction §5(ii)) is connected. Take its canonical spanning tree for a fixed ordering rule. Pair the odd events in time order. Add the tree paths, mod 2. A tree edge (e, I) becomes:
- a vertical piece of I between the two times at which the path enters and leaves I; on a winding interval, take the arc that avoids τ = 0;
- horizontal pieces inside X_e joining the cells of I and m(X_e).

Paths may run backward in time, so U-turns and several strands at once are allowed. ∎

What the definition encodes, at an event e of c:
- the strand set changes by a set C_e ⊂ X_e;
- C_e Δ {m(X_e)}^{π_e} is the boundary of the horizontal pieces, so it has even size;
- |C_e| ≡ π_e (mod 2), so n_c flips exactly at odd events.

Let χ_e := |C_e ∩ R_e| mod 2 if X_e crosses the cut, and 0 otherwise. This is the parity of the number of horizontal pieces through the cut bond.

## 3. The gauge (Lemma R2)

Fix a skeleton family: compatible components c with string nets Ψ_c. Set G(τ) := ∏_c G_c(τ). All
strings are diagonal and commute. Let p(τ) be the running code parity on a given term (fixed by the
parity p₀ at τ = 0⁺ and the parities π_e of the events in between). Put n(τ) := Σ_c n_c(τ).

For each event e of c and each s = ±1, define the **fermionic constituent** f_e^{(s)} as the
local fermion operator on X_e that agrees with G_c(τ_e⁺) a_e G_c(τ_e⁻) between the sectors with
parities q_± = s(−1)^{n_c(τ_e^±)}. This is the value that operator would have if c were alone.
Lemma R0(c) and the proof below show that it exists, is unique, depends only on (c, s), and that
‖f_e^{(s)}‖ ≤ ‖a_e‖.

**Lemma R2 (gauge) [proved].**
- (i) *Twist constancy.* s := p(τ)(−1)^{n(τ)} is independent of τ. On the running sector,
  G(τ) e^{−u(H_code − H^∂_{S(τ)})} G(τ) = e^{−u F_s(H_code − H^∂_{S(τ)})}.
- (ii) *Events.* Restricted to the running sectors, G(τ_e⁺) a_e G(τ_e⁻) = σ_e f_e^{(s)}. The sign is
  σ_e = (−1)^{π_e r_e + χ_e ν_e}, where:
  - r_e is the number of strands of *other* components at τ_e lying to the right of m(X_e);
  - ν_e is the number of strands of other components at τ_e.

*Proof.*
- **(i), constancy.** p flips exactly at odd events, and so does n, since |C_e| ≡ π_e. Nothing else changes either quantity.
- **(i), propagator.** Every strand sits at a defect cell (vertical pieces run along defect intervals). So it lies in no X with X ∩ S(τ) = ∅. For a term k_X of H_code − H^∂_S that does not cross the cut, X lies on one side of each strand. Then s_{<x} k_X s_{<x} = k_X, and k_X = F_s(k_X) by R0(a). For a term that crosses the cut, every strand lies strictly between L and R, so s_{<x} k s_{<x} = p_L k p_L = p_R k p_R (k is even). After n(τ) strands this gives k^{(0)} + (−1)^{n} P B = k^{(0)} + (−1)^{n} p B = F_s(k) on the running sector. Both sides commute with P, so the same holds for the exponentials.
- **(ii), factorization.** Write G = G_c·G_rest and C_e = strands(τ⁺) Δ strands(τ⁻). Then G_c(τ⁺)a_eG_c(τ⁻) = Δ_c·a', where:
  - Δ_c := ∏_{x∈C_e} s_{<x};
  - a' := G_c(τ⁻) a_e G_c(τ⁻) is an operator on 𝒞_{X_e} of parity π_e.

  G_rest commutes with Δ_c. Its strands v avoid X_e (the footprints are disjoint).
- **(ii), slice not crossing the cut.** s_{<v} a' s_{<v} = (−1)^{π_e[m(X_e) < v]} a', since X_e lies on one side of v. Also Δ_c = s_{<m(X_e)}^{π_e} × (parities inside X_e), so Δ_c a' is, by R0(a), a fixed local fermion operator. It does not depend on the sector. Hence σ_e = (−1)^{π_e r_e}.
- **(ii), slice crossing the cut.** Each other strand v lies between L and R, so s_{<v} a' s_{<v} = p_L a' p_L = (−1)^{π_e} p_R a' p_R. After the ν_e other strands, a' becomes (−1)^{π_e ν_e}(a'^{(0)} + (−1)^{ν_e} P B'), by R0(b). Also Δ_c = P^{χ_e} D_e, with D_e a product of parities inside X_e, because s_{<x} = P·∏_{i∈[x,J]} p_i for x ∈ R. All P's act at the output side, where P = p(τ⁺) = s(−1)^{n_c(τ⁺)}(−1)^{ν_e}. Substituting,

    Π G a_e G Π = (−1)^{(π_e+χ_e)ν_e} Π [ (s(−1)^{n_c(τ⁺)})^{χ_e} D_e (a'^{(0)} + s(−1)^{n_c(τ⁺)} B') ] Π.

  The bracket depends only on (c, s). It is the alone-world value, i.e. f_e^{(s)}. Here r_e = ν_e, since m(X_e) = 1. ∎

## 4. Cross signs are Koszul signs (Lemma R3)

Let sgn_K(Γ) := (−1)^{#{(e,e') odd, in different components c(e) < c(e'), τ_e > τ_{e'}}}. This is the
sign that turns the plain time-ordered product of all odd constituents into the product grouped by
component. Since each component has an even number of odd events, sgn_K does not depend on the order
of the components.

**Lemma R3 [proved].** ∏_e σ_e = sgn_K(Γ).

*Proof.* σ_e is a product over the other components. Fix two components c ≠ c'. Their mutual factor is

  σ(c,c') = (−1)^{ Σ_{e'∈c'} [π_{e'} r_c(e') + χ_{e'} n_c(τ_{e'})] + Σ_{e∈c} [π_e r_{c'}(e) + χ_e n_{c'}(τ_e)] },

where r_c(e') is the number of strands of c at τ_{e'} to the right of m(X_{e'}).

Consider Φ(τ), the number of pairs (u, v) with u a strand of c, v a strand of c' and u > v, taken mod 2. Strands of different components never meet, so Φ changes only at event times. Φ is periodic in τ, so its total change around the circle vanishes mod 2.

At an event e' of c', the c'-strands change by C_{e'} ⊂ X_{e'}, and the c-strands lie outside X_{e'}. Write C_{e'} = (horizontal boundary pairs) Δ {m(X_{e'})}^{π}.
- A pair inside a slice that does not cross the cut lies on one side of every u, so it contributes 0.
- A pair joined through the cut bond, one point in L and one in R, has exactly one point left of each u. It contributes n_c.
- The point m(X_{e'}) contributes r_c(e').

So ΔΦ(e') ≡ π_{e'} r_c(e') + χ_{e'} n_c(τ_{e'}).

At an event e of c, the same count with the roles reversed gives

  ΔΦ(e) ≡ π_e·#{v < m(X_e)} + χ_e n_{c'} = π_e (n_{c'}(τ_e) − r_{c'}(e)) + χ_e n_{c'}(τ_e).

Summing over all events and using Σ ΔΦ ≡ 0:

  σ(c,c') = (−1)^{Σ_{e∈c, odd} n_{c'}(τ_e)}.

Finally n_{c'}(τ) ≡ n_{c'}(0⁺) + #{odd e' ∈ c' : τ_{e'} < τ}, and c has an even number of odd events. So σ(c,c') = (−1)^{#{(e,e') odd: τ_{e'} < τ_e}}. This is the Koszul sign of the pair. ∎

## 5. Theorem R and Corollary R

Define the fermionic word algebra 𝔚_F exactly as 𝔚 of construction §3 [read], with one change: the
merge product ⋆_F of two words carries the sign of the permutation of their odd constituents. On
even words, ⋆_F is commutative and associative, and the projective norm is still submultiplicative,
since the signs have modulus 1. For b ∈ {A, P}, define functionals by extension from elementary
tensors:

  ⟨f_m⊗⋯⊗f_1⟩_{s,A} := Tr[e^{−(β−t_m)H_s} f_m ⋯ f_1 e^{−t_1H_s}],  ⟨·⟩_{s,P} := the same with (−1)^N in front.

Here (−1)^N = P. Hölder gives |⟨f⟩_{s,b}| ≤ ‖f‖ Tr e^{−βH_s}.

**Theorem R (per skeleton family) [proved].** Let Γ be a skeleton family, with string nets, its
operators a_e and its exact propagators. Then its code trace equals

  Σ_{s=±} ½ ( ⟨⋆_F W_c^{(s)}⟩'_{s,A} + s(−1)^{n(0⁺)} ⟨⋆_F W_c^{(s)}⟩'_{s,P} ),

where:
- W_c^{(s)} is the time-ordered word of c, with constituents f_e^{(s)};
- ⟨·⟩' denotes the functionals above with the skeleton propagators F_s(H_code − H^∂_{S(τ)}).

*Proof.*
1. Write Tr X = Σ_{p₀} Tr[Π_{p₀} X], with Π_{p₀} the parity projector at τ = 0.
2. Insert G(τ)² = 1 between all factors; G(0) = G(β⁻) commutes with Π_{p₀}.
3. Apply Lemma R2, with s = p₀(−1)^{n(0⁺)}. The result is Σ_s Tr[Π_{s(−1)^{n(0)}} ∏σ_e·(plain product)].
4. By Lemma R3, ∏σ_e·(plain product) is the ⋆_F-product.
5. Expand Π_q = ½(1 + qP). ∎

**Re-expansion, polymers, cluster expansion.**
- **∂-events.** Expand each e^{−uF_s(H_code − H^∂_S)} by Dyson's formula around F_s(H_code). This produces ∂-events with the even local operators F_s(k_X), X ∩ S ≠ ∅, with sign +, and ‖F_s(k_X)‖ ≤ ‖k_X‖ by R0(c).
- **Polymers.** Polymers are the connected components of the full footprints, as in Theorem 1 [read]. A polymer is a union of skeleton components joined by ∂-slices. Its word A^F_{γ,s} is the ⋆_F-product of the words of those components and of its ∂-events.
- **Locality.** The string nets are chosen per skeleton component by the rule of Lemma R1, so A^F_{γ,s} depends only on γ's own data. Koszul signs between the components of one polymer are internal to that polymer.
- **The P sectors.** Each polymer gets the extra factor (−1)^{n_γ(0⁺)}, where n_γ := Σ_{c⊂γ} n_c. This is local.
- **Unchanged factors.** The b-signs, d_c^{−u}, auxiliary traces and matrix-unit counting are as before. The code factors of untouched winding cells are free modes of F_s(H_code − H^∂_S) and are counted by P. In the P sectors they contribute traces of p_i, which is exact.

So Theorem 1 holds in 𝔚_F for each (s, b), with the same activity bounds:

  ‖A^F_{γ,s,b}‖ ≤ ŵ(γ), since ‖f_e^{(s)}‖ ≤ ‖a_e‖ = 1 per matrix unit.

Theorems 2–3 [read] use only these norms, the incompatibility structure and the commutativity of
the algebra. They therefore give four convergent cluster expansions, 𝒲^F_{s,b}, with the bounds of
Theorem 3. Summing the per-family identity over families and applying the Mayer identity in each
commutative algebra 𝔚_F (as in the proof of Theorem 3) gives **Corollary R**, stated in the Summary. ∎

## 6. Grassmann step [recalled]

H_s = H_{0,s} + (interaction). Expand the interacting part of H_code^{(K)} by Dyson as in reduction §6, with
the same twist. Then ⟨T_F ∏ (local fermion monomials)⟩ for the quadratic H_{0,s} is the Gaussian
Grassmann integral with covariance g_{s,b}. Its boundary conditions are periodic or antiperiodic in space
according to s and antiperiodic (b = A) or periodic (b = P) in time [recalled: standard; Benfatto–Mastropietro /
Giuliani–Mastropietro–Porta conventions]. So

  Tr e^{−βH} = e^{−βJs₀} ½ Σ_{s,b} ε_{s,b} ∫ P_{s,b}(dψ) exp(−V^{(K)}_{s}(ψ) − V_{def,s,b}(ψ)),

with ε_{s,A} = 1, ε_{s,P} = s, and V_{def,s,b} = −𝒲^F_{s,b} (retarded, even, local, with the bounds of Theorem 3).
The RG of construction §9 must therefore be run in all four spin structures. The labels enter only
through the boundary conditions and the cut-touching kernels, which is standard for
fermionized spin rings. This step was not re-derived line by line.

## 7. Scope and remaining caveats

- **Proved:** Lemma R0–R3, Theorem R and Corollary R, given construction Theorems 1–3 and Corollary E.
- **Open chains:** the same proof applies with no cut (χ_e = 0, F_s independent of s), so Proposition 4 holds there. The Koszul signs (Lemma R3) are needed even there, which Proposition 4 also missed.
- **Not done:**
  - the Grassmann identification (§6) [recalled];
  - the RG itself (construction §9);
  - correlation functions (as in construction §9, item 4). Static code sources are covered by adding them to H_code.
- **Constants:** unchanged from Theorem 3. The only new operators are norm-1 strings and the maps F_s, which do not increase norms.

## 8. Numerical checks [numerical]

`python3 check_families.py` (about 50 s, 4 cores) writes `check_families.json`. It covers 17 hand-built
scenarios × 3 random seeds for the event operators, at β = 3. The code models are XX, and interacting
XXZ with t = 1, V = 0.7, μ = 0.3 and an NNN hop t₂ = 0.4 that crosses the cut. The two sides are
computed independently:
- **Spin side.** The exact skeleton trace with H_code − H^∂_S propagators.
- **Fermion side.** H_s is built directly from Jordan–Wigner fermions, with the hop across the cut multiplied by −s. Each f_e^{(s)} is obtained by a least-squares fit over fermion monomials on X_e. The residual (≤ 1.3e-15) certifies locality. The Koszul sign comes from the time order of the odd events.

| scenario (L) | what it tests | max rel. error (3 seeds) |
|---|---|---|
| S1 auditor (5, XX) | ring counterexample of sweep 5: spin 481.750452634548 = formula | 4.7e-16 |
| S2 (5, XX) | excursion across τ = 0, (−1)^{n(0)} | 5.9e-16 |
| S3 (4, 6) | defects on both cut-adjacent cells | 4.9e-16 |
| S4 (6) | hopping defect, strand moves inside slice | 1.4e-15 |
| S5 (6) | cut-crossing odd event, string through the cut (χ_e = 1) | 1.0e-14 |
| S6/S7/S8 (6) | two polymers interleaved (both spatial orders) / nested | 1.1e-15 |
| S9 (7) | three polymers, cut-crossing, across τ = 0 | 1.3e-15 |
| S10, S10b (7) | odd content split over two defects with another polymer between; two different string nets | 3.2e-15 |
| S11 (7) | U-turn: three strands at once, plus two other polymers | 1.1e-15 |
| S12, S12b (6) | winding cell; complementary string choices (n(0) = 0 and 1) | 9.4e-16 |
| S13 (5) | defect alive at all times, closed winding string cycle (pure gauge) | 1.6e-15 |
| S14 (7) | everything mixed | 1.5e-15 |
| NEG S10bad | string jumps outside its slice: operator not local (fit residual 1.0) | — (fails, as it should) |
| NEG S10bad-wide | same, fitted on wider support [1,2,3]: local but formula = −spin | rel. err 2.0 |
| NEG S6 no Koszul | drop sgn_K: formula = −spin | rel. err 2.0 |

Two of the negative controls show that both new ingredients are necessary:
- the footprint rule for string nets (NEG S10bad-wide: a jump over another polymer gives a non-local statistical sign);
- the Koszul signs (NEG S6).

`python3 global_check.py` (5 s) writes `global_check.json`. It treats a whole ring with cells {0, 1, D}.
The defect D absorbs one payload fermion (u = −1), can hop, and is created from 1 with amplitude ε.
The results, for L = 4, 5, 6 at β = 2:
- ‖[H, P_code]‖ = 0.9 and ‖[H, P_code(−1)^{N_D}]‖ = 0;
- Tr e^{−βH} = Σ_s Tr[Π_s e^{−βH^F_s}] to ≤ 3e-16, with s the total parity counting D as a fermion;
- using the code parity as the twist label is wrong by 2.8–3.3%.

This is the global version of Lemma R2(i) when every odd defect carries one strand. For semionic
defects no such operator identity exists, and the per-family statement (Theorem R) is the content.

Library: `fring.py` (ring, Jordan–Wigner, families, validation, gauge, fit, both sides).

## Provenance

Claude Opus 5.5 subagent, December 11, 2026. Responds to sweep-5 audit item "Proposition 4 broken on
the ring" and to ATTACK.md E5. The edits to construction/README.md marked "[edited Dec 11, fermionic_ring]"
are by the same agent. The adversary should check first:
- the P-bookkeeping in Lemma R2(ii) for slices that cross the cut;
- the counting function Φ in Lemma R3;
- the claim that Theorems 2–3 transfer to 𝔚_F unchanged.
