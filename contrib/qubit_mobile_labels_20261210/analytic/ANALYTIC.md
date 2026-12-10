# Analytic part: valley/residue duality, protected valleys, two-body label processes

> **Errata after adversarial review (see [../README.md](../README.md) §4):** the order-N splitting claim on the exact parents is withdrawn (true splitting O(r²); the lemma holds only when every N_a is conserved); orbits with τT1 are {k}; the parameter count is 11 (8 modulo on-site U(2)); "deep in the locked regime" is withdrawn; degenerate commensurate minima need 2m−2 conditions (m−1 with inversion).


Claude Opus 5.5 for Sal Pace, 2026-12-10. Part of [the mobile-label study](../README.md). Tags: **[proved]** is a
complete argument given here; **[numerical]** is checked by [`checks.py`](checks.py) (numpy only, about 45 s; output in
`checks.txt`, `checks.json`); **[heuristic]** is not proved. No central charge is assigned to anything here.

Conventions: `b†=|1><0|`, a one-body term `H1=sum_j sum_r c_r b†_(j+r) b_j` with `c_(-r)=c_r*`, so
`e(k)=sum_r c_r e^(-ikr)`. `ω=e^(2πi/m)`. Throughout, "residue" means position mod m and "valley" means a momentum in
`k0+2πZ/m`.

## 1. Valley/residue duality

**Lemma 1 [proved].** Split `e` into residue parts `e_a(k)=sum_(r≡a mod m) c_r e^(-ikr)`. Then

```
e(k+2πj/m) = sum_a ω^(-ja) e_a(k),     e_a(k) = (1/m) sum_j ω^(ja) e(k+2πj/m),     e_(-a)(k) = e_a(k)*.   (1)
```

So `e(k+2π/m)=e(k)` for all k iff `e_a≡0` for every `a≢0`, iff `c_r=0` for every r not divisible by m. (For finite range,
or absolutely summable `c_r`, the Fourier coefficients of a function are unique.) Thus a one-body amplitude that changes
a residue is exactly a term that makes the m valley energies differ: the m valley energies are the discrete Fourier
transform of the residue parts. `checks.py` C1 checks (1) for random range-7 hoppings, m=3..6, to about 1e-14.

**Pointwise version [proved].** The m energies at the valley points `k0+2πj/m` are equal iff `e_a(k0)=0` for all
`a≠0`. By the conjugation symmetry in (1) these are exactly m−1 real conditions. Residue-changing hops can therefore be
present while the m valley values still agree. But this needs m−1 tuned cancellations, not a symmetry. If inversion or
time reversal also holds (`c_r` real, valley set centred at k0=0), the m values agree after ⌊m/2⌋ conditions. Requiring
all m points to be stationary, which keeps them at the commensurate set, costs ⌈m/2⌉−1 more. That makes m−1 in both
cases.

**Dictionary [proved].** Let `U=ω^(sum_x x n_x)` (the residue clock, defined on rings with m dividing L). It gives
`U b_x U†=ω^(-x) b_x`, so U shifts every momentum by 2π/m. Translation T sends residue a to a+1. The dual pairs are:

| residue basis | valley basis |
|---|---|
| all residue numbers `N_a` conserved | the density Fourier modes `ρ_s=sum_x ω^(sx) n_x=sum_j ψ†_(j+s)ψ_j` (s=0..m−1) conserved |
| residue sum `sum a` mod m conserved (U symmetry) | every process invariant under a common valley shift `j→j+1` |
| translation (amplitudes depend only on residue differences) | total valley index `sum j` mod m conserved (exact) |
| one-body hop by r≢0 | valley-diagonal, but splits the valley energies by (1) |

**Exact parents [proved + numerical].** In the r→0 ground space (14) of PARENT_THEOREMS, the one-particle states
`W_a=Dicke_(a,1)` and the valley states are discrete Fourier partners, `|k=2πs/m>=m^(-1/2) sum_a ω^(sa)|W_a>`.

* *Momentum content [proved].* T maps `Dicke_(a,N)` to `Dicke_(a+1,N)`. So the limiting space has M+1 states at K=0 and
  M at each `K=2πs/m`, s≠0. The ground-space projector commutes with T and converges as r→0, so these integer ranks hold
  at every r>0. Numerically confirmed for (m,L)=(4,8),(3,9),(4,12),(3,12) and r=0.2, 0.1, 0.05 [numerical, C2].
* *First order in a one-body detuning V (number-conserving, translation-invariant) [proved, r→0 basis].* For N≥2, V
  changes the residue of at most one particle. Hence `<Dicke_(b,N)|V|Dicke_(a,N)>=0` for b≠a, and translation makes the
  diagonal entries independent of a. In the N=1 sector, `PVP` is diagonal in K with eigenvalues `e(2πs/m)`: the valley
  set splits by (1). With `V=sum(b†_(j+1)b_j+h.c.)`, the exact-parent N=1 shifts tend to `2cos(2πs/m)`: (2,0,−2,0) for
  m=4 and (2,−1,−1) for m=3 [numerical, C2].
* *Order-N lemma [proved in any residue-conserving model].* Suppose `H0` conserves every `N_a` (true of the leading
  effective model K_m and of its graph-Laplacian forms). Connecting `Dicke_(a,N)` to `Dicke_(b,N)` with b≠a then needs
  at least N one-body residue-changing factors, because each factor moves the residue-occupation vector by one unit.
  The m label states at fixed N≥2 therefore split only at order N. On the exact parents the first-order spread across K
  at fixed N behaves like `r^(2(N-1))`. For (m,L)=(3,12), from r=0.1 to r=0.05 the fitted exponents are 1.98, 4.17 and
  6.2 for N=2, 3, 4 [numerical, C2].

Consequence [proved within these models, heuristic for the microscopic chain]: one-body mobility does exactly two things.
It splits the single-particle valley set, and it gives a collective N-particle residue label a tunnelling amplitude
exponentially small in N. The extensive residue label behaves like a classical order parameter (T broken to T^m), not a
mobile flavour. First-order perturbation theory needs the detuning to be small compared with the parent's lowest
excitation, which is about 1e-8 to 1e-6 at r≈0.05–0.1 in the checks (`next_eig` in `checks.json`).

## 2. How many valleys exact symmetries can protect

Write any translation-invariant nearest-neighbour qubit chain uniquely as `H=sum_j[σ_j^T J σ_(j+1) + b·σ_j]`, with J a
real 3×3 matrix and b in R³ (telescoping terms drop out). **Class C** is generated by site-dependent on-site unitaries
and antiunitaries, translations, and site inversion; this covers on-site symmetries, time reversal, inversion and any
"translation combined with something on-site". Such a g acts as `σ_j → O_j σ_(π(j))`, where `π(j)=sj+n`, s=±1, and
`O_j∈O(3)` (det −1 for antiunitary g). Then g is a symmetry iff

```
s=+1:  O_j^T J O_(j+1) = J,   s=-1:  O_(j+1)^T J^T O_j = J,   and  O_j^T b = b   for all j.        (2)
```

The defect `D_g=g T g^(-1) T^(-s)` is an on-site product. Call it uniform if `O_(j+1)=O_j R` with a fixed `R∈SO(3)`. Then
g maps a state of momentum k in a `D_g` eigenspace with eigenvalue `e^(iβ)` to momentum `s_eff k+β`, where
`s_eff=s(-1)^(antiunitary)`.

**Lemma 2 [proved].** Under (2) with a uniform defect, R commutes with J and fixes b. Proof for s=+1: put
`X_j=O_j^T J O_j`. Then `X_j R=J` and `X_(j+1)=R^T X_j R`, which give `R^T X_j R=X_j`, so `JR=RJ`. The s=−1 case is the
same with `Y_j=O_j^T J^T O_j`. The field condition gives `R^T b=b`. Consequently R≠1 forces a **common axis**: a unit
vector n with `Jn∥n`, `J^T n∥n` and `b∥n` (or b=0).

**Theorem 2 [proved].** Suppose (J,b) has no common axis.
(i) Every class-C symmetry with a uniform defect acts on momentum as `k→±k`.
(ii) If also b≠0, every unitary on-site product symmetry is a phase. Proof: each `R_j` fixes b, so it rotates about
b=z. Without a common axis, `Jz` or `J^T z` has a component u or v perpendicular to z, and (2) forces `R_j u=u` or
`R_(j+1) v=v`, hence `R_j=1`. So every class-C defect is trivial and (i) covers all of class C.
The class-C group therefore acts on k through {k, −k}, and its **orbits have size at most 2**. "No common axis" with
b≠0 is an open condition, so the bound holds in a whole neighbourhood.

*Parents.* `J` has the antisymmetric xz part from the facilitated term F (coefficient `g=r+qr³≠0`), which forces n=ŷ.
But `b=−(1−q²r⁴)/2·ẑ≠0`. So no common axis exists (numerical residuals 0.10–0.38 at q=1, 3 and r=0.1, 0.3; C3). Adding
a complex hop `τT1` only adds a DM component along z, so near the parents and their hopping detunings all class-C
orbits on k are {k,−k}. **The leading-band reflection `k→π/2−k` at q=1 cannot be an exact class-C symmetry there**: it
would be a reflection composed with a π/2 shift and would need a nontrivial defect. It comes from truncating the
dispersion to the two harmonics `cos 4k` and `cos(k−φ)`. A next-order hop, such as range 2 with a generic phase, breaks
it [heuristic, but elementary].

*The general claim "orbits ≤2" is false without the hypothesis [proved by example].* The chain
`H=sum a(XX−YY)+cZZ+hZ` (common axis z) commutes with `W=prod_j exp[−i(π/4+jπ/2)Z_j]` on even rings. Its defect is
proportional to `prod Z`, so `E(k)=E(k+π)` in one parity sector. With complex conjugation the orbits are
`{±k, ±k+π}`, of size 4. ED at L=8 gives an exact match, error 0.0 (C3). U(1) chains with a DM term have reflections
`k→2ψ−k` about a nonzero point. Shift-type symmetries are not fully classified here, but every one needs a common axis.
Not covered: symmetries that are not class C (entangling QCAs, non-invertible dualities) and emergent symmetries.

**Tuning count.** With orbits of size at most 2, m degenerate band minima need at least ⌈m/2⌉−1 real conditions if the
minima may sit anywhere [proved as a count; generic-independence heuristic]. Pinning them to the commensurate set
`2πj/m` (Section 1) needs m−1 conditions. The 14-parameter space has 13 after fixing scale. Treating the conditions as
independent and generically solvable gives at most about m≈14 commensurate or m≈28 free accidental valleys, which is
bounded in m. **This bound is a counting heuristic, not a theorem.** The conditions sit on high-order effective
coefficients that depend nonlinearly on the bond, and the rank-one parents show that structure can beat counting: they
reach exact m-fold N=1 degeneracy for every m on a curve, by frustration-freeness rather than symmetry. The proved
content is that no exact class-C symmetry protects more than 2 valleys near the parents. By Lemma 1, the parents'
m-fold structure is protected only while the dynamics is residue-conserving.

## 3. Two-body processes in the commensurate m-valley picture [heuristic throughout]

Slow fields: `b_x ≈ sum_j e^(i k_j x) ψ_j(x)` with `k_j=2πj/m` exactly. Naive bosonization treats each flavour as its
own Luttinger liquid: `ψ_j~e^(iθ_j)`, `Δ[e^(i n·θ)]=sum n_j²/(4K)`, `Δ[e^(2iφ_j)]=K`. Tonks gives K=1.

* **Momentum matching [proved as kinematics].** A two-body process `(j1,j2)→(j3,j4)` carries momentum
  `(2π/m)(j3+j4−j1−j2)`. So *every* valley-converting process that conserves `sum j mod m` is exactly momentum-matched.
  Exact translation forces only this sum rule, and by Section 2 no exact symmetry forbids any such process near the
  parents.
* **Inventory (C4).** Number of channels, unordered pairs to unordered pairs with equal sum mod m:

  | m | channels | Δ=1 (4 distinct valleys) | Δ=3/2 ((j,j)↔(j',j'')) | Δ=2 ((j,j)↔(j+m/2,j+m/2)) |
  |---|---|---|---|---|
  | 3 | 3 | 0 | 3 | 0 |
  | 4 | 8 | 2 | 4 | 2 |
  | 5 | 15 | 5 | 10 | 0 |
  | 6 | 27 | 12 | 12 | 3 |
  | 8 | 64 | 36 | 24 | 4 |

  These channels grow like m³. They are charge-neutral, so they pin relative phases `θ_j−θ_j'`. At the Tonks point
  they are relevant (Δ=1, 3/2 < 2) and commensurate: **locking candidates**. They become irrelevant only for
  `K<Σn²/8`, that is K<1/2 for the Δ=1 channels, which needs strong longer-range repulsion. Dilute short-range
  hard-core bosons have K≈1.
* **Pure exchange** (`j3,j4=j2,j1`) is just `ρ_(j1)ρ_(j2)`. It gives a marginal `∂φ∂φ` term plus
  `cos 2(φ_(j1)−φ_(j2))`, with Δ=2K=2 at Tonks, commensurate exactly when the flavour densities are equal. Without
  number conservation (the microscopic parents lack U(1)), the zero-momentum pair creation `ψ†_jψ†_(−j)` has Δ=1/2 and
  single creation `ψ†_0` has Δ=1/4. Both are even stronger candidates.
* **What locking means.** Pinning the relative valley phases is a period-m density wave, which is residue order. So the
  locked phase of the valley picture *is* the frozen-label phase of the residue picture. The leading model K_m conserves
  every `N_a`, so by the dictionary it conserves all `ρ_s`. In valley language its hard-core and blockade constraints
  are strong valley-converting interactions of the same size as the direct ones (a contact interaction has a flat
  `V(q)`). The leading model therefore sits deep in the locked regime.
* **Contrast: residue-basis label exchange.** Swapping adjacent labels `(a,b)→(b,a)` sends the gap residue `r=b−a` to
  `−r` and shifts both neighbouring gaps by r. It needs two residue-changing moves `δ1≡r`, `δ2≡−r` (mod m). It
  conserves every `N_a` and `sum a`, but not the cyclic word. It plays the role of the spin exchange J of a U=∞-type
  (spin-incoherent) problem: it sets the label velocity. It competes with the label-diagonal energies `E(r)`. No class-C
  symmetry relates `E(r)` to `E(−r)`, because inversion keeps r fixed. If `J ≲ |E(r)−E(−r)|` and the Potts-like
  differences in `E(r)`, the word orders classically and adds no c. Only if J dominates, near an SU(m)-like point, would
  the label sector be SU(m)_1-like with c=m−1. There the `E(r)` anisotropies enter as marginal Cartan current-current
  terms, plus primaries at momenta set by the label density.
  Decoupled-flavour bosonization (above) is not valid when flavours are mutually hard-core. The spin-incoherent
  description replaces it, and the decisive quantity is the ratio of J to the label-diagonal terms. The
  [`exchange_order/`](../exchange_order) part computes that ratio.

## 4. Summary for the team

1. [proved] One-body residue motion ≡ valley splitting (DFT relation (1)). It can coexist with m degenerate valleys only
   through m−1 tuned cancellations.
2. [proved] On the exact parents, one-body detuning splits the N=1 valleys at first order and lifts the N-particle
   label degeneracy only at order N (numerically `~r^(2(N−1))`). Labels behave like a classical order parameter.
3. [proved] Near the parents, exact class-C symmetries protect at most 2 valleys, and `k→π/2−k` is not exact. Orbits of
   size 4 exist only in special common-axis chains such as `a(XX−YY)+cZZ+hZ`.
4. [heuristic] For m-valley degeneracy, counting gives bounded m with 14 parameters. Only structure, not symmetry, can
   beat it.
5. [heuristic] Commensurate two-body valley conversions are relevant (Δ=1, 3/2 at Tonks) and allowed by every exact
   symmetry. Their locking is the residue order. Mobile labels need residue-basis exchange J to beat the label-diagonal
   energies, which is the opposite of the parent hierarchy, where residue-conserving motion is leading.
