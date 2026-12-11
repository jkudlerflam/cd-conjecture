# The order-4 loophole: analytic part

> **Scope note after adversarial review ([../adversarial/REVIEW.md](../adversarial/REVIEW.md)):** the no-go below holds for translation-invariant (uniform-bond) jets. A period-2 nearest-neighbour jet (p2 = −1 on even bonds, 3 on odd bonds) does enlarge P4, but its ε⁶ operator has no hops of range ≥2 and so no residue labels; and a period-2 chain is in the c–d class only as d=4. Statements that an enlarged P4 would carry hops by 3 and 4 hold for uniform jets only.

Claude Opus 5.5 (analytic member of the agent team) for Sal Pace, 2026-12-11. Part of
[the order-4 loophole study](../README.md). Tags: **[proved]** means a complete argument is given here;
**[numerical]** means exact-coefficient series arithmetic on periodic rings, agreeing to ~1e-13 across rings and random
jet points; **[heuristic]** means not proved. The code here (`hier.py`, `tools.py`) is a fresh implementation of the
microscopic ring and the nested Schur series. It does not import `exchange_order/micro.py`. It uses the same parameter
names and reproduces `p4probe.txt`.

## Answer

**The loophole is closed. No nearest-neighbour jet that keeps the order-1 and order-2 operators on the blockade space
fixed can enlarge P4.** The order-4 operator on P2 (all gaps ≥ 3) is diagonal and pair-additive. It has exactly two
two-body penalties:

```
Π3 = (2/3) |X3|²,   X3 = p − (α² − αβ + β²)        (gap 3)
Π4 =       |X4|²,   X4 = p − (α² + β²)/2            (gap 4)
```

Here α and β are the order-1 creation amplitudes (α n_j b†_{j+1} + β b†_j n_{j+1}; default α=1, β=−1) and p is the
order-2 pair amplitude (default p=q). The order-2 gap-2 penalty is Π2 = |α−β|²/2. The algebraic identity

```
X3 − X4 = −(α − β)²/2,   so   |X3 − X4| = Π2
```

means Π3 and Π4 vanish together only if Π2 = 0. That would remove the order-2 constraint, so it leaves the branch.
In the default frame (α=1, β=−1) the formulas reduce to Π3 = (2/3)|p−3|² and Π4 = |p−1|². Tuning the q=1 penalty to
zero sets p=3 and switches on Π4 = 4: the result is exactly the q=3 branch, and the reverse also holds. Every
admissible tuning gives P4 = {gaps ≥ 4} (q=1 type), P4 = {gaps ≥ 3, gap ≠ 4} (q=3 type), or P4 = {gaps ≥ 5}
(generic p). None of them is all gaps ≥ 3. The result is quantitative: √(3Π3/2) + √Π4 ≥ Π2 = 2, so neither
"approximately enlarged" option exists either.

A second result explains the residue hop. Before the penalised gap is eliminated, the order-4/5/6 operator on P2
contains, for each g ∈ {3,4}, a rank-one dressed projector. Its leading part is the order-4 penalty. Its order-6 tail is
a one-body hop by g. On the q=1 branch X4=0, so the gap-4 projector loses its order-4 part, and what remains at ε⁶ is the
hop by 4: the K_4 kinetic term, with t=|d|²=1. On the q=3 branch X3=0, and the remainder is the hop by 3 with
t=(2/3)|c|²=128/3. **The residue hop by m is the ghost of the vanishing gap-m penalty.** A hypothetical enlarged P4,
with X3=X4=0, would therefore have hops by 3 and by 4 at ε⁶. Since gcd(3,4)=1, it would have **no residue labels at
all**, rather than mobile ones.

## 0. Setup and the admissible jet space

H(ε) = Σ ε^k H_k. H_0 = D1 (the blockade). Each order carries the 12 real NN bond parameters v, u (real) and t, p, f,
a, b (complex). P is the blockade space (no adjacent pair). P2 ⊂ P is the kernel of the order-2 operator, and P4 ⊂ P2
is the kernel of the order-4 operator. Write α = 1 + a1 and β = −1 + b1.

**Order-2 operator on P [proved].** Only order-1 and order-2 jets enter. The order-1 operator on P is P H_1 P, so
u1 = t1 = f1 = 0 is forced (5 real conditions). The other order-1 jets map P out of P. Second-order elimination
through Q (energy = number of adjacent pairs) gives the following.

* Single particle: diagonal −(|α|²+|β|²) and hop x→x+1 with amplitude −αβ̄. The counterterms u2 = |α|²+|β|²,
  t2 = αβ̄ cancel them. (The default values are 2 and −1.)
* Gap 2: the creation amplitude at the middle site is α+β and the intermediate energy is 2. This gives
  **Π2 = |α|²+|β|² − |α+β|²/2 = |α−β|²/2**. Gaps ≥ 3 get no two-body term from F.
* An order-1 pair jet p1 adds −|p1|²/3 to the gap-3 two-particle diagonal. The pair (1,2) between particles at 0 and 3
  costs 3 instead of the 1/2+1/2 counted in the one-body bookkeeping. This is an attraction on P2, so **p1 = 0**.
  `s2_p1.py` confirms −0.00333 at p1=0.1 and a negative eigenvalue [numerical].

"Orders 1–2 unchanged" therefore means u1=t1=f1=0, p1=0, |α−β|=2, and (u2, t2, f2) = (|α|²+|β|², αβ̄, 0). The free
real parameters at orders 1–2 are v1, (α, β) with |α−β|=2 (3 real), v2, p2, a2 and b2: 11 in all. Two directions are
gauge:

* The global U(1) rotates α, β by e^{iφ} and p by e^{2iφ}.
* The **symmetric direction a1 = b1 = s** is the order-ε part of the on-site rotation exp ε Σ(s b† − s̄ b), because
  [Σ s b†_j, D1] = −s Σ b†_j (n_{j−1}+n_{j+1}) [proved]. The earlier admissibility scan missed it because it did not
  refit u2, t2. It carries no new physics. X3 and X4 change along it only through the gauge shift of p
  (X4 = p − 1 − s², X3 = p − 3 − s²); X3 − X4 does not change.

## 1. The order-4 two-body operator on P2

### 1.1 Result

**Theorem 1.** Use any NN jets at orders 1–4 obeying §0, with one-body counterterms (u, t, f, scalar) at orders 2, 3, 4.
On P2 (all gaps ≥ 3, any N) the order-4 operator is, up to one-body terms,

`K4 = Π3 Σ_j n_j n_{j+3} + Π4 Σ_j n_j n_{j+4}`   (restricted to P2, so these count consecutive gaps)

with Π3 and Π4 as in the Answer. It has no off-diagonal two-body elements and no three-body terms.

* **[proved]** for the frustration-free representative and the leading-order minimisation (§1.2, `sym_min.py`).
* **[numerical]** for the actual hierarchy with general jets:
  * `check_penalty.py` uses random complex α, β, p and random v1, v2, a2, b2, v3, p3, a3, b3, at L=12 and 14, six
    points each. The deviation from the formula is ≤ 7e-14. Off-diagonal two-particle elements are ≤ 6e-15. Gaps 5
    and 6 give 0. Three-particle diagonals are pair-additive to 1.5e-13.
  * `check_ff.py` repeats the test on H_ff below.
  * The default probe values are reproduced: 8/3 at q=1 (gap 3) and 4 at q=3 (gap 4).
* **[numerical, with a partial argument]** No other jet at orders 1–4 enters. The direct order-4 jets act on one bond,
  hence on at most one particle of a gaps-≥3 configuration. Order-3 jets enter K4 only through B1†D⁻¹B3 and through
  P-internal A3 terms. For gaps ≥ 3, every Q-state one F step away from the configuration has its new particle adjacent
  to only one old particle, so those paths are one-body. The (u3, t3, f3) counterterms are fixed by K3 = 0. That their
  net two-body effect also vanishes is only checked numerically.

### 1.2 Derivation (why gap 3 at q=1 and gap 4 at q=3)

*Schur complement = constrained minimum [proved].* Suppose H ≥ 0 and is written in blocks (A, B†; B, C) with C > 0.
Then x†(A − B†C⁻¹B)x = min_y (x,y)† H (x,y). The nested static hierarchy equals the single Schur complement onto P2
(quotient property). So the diagonal element K4[S,S] is the ε⁴ coefficient of the minimum of ⟨ψ|H|ψ⟩, taken over all
ψ whose P2 components are fixed: 1 on S and 0 on every other P2 configuration.

*Frustration-free representative.* Take H_ff = Σ_bonds |v⟩⟨v|, with
v = |11⟩ + ε(β̄|01⟩ + ᾱ|10⟩) + ε² p̄|00⟩. Its orders 0–2 are exactly D1, F(α,β) and the order-2 terms of §0 with
the right counterterms. It differs from the real chain by:

* order-3 creation terms that map P out of P. These are one-body on gaps ≥ 3 by the locality remark in §1.1. For
  α+β ≠ 0 there is also a uniform creation piece, so in that case the agreement is numerical only;
* order-4 one-body and v4 terms. A v4 term acts only on Q and enters at order ≥ 6.

`check_ff.py` confirms that H_ff and the real chain have the same Π3 and Π4 [numerical].

For H_ff, ⟨ψ|H|ψ⟩ = Σ_T Σ_{11-bonds b of T} |r_{T,b}|², where for the bond b = (j, j+1)

`r_{T,b} = ψ(T) + ε[β ψ(T∖{j}) + α ψ(T∖{j+1})] + ε² p ψ(T∖{j,j+1})`.

A configuration T with a single adjacent pair can always satisfy its one constraint. **Energy comes only from
configurations with two or more adjacent bonds,** which get several inconsistent demands. Three kinds of amplitude
appear:

* Q amplitudes: free, cost O(1).
* R2 = P∖P2 amplitudes (a gap-2 pair): free, but they enter the constraints. They act as "relief" variables.
* P2 amplitudes: fixed.

* **Isolated particle at 0.** The string {0,1,2} gets two demands: ψ = −ε²αy and ψ = ε²(α² − p − βy), where
  y = ψ({0,2})/ε is the gap-2 relief amplitude. The choice y = (p−α²)/(α−β) satisfies both, so the cost is zero
  whenever α ≠ β. This holds for every p. It is why gaps ≥ 5 cost nothing.
* **Gap 3 (particles at 0, 3).** The relief configurations would be {0,2,3} and {1,3} ∪ {0}. These now contain an
  adjacent pair, so they are Q, not R2, and the relief is lost. Both particles' clouds meet in the fully occupied
  string T = {0,1,2,3}. It has three 11-bonds with demands ψ(T)/ε² = αβ (bond 0–1), α²+β²−p (bond 1–2) and αβ
  (bond 2–3). These use ψ({0,1,3}) = −εα and ψ({0,2,3}) = −εβ. The least-squares residual of three demands, two of
  them equal, is (2/3)|difference|², which gives **Π3 = (2/3)|p − (α² − αβ + β²)|²**. The factor 2/3 is this
  three-constraint variance.
* **Gap 4 (particles at 0, 4).** The two particles' inner strings {0,1,2,4} and {0,2,3,4} do not overlap. Their relief
  amplitude, however, is the **same** R2 configuration {0,2,4}. Particle 0 needs y = (p−α²)/(α−β). Particle 4 needs
  y = −(p−β²)/(α−β). One amplitude cannot satisfy both, and the residual is
  (1/4)|(p−α²)+(p−β²)|² = **|p − (α²+β²)/2|²**.
* **Gap ≥ 5.** The relief configurations are different, so there is no two-body term.

`sym_min.py` verifies the three minimisations and the identity symbolically [proved].

*Resonance values.* With α=1 and β=−1, the gap-3 coherent amplitude α² − αβ + β² is 3: it counts three F² routes,
each of weight 1. The gap-4 average (α²+β²)/2 is 1. So p=3 makes the 4-string consistent: q=3, gap 3 unpenalised.
And p=1 makes the two particles' relief demands agree: q=1, gap 4 unpenalised. These are the two resonant branches.
Their m is the unpenalised gap (see §2).

### 1.3 Corollary: no enlargement of P4

**Corollary 1 [proved, given Theorem 1].** On every jet satisfying §0, X3 − X4 = −(α−β)²/2 with |α−β| = 2. Hence:

1. Π3 = Π4 = 0 is impossible. Enlarging P4 to P2 costs 4 real conditions (X3 = X4 = 0), and they are inconsistent.
2. Π3 = 0 costs 2 real conditions (Re and Im of X3). It forces Π4 = |X3−X4|² = 4: the q=3 values. In the same way,
   Π4 = 0 forces Π3 = 8/3: the q=1 values. Starting from q=1, removing the gap-3 penalty puts the gap-4 penalty back.
   P4 changes from {gaps ≥ 4} to {gaps ≥ 3, ≠ 4} and does not grow.
3. Quantitatively, √(3Π3/2) + √Π4 ≥ 2. One penalty is always O(1) on the ε⁴ scale.
4. *ε-dependent jets [heuristic, consistent with the earlier study].* An ε-dependent detuning makes one X of order ε.
   With p = q + εα, the result is DERIVATION's α detuning. There ε²|X_m|² gives the known d|α|² D_m term in K6:
   |α|² D4 at q=1 and (2/3)|α|² D3 at q=3, the coefficients of DERIVATION eq. (4). The other X stays at modulus 2.
   Relaxing "orders 1–2 unchanged" to "P2 unchanged", i.e. allowing any |α−β| ≠ 0, changes nothing:
   |X3−X4| = Π2 > 0.

So within the stated class, the loophole of the mobile-labels review is empty. The previous study's admissibility rule
(P4 fixed) loses no generality, apart from the exchange q=1 ↔ q=3 and the shrink to gaps ≥ 5.

## 2. The ghost structure: where the hop by m comes from

These are level-K data: the operator on P2, before the penalised gap is eliminated. They come from `dressed.py`
(L=14, α=1, β=−1, five values of p including a complex one) and `k6route.py` (L=14, default jets, two-particle
rows) [numerical]:

| quantity | gap 3 | gap 4 |
|---|---|---|
| K4 diagonal on {x,x+g} | (2/3)\|X3\|² | \|X4\|² |
| K5: {x} → {x,x+g} (opposite sign for {x−g,x}) | (2/3) X̄3 c,  c = 3p−1 | X̄4 d,  d = (6p−p²−1)/4 |
| K6 one-body hop by g | −(2/3)\|c\|² | −\|d\|² |

For each g these three entries are the expansion of one rank-one dressed projector,

`w_g |ξ_g⟩⟨ξ_g|,   ξ_g = X̄_g |x,x+g⟩ + ε c̄_g (|x⟩ − |x+g⟩) + …`,

with w_3 = 2/3, c_3 = c, w_4 = 1 and c_4 = d. All five p values fit, including p = 0.5+0.5i. The agreement is ≤ 2e-15 for K5, ≤ 7e-14 for K4, and 3e-9 for the
K6 hops (set by the 8-decimal rounding in the output). The table
entries follow from this form:

* Eliminating a penalised gap (X_g ≠ 0) at second order, −K5 K4⁻¹ K5, cancels its hop by g exactly, because
  |K5|²/K4 = w_g|c_g|².
* A resonant gap (X_g = 0) keeps the ε² tail w_g|c_g|² (|x⟩−|x+g⟩)(⟨x|−⟨x+g|). That is the coarse Laplacian hop
  t L_graph of DERIVATION eq. (1).
* At q=1: t = |d(1)|² = 1 with m = 4.
* At q=3: t = (2/3)|c(3)|² = (2/3)·64 = 128/3 with m = 3. Both are the known values of t.
* Adding X_m = εα gives exactly DERIVATION eq. (5), h_α = |v⟩⟨v| with g ∝ α. This is a consistency check.

This is the analytic content behind "q=1 ↔ m=4, q=3 ↔ m=3". It also says what an enlarged P4 would have done: both
tails would survive, giving hops by 3 **and** by 4 at ε⁶.

## 3. Kinematics on gaps ≥ 3 and order counting (task 2)

**Passing [proved, kinematics].** On a ring with all gaps ≥ d, a single hop x → x+r jumps a neighbour at x+g
(d ≤ g < r) only if the landing gap r−g ≥ d. So passing needs **r ≥ 2d**, and jumping k particles needs r ≥ (k+1)d.
Correlated moves in which no particle jumps keep the cyclic order. This gives:

* d=3 (P2, or a hypothetical enlarged P4): r ≥ 6;
* q=1 P4 (d=4): r ≥ 8;
* q=3 P4: r ≥ 6 over a gap-3 neighbour.

**Label exchange without passing [proved, kinematics].** For {x, x+g} → {x+δ1, x+g+δ2}, every N_a is conserved with
swapped residues iff δ1 ≡ g and δ2 ≡ −g (mod m). The smallest total displacement |δ1|+|δ2| is:

| m | allowed gaps | minimal exchanges (displacement) |
|---|---|---|
| 4 | ≥ 4 (q=1 P4) | 5 ↔ 7 via (1,3) or (−3,−1): 4. This is the ε⁸ process of EXCHANGE.md |
| 4 | ≥ 3 (hypothetical) | 5 ↔ 3 via (1,−1): 2 |
| 3 | 3, 5, 6, … (q=3 P4) | 5 ↔ 7 via (−1,1): 2. 4 ↔ 5 is excluded because gap 4 is penalised |
| 3 | ≥ 3 (hypothetical) | the same, 2 |

**Order counting.**

* **N-parity [proved; EXCHANGE §2 argument].** Suppose the order-k jets have N-parity (−1)^k. This holds for α, β, p
  and the default counterterms. Then every order-k effective coefficient, at every level of the hierarchy, has
  N-parity (−1)^k. So **N-conserving processes, including exchange and passing, occur only at even orders.**
  N-changing ones occur only at odd orders. Jets that break this grading (v3, p5, Re α, …) produce only one-body ε⁷
  hops in EXCHANGE.md.
* **[numerical, L=14, `k6route.py`]** The level-K ε⁶ operator on P2 (all gaps ≥ 3, the penalised gap still present)
  has two-particle elements that are all single-particle moves: hops by ±1, ±3, ±4 with the other particle fixed.
  This holds on both branches for gaps 3–7. **There is no two-particle correlated move at ε⁶, so no ε⁶ exchange, even
  on the full gaps ≥ 3 space.** The longest ε⁶ hop has range 4 < 6, so there is no geometric passing at ε⁶ either.
  Unlike geometric passing, exchange is not excluded by kinematics at displacement 2. Its absence here is the numerical
  fact above.
* **Lowest possible order [numerical + parity].** On P2, and so also on any P4 ⊂ P2, label exchange can first appear
  at ε⁸: the next even order. On the real branches it does, with amplitude −t (EXCHANGE.md). ε⁶ is excluded by the
  level-K data. ε⁷ is excluded for grading-respecting jets by parity, and in EXCHANGE.md's scans for grading-breaking
  jets.
* **Residue conservation** is not a symmetry; it is broken at ε⁸. **Inversion** (x → −x, with α ↔ −β) maps the two
  exchange orientations into each other but does not forbid them. No symmetry forbids exchange at ε⁸. Parity is the
  only grading that matters, and it forbids only odd orders.

## 4. What enlargement would have done (task 3) [heuristic: a counterfactual, since Corollary 1 excludes it]

If X3 = X4 = 0 could be reached on P2 = gaps ≥ 3:

* The order-5 operator would contain no creation at distance 3 or 4. On P2 these K5 elements are proportional to X̄3
  and X̄4 (§2), and they are the only K5 elements on two-particle rows (`k6route.py`). So K5 would vanish on the
  one- and two-particle rows.
* The ε⁶ operator would contain one-body hops by 3 (t3 = (2/3)|c|²) and by 4 (t4 = |d|²) together, plus diagonal
  potentials. With gcd(3,4) = 1 a particle reaches every residue. **Residue labels would not be conserved even at the
  leading order.** The result is one-component single-particle motion (valley structure set by
  e(k) = −2t3 cos 3k − 2t4 cos 4k), not mobile labels. The m-fold valley degeneracy that defines the labels would be
  absent (Lemma 1 of the mobile-labels ANALYTIC.md).
* Since X3 − X4 ≠ 0, the real outcome of any attempt is one of the two standard branches. The leading model on it is
  K_m with t, as in DERIVATION.

## 5. Theorem (task 4)

**Theorem 2.** Take a nearest-neighbour qubit ring H(ε) = Σ ε^k H_k with H_0 = D1. Fix the order-1 and order-2
operators on the blockade space to those of the q=1 or q=3 branch, allowing one-body counterterms. Then:

* **(a) [proved, given Theorem 1 (§1.1, [proved] + [numerical])].** The order-4 kernel P4 is never all gaps ≥ 3.
  Generically it is gaps ≥ 5. On the codimension-2 (real) loci X4=0 or X3=0 it is the q=1 or q=3 space, and these
  loci are disjoint.
* **(b) [numerical + parity].** On these branches no N_a-conserving two-particle label exchange occurs before ε⁸. The
  hop by m is the ε² tail of the unpenalised gap-m projector.

The order-4 route to mobile labels therefore does not exist for this class of microscopic chains. **No ε⁶ exchange
process exists to identify.**

## 6. Uncertainties

* Theorem 1 is fully proved only for the frustration-free representative with α = −β (up to gauge). For general
  admissible jets it is verified numerically: 24 random points (12 in `check_penalty.py`, 12 in `check_ff.py`) at L=12
  and 14, deviation ≤ 7e-14. A symbolic proof that order-3 counterterms never leave a two-body remainder is not
  written. Since the formula is quadratic in jets of bounded degree, generic-point agreement is strong evidence but not
  a proof.
* The jets considered are nearest-neighbour qubit bonds. Longer-range bonds at order 2 could add a direct gap-3 or
  gap-4 two-body term at order 4 and evade the identity. That lies outside the question.
* The ghost-structure coefficients c = 3p−1 and d = (6p−p²−1)/4 are fitted at α=1, β=−1 (five p values, exact to the
  printed precision). Their general (α, β) form was not derived.
* The level-K "no ε⁶ correlated move" statement uses two-particle rows, gaps 3–7, L=14. Three-particle correlated ε⁶
  moves were not scanned at level K. EXCHANGE.md found none on P4 for any N.

## Files

* `hier.py`, `tools.py`: independent ring, nested formal Schur hierarchy, one-body counterterm fits.
* `sym_min.py` → `sym_min.txt`: symbolic minimisations of §1.2 and the identity X3−X4 = −(α−β)²/2.
* `check_penalty.py` → `check_penalty_L{12,14}.{txt,json}`: Theorem 1 at random admissible jets (≈1 min and 3 min).
* `check_ff.py` → `check_ff.txt`: the frustration-free representative.
* `s2_p1.py` → `s2_p1.txt`: p1 produces a gap-3 attraction at order 2.
* `k6route.py` → `k6route_L14.{txt,json}`: level-K order-5/6 two-particle elements (≈5 min).
* `dressed.py` → `dressed_L14.txt`: the rank-one dressed-projector coefficients versus p (≈12 min).

Run with `OMP_NUM_THREADS=1` on a shared machine.
