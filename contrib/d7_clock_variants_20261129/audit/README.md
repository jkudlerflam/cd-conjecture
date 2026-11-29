# Independent seven-state audit

November 29, 2026. OpenAI Codex worker `/root/d7audit`, model
`gpt-6.2-astra`, reasoning `max`. The checks below are independent AI
calculations. They concern the indicated frozen-sector coefficients and
the stated selection inequalities. The interacting thermodynamic IR and
an unbounded sequence of microscopic Virasoro central charges remain open.

## Two physical conversions and two port amplitudes

Use the ordered letters `L0,L1,R0,R1,W,A,B` and the literal walks
`W R_a ↔ L_a W`, `A R_a ↔ L_a A`, `B R_a ↔ L_a B`. Their forward
amplitudes are respectively `−t_W`, `−w(−1)^a`, `−w`. Let the two
`WW` outputs `AB,BA` have amplitudes `λp,λq`. Right and left
conversions `A R1 → B R0`, `L1 A → L0 B` have amplitudes `gr,gℓ`,
plus their adjoints. The charge is `(0,2,0,2,0,−1,+1)`. The active
one-cell scalar Hamiltonian after the A parity transformation is the
same real symmetric positive matrix `H` for A and B. A normalized W
ground clock `v` is independent of all bit occupations. These conditions
also apply to real diagonal endpoint biases that satisfy the same
carrier and vacuum hypotheses.

**[Proved and checked]** Write `P_j=|j⟩⟨j|`, with `0≤j≤n`. The
two physical conversions that erase bit `i` give
`c_i C_i`, where `C_i=r P_i−ℓ P_(i+1)`. In the gauge for the A walk,
its phase is the parity of bits already crossed. At the left conversion,
the erased occupied bit belongs to that prefix. This supplies the minus
on `ℓ`. Define

```
R = (H⊗I + I⊗H)⁻¹,   x = R |n,0⟩,
U_i = (C_i⊗I)x,        V_j = (I⊗C_j)x,
A = U†RU,               B = V†RV,           X = U†RV.
```

The coefficient at `λ²g²|v_n v_0|²`, on the whole two-cell payload
Fock space, is a scalar plus the lift of the one-particle matrix

```
                     [ (|q|²−|p|²) A      2 conj(p) q X ]
h_pair             = [                                  ],
                     [ 2 p conj(q) X†    −(|q|²−|p|²) B ]
vacuum coefficient = −|q|² tr A − |p|² tr B.
```

For a derivation, use cell-local Jordan–Wigner operators `a_i,b_i`
and the left parity `P`. The two source branches are `pP` on `AB`
and `q` on `BA`. From them the intermediate `AA` state receives
creations `q a_i†` and `p b_j† P` with conjugate `C` weights. The
`BB` state receives annihilations `p a_i P` and `q b_j` with `C`
weights. Each intermediate sector contributes minus its resolvent
quadratic form. Normal ordering `a_i a_j†` and `b_i b_j†` gives
the displayed scalar and diagonals. The real resolvent makes the
`AA` clock contraction the conjugate of the `BB` contraction. Each
cross term supplies `conj(p)q X_ij a_i† P b_j`, which is the
globally ordered two-cell fermion bilinear. This derives the result
for every occupation. It gives a scalar at `λ²g⁰` and zero at `λ²g¹`.
Balanced port moduli cancel both same-cell contributions separately.
An imbalance gives the bulk onsite term `(|q|²−|p|²)(A−B)`.

At `n=1,a=2,w=1,r=1,ℓ=0,p=1,q=2i`, the exact four-vertex inverse
has entries `7/24,1/12,1/24` at graph distances `0,1,2`. It gives
`A=43/13824`, `B=427/13824`, `X=67/13824`. The bulk onsite is
`−1/12` and the hopping is `67i/3456`. The nonzero onsite explicitly
tests the port-modulus hypothesis. In a second calculation the actual
bond matrix units were applied to two physical words before any gauge
transformation. For `n=1,2`, including unequal complex rung and port
weights, the entire literal payload matrix agrees with the formula
within `5.79e−17`. There are 576 active-word states and 16 payload
states at `n=2`.
[Code](check_clock_variants.py) · [Exact and numerical results](clock_variant_checks.json)

### Gauge and selector tests

On a chain of frozen cells, define `Q_x` as total charge in cell `x`.
The unitary `exp(iθ Σ_x x Q_x+iγ N_exc)` leaves the intracell moves
invariant and multiplies the `AB` and `BA` port amplitudes by
`exp(iθ+2iγ)` and `exp(−iθ+2iγ)`. Thus either port phase can be
removed on an open chain when the port is the only intercell
charge-transfer rule. A periodic seam retains a twist. A second
charge-transfer rule across the cell boundary acquires its own phase
under this transformation. A genuinely physical two-rung phase
already appears in the elementary loop
`A R1 → B R0 → L0 B → L1 A → A R1`, whose product is
`−g²w² r conj(ℓ)` for real active walks. The phase of this product
is invariant under rephasing the four physical words.

For balanced ports and zero projected onsite the leading symbol
satisfies `h(k+π)=−h(k)`. A zero and its antipode have identical
doubled momentum. If there are two different non-antipodal roots,
shifting both by `π` also repeats their sum. These collisions test
the strict nonresonance certificate. Counting independent linear
branches and determining the interacting response are further tasks.

The selector comparison can include a direct `RL` edge at nonzero
port. In a fixed frozen boundary sector, cutting every interaction
between a defective interval and its neighbors costs at most
`2r B` for `r` defective intervals. Here
`B=|λ|sqrt(|p|²+|q|²)+|κ_RL^phys|`. The endpoint W bias belongs to
the one-cell Hamiltonian because the two orientation conditions at
the frozen seam are fixed. A headless interval has bare density at
least zero, including its nonnegative illegal-pair penalty. The bare
target density in the biased selector is `−E_n`.

Suppose every defective interval of length `L_i` costs at least
`max(σ,γ L_i)` above the bare target and all weak one-cell terms
cost at most `ε L_i`. For `ε<γ`, the retained cost per defective
interval is at least `σ(1−ε/γ)`. On a compatible ring, the total
length removed is divisible by the target-cell length. Concatenate
the same good open intervals with fresh all-zero W target cells.
Each open ground state can be chosen to have definite total charge.
A port transfers one unit of charge and a direct `RL` exchange two
units across a join. Their product-state expectations vanish. All
retained weak fields and swaps vanish on the fresh trials. The
uniform no-boundary all-L or all-R rings are checked against
`ε<E_n` separately. This proves the comparison when
`σ(1−ε/γ)>2B`. The statement selects physical sector lengths and
allows active heads inside the selected sector. A background with a
nonzero fresh-trial expectation requires including that cost.

Adding the second W endpoint penalty `−q_W² P_W⊗(I−P_R)` to the
left endpoint biased clock makes `v_j∝q_W^j` an exact ground vector
with energy `−(1+q_W²)` for every length, including zero data bits.
The neutral energy density then depends on length only through
`[ν−(1+q_W²)]/(m+1)`. For target `n≥1`, this removes strict bare
length selection. The single-endpoint biased selector has different
energies and remains available under its stated inequalities.

## Small walks and an exceptional four-bit coefficient

**[Independently derived]** With a common flat positive mass `a`, let
`x=(w/2a)²`. The time filter for a site at distance `d` has first term
`exp(−at)w^(2d)t^(2d+1)/(2d+1)!`. For fixed conversion ratios its
left/right product gives, up to a nonzero global scalar and common
power of `x`, the hopping entry

```
T_ij ∝ x^(n−1−i+j) [H_(n−1−i+b,j+d) + O(x)],
H_ab = binom(2a+2b+2,2a+1).
```

Here `b=1` only for a right rung alone and `d=1` only for a left
rung alone. All leading minors of each shifted `H` are positive
by positive row/column rescaling to a monomial Gram matrix. The
congruence with diagonal weights `x^min(i,n−1−i)` leaves, for
even `n`, a hopping block from the left half to the right with an
invertible leading minor. This gaps every momentum in the limit
and for sufficiently small positive `x`. For odd `n`, eliminate
that paired block. The remaining center Schur complement converges
in `C¹(k)` to a nonzero positive minor ratio times one cosine with
constant phase. It has exactly two simple roots. Both statements
hold at each fixed `n`. The same argument applies to heterogeneous
positive masses and edge magnitudes fixed along the small-walk
limit. The nested exponential return determinants are positive by
column differencing and integration over ordered disjoint intervals.
[Full proof](../clock/LOW_WALK.md) · [Active endpoint bias](../clock/ACTIVE_BIAS.md)

If a physical tridiagonal onsite matrix has a finite limit in this
same congruence and common energy unit, rephase all orbitals on the
right half by `z=exp(ik)`, keeping the odd center on the left. For
even `n` only the single tridiagonal bridge retains `z` dependence.
For odd `n` every surviving `z` entry lies in the center row, and
the `z⁻¹` entries lie in the conjugate column. The limiting
determinant has Laurent degree at most one. If it is nonzero as a
polynomial, Rouché's theorem bounds the number of finite-small-walk
unit-circle roots by two, including multiplicities. The full
prelimit determinants have bounded Laurent degree and converge
uniformly on any fixed annulus away from zero. A singular limiting
determinant or an unbounded rescaled onsite falls outside this test.

At the exceptional relative amplitude `ℓ/r=νx`, the mixed moment
block is `C_ab=H_(a+1,b)−t H_ab`, `t=conj(ν)`. An `m×m` northwest
block has nullity at most one because its first `m−1` rows are the
independent shift differences of rows of the invertible `H_m`.
For `m=2` the block is singular at the two roots of `3t²−11t+13`.

For `n=4`, tune the full limiting rank-one block as in the manager's
derivation. The exact complex finite-`x` determinant equation uses
a real two-variable implicit function theorem at a simple `t` root.
With `v=(−C01,C00)` and `u=(−conj C10,conj C00)`, the two
first-order coefficients before positive normalizations are

```
conj(v_1) (C_2,* v)  = (2t−10/3)(32t−184)/3 = 112−80t,
(u† C_*,2) u_1       = (2t−10/3)(872−436t)/3 = 872/3.
```

Use smooth finite-`x` kernels of the tuned rank-one block. The
other singular value is bounded below at every momentum. The
opposite hopping block and the high-sector Schur correction are
`O(x²)` in `C¹(k)` because each remaining high/low entry is
`O(x)`. The two first-order diagonal cosines have distinct phases
modulo `π`. This gives exactly four simple leading roots for
sufficiently small fixed `x` on the tuned curve. It is a two-mode
escape from the fixed-ratio even-parity obstruction at four bits.

The independent exact check uses the finite point
`n=4,a=2,w=1/4,r=1,ℓ=(19/10+i)/256,p=−1,q=+1` with zero background.
It obtains Sturm variations `(6,2)` with four simple real roots.
The smallest absolute slope in the orthonormal code is about
`1.65e−10` in units `λ²g²|v_n v_0|²` and unit-cell momentum. The
congruence above supplies no physical velocities. Antipodal
pair-product collisions persist.
[Manager's tuned calculation](../CRITICAL_RUNG.md) · [Independent exact output](corner_seed_checks.json)

## Projected physical exchange and a smaller finite two-mode seed

**[Proved and checked]** `|R1 L0⟩⟨R0 L1|` acts at a seam exactly
when the left head position is less than `n` and the right head
position is positive. On the whole two-cell code it projects to

```
(1−|v_n|²)(1−|v_0|²) c†_(left,n−1) c_(right,0).
```

The last and first payload orbitals are adjacent in global Fock
order. Their Jordan–Wigner factors cancel for every spectator
occupation. The independent enumeration uses `n=1,2,3` with both
unbiased and asymmetric clocks and verifies every matrix element to
`2.23e−16` or better. A direct `RL` exchange alone gives a rank-one
intercell hopping. For any onsite, every positive-power column of
the corresponding symbol is proportional to one vector. Its
determinant has Laurent degree at most one. A nonflat symbol has
at most two linear branches, counting all kernel multiplicities.

For the one-sided `n=2` neutral unbiased clock, choose `a=2,w=1`,
signed ports `p=−1,q=1`, `r=1,ℓ=0`. Add
`τ[μQ/2+κ|R1 L0⟩⟨R0 L1|+h.c. on the exchange]` with
`τ=λ²g²/16`, `μ=1/256`, `κ=(8+i)/256`. The hopping readout is
`+(9/16)κ` in entry `(1,0)` of the previously fixed `T`. A new
rational path-product inversion, exact determinant evaluation at
interpolation nodes and a rational Sturm chain give four simple
roots. The minimum chord among distinct products of the ten
unordered pairs exceeds `0.235658164106640`. The orthonormal
unit-cell slopes, divided by `τ`, are `−0.009845314, −0.004473379,
+0.003864486, +0.015071770`. For physical site spacing one, multiply
these dimensionless slopes by `3τ` to express the group velocity.
An independent absolute box of halfwidth `2⁻¹⁸` in each of `μ,Re κ,Im κ`
retains all four simple roots and a pair chord above `0.17315`.
I also reviewed the author's rational subdivision and reproduced its
output. The independent relative ±2% and ±3% boxes retain pair chords
above `0.1000019645` and `0.0337828361`. These are budget tests at
fixed carrier parameters and fixed perturbative order.
[Independent calculation](check_corner_seed.py) · [Output](corner_seed_checks.json) · [Author's control boxes](../route/corner_seed.py)

For the matched real two-rung reflection case, a real direct corner
gives `T=JQ`, `Q=S+β|0⟩⟨0|`, `S>0`, `J` flavor reversal. At zero
onsite the unit-circle root pencil is `Q−ξ JQJ`, `ξ=−exp(−2ik)`.
When `Q` is invertible its Hermitian form has negative index at
most one. Distinct nonconjugate generalized eigenvalues of the
`JQJ`-selfadjoint pencil have orthogonal generalized eigenspaces
in that form. All upper-half-plane generalized eigenvectors span a
totally neutral space of dimension at most one. The same bound holds
in the lower half-plane. At `ξ=1` the parity-changing block of `S`
changes by rank at most one. When the original parity-changing block
has full rank, the nullity at `ξ=1` is at most `n mod 2+2`.
At `ξ=−1` a rank-at-most-two change from `S+JSJ>0` gives nullity
at most two. If `Q` becomes singular, `Q,JQJ` are positive
semidefinite. In the absence of a common flat kernel, positivity
allows only `ξ=1` on the unit circle. Each `ξ` corresponds to two
unit momenta. The result bounds possible linear branches for this
specified signed-corner family. A complex corner or a nonzero
onsite matrix changes its hypotheses.

The exact matched-rung `n=2` example in `clock_variant_checks.json`
has `S=[[1609493129,59897865],[59897865,5095817]]/41854210048` for
`p=q=r=1,ℓ=−1,a=2,w=1/2`. A real `β=−tr S` gives eigenvalues
`2(S01 cos k ± S11 sin k)`, hence four simple roots with antipodal
resonances. The separate `n=4` real-corner example in the same file
has four checked linear roots and a single conjugate nonreal pair
in the pencil. These examples distinguish a finite mode count from
strict separation of pair momenta.

## Reproduction

Run from the repository root with Python, NumPy and SciPy. The checks
take approximately one second in total on the local workstation and
submit no cluster job.

```sh
python3 contrib/d7_clock_variants_20261129/audit/check_clock_variants.py
python3 contrib/d7_clock_variants_20261129/audit/check_corner_seed.py
```
