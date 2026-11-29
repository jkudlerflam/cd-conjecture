# Physical bond, frozen cells and the full leading Fock coefficient

November 29, 2026. **[Proved and independently checked.]** The seven
physical states are `L0,L1,R0,R1,W,A,B`. Site dimension counts all
three heads. Translation repeats one Hermitian bond on neighbouring
sites. Each row below gives a two-site matrix unit and its coefficient.
Add its adjoint. A zero coefficient removes the transition.

| Input | Output | Physical coefficient |
|---|---|---|
| W R_b | L_b W | −q_W for b=0,1 |
| A R_b | L_b A | −w (−1)^b for b=0,1 |
| B R_b | L_b B | −w for b=0,1 |
| W W | A B | λ p |
| W W | B A | λ q |
| A R1 | B R0 | g r |
| L1 A | L0 B | g l |
| L0 L1 | L1 L0 | t_LL |
| R0 R1 | R1 R0 | t_RR |
| R0 L1 | R1 L0 | t_RL |

The largest family in this table has 13 Hermitian transition supports.
The two finite examples below each use 10. Let P_L and P_R sum the
two bit projectors of the indicated orientation and P_exc=P_A+P_B.
Per site the strong diagonal part is ν P_head+Δ P_exc. Optional weak
diagonals are h_L P_L1+h_R P_R1+h_Q Q/2, where the charges in the
basis above are `0,2,0,2,0,−1,+1`. Distribute onsite terms equally
to adjacent bonds. Optional two-site diagonal terms are

    K P_L ⊗ P_R
    −b_0 (I−P_L) ⊗ P_W − b_n P_W ⊗ (I−P_R)
    +b_A P_L ⊗ P_exc.

The first vacuum bias gives a left endpoint energy −b₀. The second
gives a right endpoint energy −bₙ. A nonzero b_A assigns energy b_A
to charged clock positions j>0. Each vacuum bias needs five two-site
projectors in the displayed matrix-unit convention, with the WW
projector shared if both are present. The active term needs four.
The named finite seeds set all these diagonals, including K, to zero.
The optional physical terms and the full 49-by-49 matrix are in
[bond.py](bond.py).

Every transition preserves total charge, number of heads, each forbidden
LR indicator, and each frozen boundary
`B_i=(not L)_i (not R)_(i+1)`. Walks can only move a head across one
bit inside its L*H R* word. Each of the other rules preserves the
orientation at both sites. Exhausting the two adjacent neighbours for
all directed transitions checks 1,274 contexts. A live cell of n bits
has words

    L_b0 ... L_b(j−1) H R_bj ... R_b(n−1),   j=0,...,n.

The W ground clock v gives an orthonormal code with one vector for each
of the 2ⁿ bit words. Its unperturbed energy is e_W before adding ν.
The charged clock uses a=Δ−e_W. A vacancy, express state and external
logical control are unnecessary for this mapping.

After multiplying the A word by the parity of its crossed bits, both
charged species have the same real clock H. With the optional active
shift, H has diagonal a+b_A 1_{j>0} and nearest entries −w.
The physical right conversion on bit i becomes an annihilation at
clock position i. The left conversion on the same bit is at position
i+1, where A has crossed the occupied bit, and contributes the opposite
sign. In the ordered payload CAR basis the two insertions therefore use

    D_i = r P_i − l P_(i+1).

For a pair of cells with a positive charged excitation gap, set

    R=(H⊗I+I⊗H)⁻¹,   u=R |n,0>,
    U_i=(D_i⊗I)u,    V_i=(I⊗D_i)u.

Here U and V have these vectors as columns. The common physical unit
is τ=λ²g²|v_n v_0|². Write A=U†RU, B=V†RV. At order λ²g² the
physical pair coefficient divided by τ is the Fock lift of the matrix
below plus its indicated scalar:

    [[(|q|²−|p|²)A,       2 conjugate(p) q U† R V],
     [        adjoint,   −(|q|²−|p|²)B           ]],
    scalar = −|q|² Tr A − |p|² Tr B.

The two same-cell contraction orders use `f_i f_j†=δ_ij−f_j† f_i`.
Swapping the two charged species exchanges the particle and hole
orders. Their normal-ordered difference has the factor `|q|²−|p|²`.
The two cross-cell time orders give the hopping shown above. Lower
orders in g contribute a scalar at order zero and vanish at order one.
The argument acts on every occupation. The [independent literal
enumeration](audit/clock_variant_checks.json) agrees through n=2 with
complex rung and port amplitudes and maximum entry error below 6e−17.
Higher orders generate interactions.

A W-only bias changes v and e_W. Compensating Δ to preserve a leaves
the normalized carrier coefficient fixed, while its physical energy
unit and projected readouts change. For diagonal and nearest-bit
backgrounds the full code gives

    (M_phys)_ii = h_Q + h_R + (h_L−h_R) sum_(j>i)|v_j|²,
    (M_phys)_(i,i+1) = t_LL sum_(j≥i+2)|v_j|² + t_RR sum_(j≤i)|v_j|².

For a direct intercell RL exchange the only new hopping is at
`(n−1,0)`, with physical coefficient
`t_RL (1−|v_n|²)(1−|v_0|²)`. The two bits are consecutive in physical
payload order. Thus the JW nearest-hop sign gives the same expression
on the full code. For a ring use the appropriate fermion-parity sector
at its seam. A complex direct edge and a charged port are distinct
transfer paths. Their relative phase can change the dispersion.
In the absence of another intercell path, rephasing the sole port
only shifts k. The corresponding cell-charge rotation and the local
flux for a second conversion are derived in the [audit](audit/README.md).

An imbalance of the port magnitudes is a physical change even if both
carriers stay equal. For n=1, a=2,w=1,r=1,l=0,p=1,q=2i, the normalized
bulk onsite is exactly −1/12 and the hopping is 67i/3456. An arbitrary
phase or endpoint bias does not justify importing equal-port onsite
cancellation to this case.

## Physical cost of the two finite choices

The comparison below removes a common positive scale, uses L0 and R0
as zero onsite energy, and uses no telescoping bond term. Each complex
transition counts once together with its adjoint. Real and imaginary
Hermitian quadratures are also reported when a nearly real amplitude
could hide a hierarchy.

| Choice | Nonzero transitions and onsite projectors | Weak controls and normalized ratios |
|---|---|---|
| November 28 n=2 chiral seed | 11 Hermitian transitions or 22 directed units; 5 onsite projectors; optional K penalty | Four real weak controls. Weak quadrature spread about 133.54 |
| Direct RL n=2 seed | 10 Hermitian transitions or 20 directed units; 5 onsite projectors; K=0 | Uniform charge field and one complex swap, three real weak controls. Ratios 8:1:1 in the charge-generator basis, or 16:1 with the two half-charge head fields displayed |
| Tuned two-rung n=4 | 10 Hermitian transitions or 20 directed units; 3 onsite projectors; K=0 | No payload backgrounds. The left conversion has two real quadratures relative to the right conversion. The conversion-only modulus spread is 119.2 and its real-quadrature spread is 256 |

In the n=2 family, allowing the matched W/A/B walk, ν, Δ, g, λ and
the three weak coefficients to vary gives eight real parameters,
seven modulo a common positive scale. In the n=4 family one may vary
q_W, w, ν, Δ, g, λ and the two real components of l with r fixed to 1,
also eight real parameters before fixing the scale. The chosen tuples
tie several of these values. The actual total coefficient spread also
depends on g and λ. For the explicit finite **selection** witnesses
in [selector_checks.json](selector_checks.json) the complete real
quadrature spreads are about 7.2e7 at n=2 and 1.58e3 at n=4. They
combine fields on the same bare onsite projector before taking ratios.
No all-scale spectral accuracy is established for these witness couplings.
