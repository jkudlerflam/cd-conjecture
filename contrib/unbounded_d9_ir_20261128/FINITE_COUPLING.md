# A sharpened finite-order coupling budget for the actual L1 readout

2026-11-28. **[Proved local bounds; independently derived and audited by
the Team C workers.]** The microscopic Hamiltonian is unchanged. This note
collects the new bound into the earlier local normal form; it does not
eliminate its residual auxiliary coupling at all scales.

## New mixed readout bound

Fix finite n>=1, 0<q<=1/4, w<=1/2, Delta=3, D>0 and
|g|,|t_d|<=1/4 in the modified frozen nine-state family. The actual
readout is h_L=lambda^2 chi, with chi>=0. Use the selected biased-clock
ground vector v and zeta=|v_0 v_n|^2. The charged-pair gap can be bounded
by G=3 and the clock gap by delta=1/2, as in the prior local construction.

Define

    B_i = [n-i+q^2/(1-q^2)]/(1-q^2),   i=0,...,n-1,
    B_sum = n(n+1)/(2(1-q^2)) + n q^2/(1-q^2)^2.

The clock-current derivation in the accompanying channel/auditor notes
gives a relative endpoint bound. If R is the local zero-port excited-state
inverse, F=chi sum N_L1 and V is a two-cell port, then

    ||V R F P|| <= sqrt(2 zeta) |chi| B_sum.         (1)

This holds on the entire two-cell logical code, not only on a fixed
particle sector. On a bit column the multiplier of the charged source is

    chi [sum_i b_left,i f_i(n)+sum_i b_right,i f_i(0)],
    f_i(j)=(R_v D_i v)_j/v_j.

Here f_i(n)>=0, f_i(0)<=0, and |f_i(0)|,|f_i(n)|<=B_i. The two sums
have opposite signs, so their absolute difference is at most B_sum,
not 2 B_sum. Different bit words have orthogonal charged targets and the
two port species give the source norm sqrt(2 zeta). Finite g acts only in
the charged block and does not alter this W-clock source calculation.

In the Hermitian fourth-order convention of the prior
[coefficient formula](../markerless_uniform_matching_20261118/COEFFICIENTS.md),
the complete two-cell mixed field-port operator therefore obeys

    B_mix_sharp = 8n |chi| zeta/G^2
                  +4 zeta |chi| B_sum/G.           (2)

The term PV R F R VP has bound 4n|chi|zeta/G^2, as does the folded
normalization anticommutator. Each of the remaining conjugate terms has
bound 2zeta|chi|B_sum/G by (1). This accounts for all four mixed terms.
In particular no source-distortion or field-dependent denominator term
has been absorbed into an arbitrary chemical potential.

The old safe bound was

    B_mix_old=8n |chi| zeta/G^2
                  +8n |chi| sqrt(zeta)/(delta G).

Equation (2) replaces the square-root visibility loss in its second term
by zeta times a polynomial in n. This is an all-n local improvement; the
rest of the fixed-n microscopic hierarchy is still present.

## Complete local finite-order error

Keep the previously proved full-Fock constants

    B_2=4zeta/(G^2 delta)+4zeta^2/G^3,
    B_3=2B_2,
    B_F=n^2 chi^2/delta.

For the exponentially weighted connected-support norm at weight kappa,

    C4_sharp=2 exp(2kappa)(B_2+B_mix_sharp)
              +3 exp(3kappa) B_3+exp(kappa) B_F.   (3)

The factors count the two edges and three three-cell intervals containing
a cell. The bound includes the complete connected three-cell port term
and all nonquadratic terms; it is not a one-particle proxy. Bulk open
clusters or rings with more than four cells have these coefficients.
Small wrapping rings retain their separate winding terms.

Let C5 be the full unprojected remainder constant from
[UNIFORM.md](../markerless_uniform_matching_20261118/UNIFORM.md), with
lambda within its stated analytic radius. After subtracting connected
vacuum scalars, a valid local nontrivial error bound is

    I_sharp <= 2 exp(2kappa) zeta lambda^2 g^4/[16(1-g^2/4)]
                +2 C4_sharp lambda^4+2 C5 |lambda|^5.        (4)

The last contribution is still an auxiliary coupling, not an exactly
integrated logical interaction. If K24 is retained explicitly, the
conversion tail after it instead has unweighted two-cell bound
zeta g^6/[128(1-g^2/4)] before its lambda^2 factor and local summation.
Neither tail is discarded because its zero/one-particle block is small.

The leading energy is W=lambda^2 g^2 zeta D^(-2n-2), so the first
right-hand term of I_sharp/W is proportional to D^(2n+2)g^2. The next
terms scale as lambda^2 C4_sharp/(g^2 s0) and
|lambda|^3 C5/(g^2 s0), where s0=zeta D^(-2n-2). These are local norms
independent of cell count. A global error proportional to length cannot
replace them.

## What this proves and what it does not

For every fixed finite n and every prescribed positive local budget,
first choosing g>0 sufficiently small and then lambda>0 sufficiently
small makes (4)/W fit the budget. All quantities in the earlier finite
normal-form prescription are finite at that fixed n. Lambda can also
satisfy the unchanged exact compatible-ring selector bound

    lambda <= (1-q^2)^2 q^(2n+4)/(10sqrt(2)).

After these choices h_L=lambda^2 chi is fixed as the number of cells
grows. There is no single n-uniform velocity lower bound, and no limit
n->infinity is taken inside one Hamiltonian.

For a *given matched Gaussian theory*, [GAUSSIAN_BUDGET.md](GAUSSIAN_BUDGET.md)
turns the true relative forward-matrix norm into scaling-dimension bounds.
[MOMENTUM_BUDGET.md](MOMENTUM_BUDGET.md) gives a separate deterministic
static-self-energy condition for root and pair-sum margins. The full
microscopic matching theorem that supplies those inputs remains open.
Thus this is a reusable finite-coupling budget and a concrete improvement
of the L1-readout estimate, not a compact unitary CFT theorem.

No physical state or operator has been added. The inherited count remains
eight adjustable magnitudes before fixing nu_head by selection (seven
continuous choices afterward), 90 matrix-unit monomials or 53 elements
in the stated real Hermitian basis. These are different explicit bases,
not a simplification by regrouping symbols. The coefficient hierarchy and
emergent small velocities are still distinct costs.
