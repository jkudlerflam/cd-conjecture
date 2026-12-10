# Exact check of the one-mode analogue behind the phase-1.53 quartet bound

Date 2026-12-10. Sal Pace (GitHub salpace), with Claude Opus 5.5 doing the computation and write-up. Not independently reviewed by a human.

## Claim

The locking-length bounds of REPORT §9.224 (`contrib/quartet_lock_bound_20261125/`) convert couplings measured in an
exact one-mode analogue into locking lengths with the mass law

  M(g) = 0.0798 (g/0.2)^{1/(2 − x)},  x = 1/K = 1/0.780,   (1)

where M(0.2) = 0.0798 was read from DMRG parity splittings of open chains and the power law was then assumed down to
g = 0.0044. The analogue at q = 0 is the XYZ chain

  H = Σ_j [(1 + g) S^x_j S^x_{j+1} + (1 − g) S^y_j S^y_{j+1} + Δ S^z_j S^z_{j+1}],  Δ = 0.4285,

which is integrable. Baxter's exact solution gives the following.

1. **The DMRG mass is exact.** At g = 0.2 the exact spatial decay rate of one soliton is κ = 1/ξ = 0.079777, against
   M = 0.0798 from the parity splittings. [exact, compared with existing numerics]
2. **The mass law is accurate to 2.7%.** Over the calibration range g = 0.0044 to 0.032 the exact κ is 2.4 to 2.7%
   larger than (1), so every locking length inferred through (1) is 2.4 to 2.7% too long. The exact local exponent
   d ln κ / d ln g is 1.389 to 1.392 there, against the field-theory 1/(2 − x) = 1.3926. [exact]
3. **Effect on §9.224.** Re-running `r4_to_xi.py` with the exact κ moves the phase-1.53 locking length from
   6856–19649 to 6678–19133 sites (connected estimator) and the symmetric-line value from 6196–15986 to 6035–15568.
   Locking at phase 1.53 still needs ξ < 273, and would need R4(r = 16) ≈ 0.297 instead of 0.302 at L = 128. The
   margin of 25 in ξ is unchanged to the stated precision. [numerical, existing data]
4. **Which mass enters the threshold.** The threshold q_c = 2xM of `THRESHOLD.md` is a continuum statement. On the
   lattice the energy gap over the velocity, Δ_s/v, and the spatial decay rate κ differ: Δ_s/(vκ) = 0.66 at g = 0.2,
   0.957 at ξ ≈ 270 and 0.991 at ξ ≈ 2500, tending to 1. In the free-fermion case, where the detuned problem is exactly
   solvable, the true lattice threshold 2 arcsin γ lies between 2Δ_s/v = 2γ and 2κ = 2 artanh γ. Using Δ_s/v instead of
   κ in the threshold would raise the 273-site requirement by at most about 4%, to about 285. [exact for the XYZ ratio;
   the free-fermion bracketing is a one-line check, below]

So the exact solution confirms the analogue's mass calibration that the §9.224 bound depends on. It does not test the
other assumptions of §9.224: the two-boson operator identification, that the qubit chain's first-order R4 amplitude
equals the analogue's up to lattice corrections, and that nothing else locks.

## Status

Items 1, 2 and the free-fermion comparison are exact evaluations of known closed-form results, checked against each
other and against existing DMRG data. Item 3 is a rerun of existing numerics with one input replaced. The elliptic
formulas were taken from a converted copy of arXiv:1201.6367 (Eqs. 7, 8, 19), not from Baxter's book, so they were
checked independently: the correlation-length formula reproduces artanh γ exactly at the XY point (12 digits) and
the DMRG mass at g = 0.2 (4 digits). The gap formula (their Eq. 16) is used only for item 4; its overall factor was
read from a garbled conversion, and the scaling limit Δ_s/(vκ) → 1 is what fixes it.

## How it was established and checked

- Authors: Sal Pace (GitHub salpace), who chose the direction; Claude Opus 5.5 (Anthropic), who did the computation and write-up.
- Method: closed-form Baxter / Johnson–Krinsky–McCoy formulas evaluated with mpmath at 30 digits.
- Checked by: internal consistency checks listed above. Not reviewed by a human or another agent.

## Argument

Rotate odd sites by π about z and exchange the x and y labels. With Pauli matrices s,

  H = −((1 − g)/4) Σ_j [s^x s^x + J_y s^y s^y + J_z s^z s^z],  J_y = (1 + g)/(1 − g),  J_z = −Δ/(1 − g),

which lies in the domain J_y ≥ 1 ≥ |J_z| of the parametrization

  J_y = cn(iλ) dn(iλ)/(1 − k sn²(iλ)),  J_z = −(1 + k sn²(iλ))/(1 − k sn²(iλ)),  0 < k < 1, 0 ≤ λ ≤ I(k′).

With μ = πλ/I(k′), nome e^{−μI(k′)/(2I(k))}, k₁ = θ₂²/θ₃² at that nome and k₂ = (1 − k₁′)/(1 + k₁′), the decay rate
is κ = −½ ln k₂ for μ ≤ π/2. Here μ/π = 0.359 (→ γ/π with Δ = cos γ as g → 0), so there are no bound states, in line
with x > 1.

Free-fermion bracketing (item 4). For Δ = 0 the analogue is spinless fermions with hopping t, pairing Δ_p = γt and,
after the gauge change that removes the detuning, a hopping phase A = q/2. The Bogoliubov bands are
E_±(k) = 2t sin A sin k ± [4t² cos²A cos²k + 4Δ_p² sin²k]^{1/2}, gapless exactly when sin A > γ, so
q_c = 2 arcsin γ. The commensurate chain has Δ_s/v = γ and κ = artanh γ (the zero of E at complex k). Hence
2Δ_s/v < q_c < 2κ, with all three equal to O(γ³).

## Reproducing

From the repository root, with `mpmath` (and numpy for the rerun):

    python3 contrib/xyz_exact_calibration_20261210/xyz_exact.py         # about 10 s; xyz_exact_output.txt
    python3 contrib/xyz_exact_calibration_20261210/r4_to_xi_exact.py    # under a minute; r4_to_xi_exact_output.txt

The second script executes `contrib/quartet_lock_bound_20261125/r4_to_xi.py` twice, once as published and once with
its `xi(g)` replaced by the exact 1/κ, and prints both.

## Relation to the rest of the repository

Addresses assumption 2 and the calibration step of REPORT §9.224 (STATUS open item 5). It does not change "Where things
stand": the locking-length bounds move by under 3% and the threshold by under 5%.
