# Referee report on Cd63b (PROOF.md, RESULT.md)

Referee: Claude Opus 5.5, independent adversarial pass, 2026-12-11. I read TASK.md, RESULT.md and PROOF.md in full and the background files where PROOF.md leans on them. I did not run or import the Cd63b scripts. All numerics below come from my own code in `referee/`.

## Verdict

Correct. I went through §§2 to 8 line by line and found no error and no gap that needs more than a sentence to close. The bound

    sup Q_L <= 2 pi s b(c) + 2L tan(pi/(4L)) <= 2 sqrt2 pi + 4(sqrt2 - 1) = 10.5426... < 11

holds as stated on the closed strip −1/√2 ≤ J_z/J ≤ 0, for every L ≥ 2, field, DM angle and sign of J_perp. The lower bound sup Q ≥ 8 − 4√2 is also correct. The appendix route (K < 36) is correct at the level of detail I checked, with a few steps written as sketches (finding 12).

The numerics agree with all of it and show the bound is loose by a factor of about 4.5. The largest Q_L I could find on the strip is 8 − 4√2 = 2.3431 at L = 2, XX point, and the sup sits at Δ = 0 for every L I searched (L = 2 to 8). For L = 3 to 8 the adversarial maxima are 1.58 to 1.72. My L = 8 value, 1.606735, agrees with the largest value in the Cd63b rerun of check_ed.py at L = 8 to all printed digits, which is an independent cross-check of both codes. Every intermediate inequality of §§4 to 7 has at least a factor of two of slack in my tests.

One remark on the task statement rather than the proof. The line in TASK.md that ED "has never found Q_L above about 0.1 of 6.91 on the strip" refers to the ferromagnetic strip of §9.210 (Δ ≤ −1/√2). On the present strip the value at XX, L = 2 is 2.34, and at Δ = −1/√2 my search gives at most 0.75. RESULT.md says this correctly.

## Findings, step by step

1. §1, setup and inputs. Correct. The sector Hamiltonian H_N^0 = −J Σ(SxSx + SySy + c SzSz) with c = −Δ ∈ [0, 1/√2] is the right normal form, and the three quoted theorems are used within their hypotheses.

2. §2, counting equations and existence. Correct. I rederived p, θ, a, T, d, λ, q from (3) (in particular T = θ'/2π = sin2η/(π(cosh2x − cos2η)) and q = 1 − 2η/π). The layer-cake coercivity estimate is right, the per-height coefficient α r (1 − 2(m−r)/N) is positive for r ≥ 1 because m ≤ N/2, and the Hessian (5) is positive definite since T ≥ 0 for η ≤ π/2. Uniqueness, ordering, ties, reflection symmetry and analytic dependence on (t, η) all follow as written.

3. §2, Bethe eigenvalue and ground-state identification (point (c) of the brief). Correct. I checked the meeting condition ψ(z,z) + ψ(z+1,z+1) = 2c ψ(z,z+1) from the sector matrix, and the claimed scattering phase. The ratio of imaginary to real part is c tan(η/2)/(1−c) · tanh(u−v) = cot η tanh(u−v), as stated. Independently, my own Bethe solver with these conventions reproduces the ED sector minima for N = 2 to 14, all m ≤ N/2 and six values of c including both endpoints, to 8·10⁻¹⁴ J. The continuation argument is sound and does not need completeness. The characteristic polynomial det(H(η) − E_Bethe(η)) is real analytic in η and vanishes near π/2, hence everywhere, so E_Bethe(η) is an eigenvalue on the whole interval. The set where it equals the simple Perron–Frobenius eigenvalue is closed by continuity and open because of the spectral gap at a simple eigenvalue. N = 2 (doubled bond) and odd N are covered.

4. §3, the split and formula (8). Correct. The split levels (7) satisfy (4) along the path, the h = 0 endpoint duplicates the L-ring roots (doubled sum, doubled denominator), and E'(h) = (4L)⁻¹ Σ(v_{2i} − v_{2i−1}) follows from symmetry of G. Numerically the Gauss–Legendre integral of (8) along the split reproduces F_{2L}(2n) − 2F_L(n) from the endpoint Bethe solutions to 5·10⁻¹³ J (L up to 512).

5. (9) to (11) and the step to (2) (point (b)). Correct. The max principle gives |v| ≤ 2πJs and Var(w) = 4πJs because p is increasing with range (−η, η) and η ≤ π/2. The paired intervals [y_{2i−1}, y_{2i}] have disjoint interiors, so the sum in (8) lies in [−V_−, V_+]. With V_+ + V_− = Var(v) and |V_+ − V_−| ≤ 4πJs, max(V_±) ≤ 2πJs(1 + ℓ/(ℓ−1)), which gives b = 3/2 for ℓ = 2 and b = 7/5 for ℓ = 9/4.

6. §4, reduction to I(z) − k̄(z) ≤ 1/ℓ. Correct. The derivative of (9), the swap of integration order and the formula for I(z) are right. I verified (12) and the monotonicity of the three summands of k in x (derivatives with numerators −(2d + 2r), 1 − r² and 2r + 2dr², all needing d ≥ 0 and r ≤ 1). The identity ∫_z^∞ Σ|monotone pieces| − k(z,y) = 2c e^{2y} H(r_z) is exact, and the reflection k(−x,−y) = k(x,y) gives the R(−z) term. The trivial bound R(−z) ≤ c e^{−2z}/4 for z ≥ 0 uses H ≤ d/(1+d) ≤ 1/2 and at most m/2 ≤ N/4 roots below −z, both right, and ℓ(1+X) ≤ 4 holds in both ranges. Repairable wording only: the subtraction of ∫ I|v'| from both sides needs it finite, which holds because I is bounded and v' is integrable. One sentence suffices.

7. §5, σ' ≥ −2σ and (14) (point (a)). Correct, and it holds for every finite root configuration, every N and every filling. It is a pointwise statement about σ = a + N⁻¹ Σ T(· − y_i), each summand 1/(cosh 2x + b) with b ∈ {c, d} ≥ 0 has logarithmic derivative −2 sinh 2x/(cosh 2x + b) ≥ −2. The input that really matters is d ≥ 0, which is exactly η ≥ π/4, so the inequality is special to this strip, as the proof says. Then U ≥ σ/2 and (e^{2x}U)' ≥ 0 give (14). My random tests over root sets give σ'/σ + 2 ≥ −5·10⁻¹² (grid error), and along the actual splits the largest value of e^{2(Y_k−Y_j)} ρ_k/ρ_j is 1.000000 (equality at k = j).

8. (15) to (17). Correct. I rederived ρ_{2p} = a_* + 2p + β and ρ_{2p+1} = a_* + 2p + 2 − β from the limit (1−q)/4 + qm/(2N) of the counting function, and my Bethe solutions satisfy (15) to 10⁻¹¹. In (16) the even case uses convexity of g, Hermite–Hadamard on abutting unit intervals starting at A+2, convexity in β of the explicit bound, and the two endpoint checks, all of which I redid by hand. The odd case (A = 1 check and the A-derivative 1 − β²/(A+1)² ≤ 1 < 3/2) is right. (17) follows. A brute-force evaluation of S_j over a_*, β, j and m gives S_j − bound ≤ −0.04 and C S_j − (ρ_j − qj) ≤ −0.04.

9. §6, the scalar inequality (18) and the constants. Correct. sympy confirms the polynomial identity for (1+z)³(t+d)(t²+2dt+1)(33+25d−32F) = P0 + zP1 + z²P2 + z³P3, the factorization of P3, and the lower bound for P2 (the remainder is 96u⁴ + 0.79u + 0.042 ≥ 0). The final 2 − 4z + 12z³ > 0 is right. A direct grid evaluation of 32F − (33+25d) over t ≥ 1, d ∈ [0,1] gives at most −0.57, and (18) with the exact B_T is nonpositive for all c on the strip. Both constant checks (C ≤ 2/5 and C ≤ 2(1−q)/3 for ℓ = 2, and C < 2/5 with q ≤ 1/3 for ℓ = 9/4) are right.

10. §7, summing at a cut. Correct. The chain (18), (14), (17) is applied with x = z − Y_k ≥ 0 and r_k ≤ ρ_j/ρ_k, the j omitted tails are each at most q, the B_T sums cancel, and the bound A_a(z) ≤ (s/π) e^{−2z}/(1 + c e^{−2z}) is right. Between roots R is nonincreasing because H is increasing in r (again d ≥ 0), and the right side of (13) is nondecreasing, so evaluating at root locations (with all roots at the location included) suffices. Numerically the largest value of R(z) ℓ(1 + c e^{−2z}) is 0.496 and the largest value of ℓ(R(z) + R(−z)) is 0.502, against the required 1, and Var(v) is at most 0.556 of the bound in (11). So the averaged kernel inequality has a factor of two in reserve.

11. §8, field, phase, sign of J_perp, M, assembly (points (d), (e)). Correct. The hop coefficient of S_x^+ S_{x+1}^− is (J_perp + iD)/2, the gauge χ makes the hopping phase uniform with |φ| ≤ π/N on even, odd and N = 2 rings, the lower bound F^Φ ≥ F is the usual absolute-value argument, and the upper bound uses the real ground vector of H_N^0 and the free-fermion minimum of K_N. The sign of J_perp enters only through α_0 and is covered. The field energy B(m − N/2) cancels between sector n at L and 2n at 2L. For M, the compressions to span{↑↑, ↓↓} and to the opposite-spin pair show no gauge o⊗1 − 1⊗o can shrink the spread, so M is the ungauged half range of (21) and M ≥ J/2. I confirmed this with my own convex minimization over Hermitian o on 20 random bonds (with a random gauge added first): the optimizer always returns the half range of (21) to 10⁻⁶. The final arithmetic (tan x/x increasing, 4 tan(π/8) = 4(√2−1), s b ≤ √2, √2 < 10/7, π < 22/7) is right.

12. Appendix (K < 36), lower priority. Correct as far as I checked, with some steps sketched rather than written out. I verified the shifted count z(y_i) = (i − 1/2)/N, the contraction bound ‖δ‖ ≤ 1/(2N(1−q)), that δ vanishes off I, the identity H = δu − δ²/2 = (u² − (g−z)²)/2 and its continuity through roots (including an endpoint root, where u = g − z = −1/(2N) makes H vanish), the symmetrization with the odd kernel T' and the value q/2 of the half-line double integral, the Fourier identity w = a + T*w with b_0 = π/(π−η) (ŵ = 1/(2 cosh(γk/2))), the formula (A4), the sign of its first term via the functional D_x, and the arithmetic leading to (15/2)√2π + 4(√2−1) < 36. The places that are sketched are the limits of Z at ±∞, the exponential decay of δ in the full-line case, and differentiation under the integral. All are routine. (A6) follows from (A5) and (2) by the stated telescoping. Numerically, |F_N(m) − N e(ν)| is at most 0.15 of the (A5) bound and 0.25 of the (A6) bound for the cases I tried (N ≤ 12, five values of c, e(ν) from Richardson extrapolation of Bethe energies up to 2048 sites).

13. Edge cases (point (f)). L = 2: the doubled bond is handled in §2 (two hops to the same site), in (20) (K_2 minimum −J) and in the twist gauge, and the sector estimate at L = 2, n = 1 is the tightest case numerically (ratio 0.266 of (2) at c = 0). L = 3 and odd L: only n = 1 ≤ L/2 needs the split, the rest is spin reversal, and the twist at odd L is handled by the lower bound only. n = 0 and n = L: zero defect. Δ = 0: c = 0, k ≡ 0, v = w, (13) is vacuous and (11) holds with room. Δ = −1/√2: d = 0, q = 1/2, ℓ = 2, and every place that needs d ≥ 0 holds with equality allowed. No division by d appears.

14. Minor remarks, none affecting the result. (i) The sector estimate (2) is loose by a factor of about 3.8 (largest ED ratio 0.266 at L = 2, XX), and the variation bound (11) by a factor of about 2, so b and ℓ could be improved if a sharper constant is wanted. (ii) The twist term 2L tan(π/(4L)) is close to tight. My ED gives (F^Φ − F)/tan(π/(2N)) up to 0.979. (iii) RESULT.md's "[proved] sup ≥ 8 − 4√2" is right and my adversarial search finds nothing larger.

## Numerics

All scripts are in `referee/` and use only numpy, scipy and sympy. They are independent of the Cd63b scripts. Run them from inside `referee/`.

- `python3 ed_core.py` runs a self-test. The sector-resolved ring Hamiltonian (bit 1 is a down spin, forward hop (J_perp + iD)/2, both oriented bonds at N = 2) agrees with a brute-force Kronecker build from the 4×4 bond for N = 2 to 6. The ring energy is invariant under a random Hermitian gauge o⊗1 − 1⊗o plus identity. The numerical gauge optimization `M_opt` (Nelder–Mead from several starts, then polish) returns the half range of (21) on random bonds. One trap I hit along the way. A Lanczos start vector that is uniform is translation invariant and confines eigsh to zero momentum, which misses twisted ground states and produced fake values Q ≈ 6 at L = 8. The code now uses dense diagonalization up to dimension 600 and otherwise eigsh with a random complex start, with a fallback if ARPACK fails to converge. The numbers below are from the corrected code.
- `python3 q_scan.py 8 8` runs two tests. First, 40 random bonds per L (random J, DM angle, sign of J_perp, Δ in the strip including both endpoints, random field), with M from `M_opt`, for L = 2 to 8 against 2L (sector dimension up to 12870). Second, an adversarial search for L = 2 to 8 maximizing sup_B Q over (Δ, α_0) by a grid and then Nelder–Mead (a 7 × 13 grid and three starts for L ≤ 6, a 4 × 8 grid and one start capped at 60 iterations for L = 7, 8). The sup over B is exact, since Q(B) is a ratio of piecewise-linear functions and the maximum sits at a breakpoint. `python3 q_scan.py 0 8 7` reruns only the adversarial part from L = 7. Outputs are in `q_scan_out_part1.txt` (random L = 2 to 8 and adversarial L = 2 to 6, ending in an ARPACK non-convergence traceback that the current fallback fixes) and `q_scan_out_part2.txt` (adversarial L = 7, 8).
- `python3 adv_extra.py` runs a fine grid (15 × 48) in (c, α_0) for L = 2 to 5 and also reports the best value at Δ = −1/√2.
- `python3 sector_ed.py 8` tests the sector estimate (2) directly by ED, with no Bethe input, for L = 2 to 8, all n and seven values of c, and tests the twist bound (20) with random phases.
- `python3 bethe_ref.py 14` compares my Bethe solver against ED. `python3 split_scan.py` and `python3 split_scan.py fine` check (8), (2), (11), (13), the R(z) + R(−z) bound of §4, (14) and (15) along the split, for L up to 128 and up to 512 respectively and up to 43 values of c including c = 1/3 ± 10⁻⁹. Outputs are in `split_scan_out.txt` and `split_scan_fine_out.txt`.
- `python3 algebra_check.py` runs the sympy identity of §6, grid checks of (18), (16) and (17), and σ' ≥ −2σ on random root sets.
- `python3 appendix_check.py` checks (A5) and (A6).

Results.

| test | largest value found | allowed |
|---|---|---|
| Q_L, random bonds, L = 2..8 | 2.116 (L = 2) | 10.54 |
| sup Q_L, adversarial, L = 2 | 2.343146 = 8 − 4√2, at Δ = 0 | 10.45 |
| sup Q_L, adversarial, L = 3, 4, 5, 6 | 1.6077, 1.7224, 1.5838, 1.6356, all at Δ = 0 | about 10.4 |
| sup Q_L, adversarial, L = 7, 8 (coarser search) | 1.5774, 1.6067, both at Δ = 0 | about 10.4 |
| best Q_L at Δ = −1/√2, L = 2..5 | 0.755 | |
| L·sector defect / (πJ s b), ED, L ≤ 8 | 0.266 (L = 2, c = 0) | 1 |
| same by Bethe, L ≤ 512 | 0.266 | 1 |
| Var(v) / (4πJs ℓ/(ℓ−1)) | 0.556 | 1 |
| R(z) ℓ(1 + c e^{−2z}) | 0.496 | 1 |
| ℓ(R(z) + R(−z)) | 0.502 | 1 |
| (F^Φ − F)/(J tan(π/2N)) | 0.979 | 1 |
| Bethe vs ED sector energy | 8·10⁻¹⁴ J | |
| (A5), (A6) ratios | 0.154, 0.248 | 1 |

No violation of any claimed inequality was found. On this strip the supremum appears to sit at the XX point and to be attained at L = 2, so the proved constant 10.54 is about 4.5 times the apparent truth.
