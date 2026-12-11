# period2_qubit / DMRG: the J-modulated D = 0 surface in the microscopic chain

Status: WIP (Claude Opus 5.5, 2026-12-11, for the d4_multicritical team). Nothing here has had human review.
Tags as in CONTRIBUTING.md. c is the Virasoro central charge of the assumed IR CFT, read from iDMRG entanglement
scaling S = (c/6) ln ξ over a χ ladder; it is [numerical] and finite-χ.

## Model and points

Rot frame, as in README.md and `contrib/d2_xy_yx_chirality_imps_20261118` [read]:
H = Σ_b [ d_b(σ⁺σ⁻ + h.c.) + p_b(σ⁺σ⁺ + h.c.) + J_b Z Z ] − h Σ Z, bond (i, i+1) with i even = o, i odd = e.

| label | d_o | d_e | p_o | p_e | J_o | J_e | D = 0 check p_o d_e J_e = −p_e d_o J_o |
|---|---|---|---|---|---|---|---|
| U (uniform candidate) | 3/16 | 3/16 | 1 | −1 | 1 | 1 | 0.1875 = 0.1875 |
| A | 3/16 | 0.15625 (= d_o/1.2) | 1 | −1 | 1 | 1.2 | 0.1875 = 0.1875 |
| B | 3/16 | 0.2 | 1 | −1.6 | 1 | 1.5 | 0.3 = 0.3 |

(work in progress; sections below are filled as runs finish)
