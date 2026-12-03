# Periodic head-wall chain: how many leading Fermi points at n = 3 and 4?

December 3, 2026. Decisive test of the seven-letter typed-transit chain with
cell walls made from the head letter W, after the
[December 3 audit](../d7_obstruction_audit_20261203/wall/README.md) of the
[November 30 wall experiment](../small_d_unbounded_20261130/README.md).

## Claim

**Model.** Letters L0 L1 R0 R1 W A B with the literal November 30 rule table
(`../small_d_unbounded_20261130/bond7w.py`): neutral walk W R_a -> L_a W,
port W W -> A B (-lambda) and W W -> B A (+lambda), hand-off C W -> W C,
transit C R_a -> L_a C and active walk C R_a -> R_a C with signs
s_A(a) = (-1)^a, s_B = 1, conversion R1 A -> R0 B (+g); L-R and R-L
adjacencies forbidden. All walk, hand-off and port amplitudes are 1, the
charge cost is Delta = 4, the transit cost D = 6 on each "L C", and D_b on
each charged head with a head on its right. Ground pattern per cell W W R^n
(static wall head, walker head, n payload bits); the walls are free to move
and to take part in ports, hand-offs and conversion exactly as in the audit's
unrestricted segment. Payload: the R1/L1 bit values. We compute the order
lambda^2 g^2 one-body effective Hamiltonian on the payload bits (order g^0
is payload independent) for D_b = 50, 200, 800, 3200 and its leading
coefficient of D_b^-2, and form the Bloch symbol of the periodic chain

    H(k) = M + C + e^{ik} T_1 + e^{-ik} T_1^T  (+ e^{2ik} T_2 + h.c. at finite D_b),

with M, T_r the bulk cell blocks and C a weak background. A Fermi point is
a zero of det H(k) on the Brillouin circle (a one-body band at zero energy;
the chemical potential is part of C). Backgrounds are
one-site translation-invariant seven-letter terms projected on the payload:
uniform chemical potential mu on L1 and R1; a field h_R on R1 alone (L1 and
R1 at different chemical potentials, as in the d7 campaign); the complex R-R
exchange kappa_R (R0 R1 <-> R1 R0, as in `certify.py`); the complex L-L
exchange kappa_L; and the head-adjacent projectors on W R1, L1 W, R1 W, W L1.
Units: u = |T_1[n-1, 0]|, the internal last-to-first hop of the audit
(leading order u = 3.019e-4 at n = 3 and 1.870e-4 at n = 4, times
lambda^2 g^2 / D_b^2). Row index: bit of cell c; column index: bit of
cell c+1; bits are numbered 0 ... n-1 from left to right in each cell, so
T_1[n-1, 0] joins the two bits on either side of the junction.

**Results.**

1. **[proved]** At leading order T_r = 0 for r >= 2 and the last column of
   T_1 vanishes identically (no hop ever lands on the bit farthest from the
   junction). Hence z^{n-1} det H(z) is a polynomial of degree <= 2(n-1):
   *for every background there are at most 2(n-1) Fermi points.*
   (Certified enclosures for n = 3, 4 show these entries as exact zeros.)
2. **[certified]** n = 3: exactly 4 = 2(n-1) zeros of det H(k) on the
   Brillouin circle, all simple, with the minimal `certify.py` controls
   (mu, complex kappa_R); all 10 momentum pair sums k_a + k_b (a <= b)
   distinct, smallest pair-sum chord >= 0.352.
3. **[certified]** n = 4: exactly 6 = 2(n-1) simple Fermi points with
   (mu, h_R, complex kappa_R); all 21 pair sums distinct, smallest pair-sum
   chord >= 0.0630. With the minimal controls (mu, kappa_R) alone, exactly 4
   simple points are certified (chord >= 0.353), and 6 are out of reach
   **[numerical]**: the necessary condition |c_j| <= binom(6, 3+j)|c_3| on
   the Fourier coefficients of det H fails by a factor >= 1457 over the
   family (60-digit scan, 40 starts; local minimisation, not a global proof).
   The two real minimal controls cannot cancel the three real lower
   harmonics c_0, c_1, c_2; h_R supplies the third.
4. **[proved]+[certified]+[numerical]** Few crossings are forced by
   spectral flow. The net flow F = n_-(H(0)) - n_-(H(pi)) obeys -n_+(S) <= F <= n_-(S),
   S = (T_1 + T_1^T)/2, and S has certified inertia (2 negative, 1 positive)
   at n = 3 and (2, 2) at n = 4. **[numerical]** Optimisation over all ten
   controls finds |F| <= 1 at n = 3 and n = 4 (F = 2 missed by margin
   -8e-3 u at n = 3; at n = 4 by -5e-4 u, comparable to the smallest
   eigenvalue 3.6e-4 u of S, so inconclusive there). At the witnesses
   F = 0 (n3_minimal, n4_minimal) and F = -1 (n4_hR): at most one of the
   2(n-1) crossings per half circle is forced by flow.
5. **Structural reason the count is fine-tuned [proved formula, certified
   numbers].** Since T_1 has a zero last column, the top harmonic of
   det H is c_{n-1} = l^T (M + C) e_{n-1}, with l the left null vector of
   T_1 (cofactor vector) and |l| = sigma_1 ... sigma_{n-1} the product of
   its nonzero singular values. Every hop across a junction is mediated by
   the same port pair at that junction, so T_1 is close to rank one: its
   singular values (units u) are n = 3: 1.002, 5.8e-4; n = 4: 1.003,
   7.8e-4, 2.9e-7; n = 5 adds 1.4e-10; n = 7 reaches 3e-17 [numerical
   for n >= 5]. Moreover l is concentrated on bit 0
   (l/|l| = (-0.9997, 0.024, -5.8e-4, 2.1e-5) at n = 4), while every
   nearest-neighbour background enters column n-1 only on bits n-2, n-1.
   Hence |c_{n-1}| ~ 6e-6 u^n at n = 3 and 1e-14 ... 1e-13 u^n at n = 4,
   and 2(n-1) zeros require the lower harmonics to be cancelled to that
   level. The windows in background space (control change that moves the
   lower harmonics by |c_{n-1}|) are ~1e-6 u at n = 3 and 1e-15 ... 1e-12 u
   at n = 4 (best witness 6e-13 u); 4 points at n = 4 need only ~1e-8 u.
   The band velocities at the Fermi points are 1e-5 ... 2e-5 u (n = 3, 4
   points), 1.4e-7 ... 3e-7 u (n = 4, 4 points) and 1.4e-12 ... 3.4e-12 u
   (n = 4, 6 points), per unit cell momentum [numerical]. The maximal count
   grows as 2(n-1), but only on a set of backgrounds whose size shrinks
   super-exponentially with n.
6. **Finite D_b [numerical].** The finite-D_b symbol converges to the
   leading one as 1/D_b (relative deviation of D_b^2 M and D_b^2 T_1 from the
   certified leading blocks: 0.5, 2, 8, 21 % at D_b = 3200, 800, 200, 50,
   for n = 3 and n = 4 alike). The leading witnesses themselves lose their
   extra points at every finite D_b (their windows are far narrower than the
   1/D_b corrections): n3_minimal gives 0 points, n4_minimal 2, n4_hR
   0. Re-solving the same cancellation in the same control family
   at each D_b and detuning gives back 2(n-1) at every D_b:
   n = 3: 4 points at D_b = 3200, 800, 200, 50 (pair chords 0.25, 0.33,
   0.36, 0.33); n = 4 with (mu, h_R, kappa_R): 6 points at D_b = 3200, 800, 200, 50 (pair chords 0.065, 0.066,
   0.043, 0.0066; |c_3| = 5.9e-14, 5.7e-14, 5.2e-14, 3.9e-14 u^4, windows
   ~6e-13 u at every D_b); n = 4 with
   (mu, kappa_R): 4 points at all four D_b (chords 0.36, 0.37,
   0.33, 0.37). The finite-D_b last column of T_1
   (2.3e-9 u at n = 3 and 4.4e-11 u at n = 4 for D_b = 3200, scaling as
   D_b^-2) and T_2 (n = 4: 4e-21 ... 3e-14 u for D_b = 3200 ... 50) are
   included in the n = 4 symbol; at n = 3, T_2 <= 2.2e-12 u is negligible
   next to |c_2| ~ 6e-6 and was omitted.

**Verdict.** At n = 3 and n = 4 the periodic head-wall chain does reach
2(n-1) simple leading modes, 4 and 6, for suitable weak backgrounds, with
non-resonant momentum pair sums [certified at leading order D_b^-2;
numerical at D_b = 50 ... 3200]. It cannot exceed 2(n-1) at leading order
for any background [proved]. Only one pair (|F| <= 1 found) is protected
by spectral flow; the others exist only in background windows of size
~1e-6 u at n = 3 and ~1e-15 ... 1e-12 u at n = 4, with velocities
~1e-5 u and ~1e-12 u. The obstruction to robust growth is the
single-port, same-junction structure of the intercell hop, which makes
T_1 nearly rank one, so that the k-th harmonic of det H is suppressed by
the product sigma_1 ... sigma_k of rapidly falling singular values.

## Status

Leading-order counts: certified (exact rational arithmetic plus rigorous
interval enclosures; exact zero count by Sturm sequences). Upper bound
2(n-1): proved for all n. Finite D_b, the impossibility of 6 points with
the minimal controls at n = 4, and |F| <= 1: numerical. A global proof
for the minimal family and for the flow bound, or finite-D_b blocks with
certified enclosures, would upgrade the remaining statements.

## How it was established and checked

- Author: Claude Opus 5.5 agent (cd-conjecture project), December 3, 2026.
- AI assistance: the whole computation, code and text are by the agent.
- Checked by: Claude Opus 5.5 agent, by internal cross-checks (below). A second agent (the coordinator)
  recounted the three witnesses from the stored exact blocks with separate code (`audit/recount.py`: own clock
  profile and symbol assembly, 60-digit determinant on 6000 momenta plus the degree bound), finding 4, 6 and 4
  Fermi points, the last column of T_1 exactly zero, and smallest pair-sum chords 0.367, 0.066 and 0.367,
  consistent with the certified lower bounds. The blocks themselves were not recomputed independently. No human review.

Cross-checks.

- **Geometry reduction vs literal strings [numerical].** `brute_literal.py`
  builds the literal seven-letter Hilbert space (no gauge, no geometry
  trick) from the November 30 `moves/port/diag` and compares the one-body
  matrix, the vacuum energy and the order-g^0 energies:

  | n | cells | template | D_b | literal states | one-body rel. diff | g^0 payload spread | 2-particle free-fermion dev. |
  |---|---|---|---|---|---|---|---|
  | 2 | 2 | hard walls | 50 | 15,867 | 3.9e-15 | 0 | 6.5e-15 |
  | 3 | 2 | hard walls | 50 | 104,052 | 4.2e-15 | 3e-18 | 7.4e-15 |
  | 2 | 2 | audit segment | 50 | 1,060,290 | 9.7e-15 | 1.2e-12 | 3.7e-7 |
  | 2 | 3 | hard walls | 50 | 3,360,760 | 2.1e-14 | 4.4e-13 | 2.7e-7 |
  | 2 | 3 | hard walls | 800 | 3,360,760 | 5.5e-15 | 1.7e-17 | 1.7e-9 |

  The reduction reproduces the audit's numbers exactly (n = 2, D_b = 50:
  edge -2.1851322e-7, internal -1.6230084e-7, aligned -4.8260997e-9;
  leading internal -4.8246488978e-4, aligned -1.6319552457e-5; n = 3
  leading internal -3.0191035428e-4, aligned -1.7135710530e-7).
- **Free fermions.** At leading order the two-particle sector equals the
  free-fermion bilinear of the one-body matrix to 2.9e-15 (n = 3) and
  1.7e-15 (n = 4) relative [numerical]. At finite D_b there is a genuine
  two-body term, relative size 2.7e-7 at D_b = 50 and 1.7e-9 at D_b = 800
  (n = 2, three cells), i.e. ~D_b^-2 relative to the hop (order
  lambda^2 g^2 / D_b^4); it vanishes in the leading coefficient.
- **Convergence of the bulk blocks.** We use bulk blocks of long open
  segments with hard walls (every walker explicit), not a literal ring.
  Leading order: K = 3, 4, 5 cells agree to ~1e-18 absolute for n = 3, 4
  [numerical], and the locality argument of item 1 shows K = 3 is already
  exact for M and T_1 [proved]. Finite D_b: at n = 2 the K = 3 and K = 4
  middle blocks differ by 9e-11 u (M) and 3.4e-9 u (T_1) at D_b = 3200,
  1.4e-9 u and 5.3e-8 u at D_b = 800, 2.3e-8 u and 8.1e-7 u at D_b = 200,
  3.7e-7 u and 1.1e-5 u at D_b = 50; T_2 / T_1 = 1.9e-17, 4.7e-15, 1.0e-12,
  1.6e-10. The K = 3 boundary sensitivity |T(0,1) - T(1,2)| equals the
  K = 3 -> 4 change to three digits at n = 2, and is 7.5e-11 ... 2.3e-7 u
  (n = 3) and 1.4e-12 ... 4.1e-9 u (n = 4) over D_b = 3200 ... 50.
- **Precision.** Leading blocks: binary64 solves refined twice with exact
  rational residuals, enclosed with the Varah bound (diagonal dominance
  margin) and interval clock amplitudes; entry radii 3e-40 (n = 3),
  5e-37 (n = 4) relative. Finite D_b: Jacobi-preconditioned CG, worst
  relative residual 1e-15. The n = 4 harmonics are computed at 60 digits
  (binary64 cannot resolve |c_3| ~ 1e-14).

## Argument or method

*Order lambda^2 g^2 reduction.* As in the audit: in the gauge
(-1)^(occupied bits left of each A head) the conversion-free Hamiltonian K
on geometries (data types and head types only) is sign free and payload
independent, and h = -sum_mid Y_bra^T K^-1 Y_ket with Y the signed
conversion of K^-1 S (mid sectors: no particle with B B, or a pair with
A A). The leading coefficient of D_b^-2 restricts K^-1 to P, the
geometries with no D_b penalty, with the source replaced by one hop out of
the port words divided by their penalty count (`wallseg.py`).

*Locality (item 1).* In P no hand-off can occur (a charge next to a head
on its right costs D_b), so both charges stay at the head ranks where the
port created them; charges move only through R data (active walk, transit)
and conversion acts on the R bit immediately to the left of the charge.
Port at junction c|c+1 of type I (wall head of cell c+1 and walker of cell
c+1 adjacent): the left charge converts bits of cell c, the right charge
walks right through cell c+1 and converts bits 0 ... n-2 of it; standing
to the right of bit n-1 would put it next to the wall head of cell c+2.
Type II (walker of cell c next to wall head of cell c+1): the charge on
the wall head cannot enter cell c+1 within P (L data block it, or it would
touch the walker head), and the left charge has only L data on its left,
so only cell-c bits are converted, contributing to M. (Heads are labelled
by rank; walls move as in the audit's unrestricted segment.) Every intercell process therefore links
cells c and c+1 only, and never lands on bit n-1 of cell c+1:
T_1 e_{n-1} = 0, T_{r >= 2} = 0. With the last column of T_1 (last row of
T_1^T) zero, z^{n-1} det H(z) has degree <= 2(n-1).

*Top harmonic (item 5).* Expanding det H column by column, the only
contribution to z^{n-1} takes T_1 in columns 0 ... n-2 and M + C in column
n-1, so c_{n-1} = det[T_1 e_0, ..., T_1 e_{n-2}, (M + C) e_{n-1}] =
l^T (M + C) e_{n-1}, with l the cofactor vector, l^T T_1 = 0,
|l| = sigma_1 ... sigma_{n-1}. All roots on the unit circle need
|c_j| <= binom(2n-2, n-1+j) |c_{n-1}| (expand c_{n-1} prod (z - z_a)).

*Witnesses.* Real backgrounds give a real even det, so c_0 ... c_{n-2} = 0
are n-1 real equations; with n-1 real controls (mu, kappa_R at n = 3;
mu, h_R, Re kappa_R at n = 4) they are solved by Newton at 60 digits, which
leaves det H = 2 c_{n-1} cos((n-1)k) with 2(n-1) equally spaced zeros and
degenerate pair sums. A detuning of the size of the window (including
Im kappa_R) splits the pair sums; the best detuning is kept and rounded to
rationals.

*Certificates (`certify_band.py`).* From the certified block enclosures and
the rational controls: (D) the last column of T_1 is exactly zero, so
z^{n-1} det H has degree <= 2(n-1) for every matrix in the enclosure box;
(Z) det H changes sign on m disjoint rational brackets in t = tan(k/2),
with |det| at every bracket end above a uniform error bound
err = n e (B + e)^(n-1) of the box; (X) P(t) = (1 + t^2)^(n-1) Re det H_centre
is an exact rational polynomial of degree <= 2(n-1) (interpolated, checked
at extra points), and on every arc between brackets, including the arc
through k = pi, P -+ err (1 + t^2)^(n-1) have no real root and one common
sign (Sturm sequences), so the true det has no zero there; (M) inside each
bracket the true det is strictly monotone in k, by Bernstein's inequality
|d/dk (det_true - Re det_centre)| <= (n-1) err and a Sturm check on
d/dk Re det_centre. Together: exactly m zeros on the circle, all simple.
(S) the brackets are refined until the interval sums k_a + k_b (a <= b)
are pairwise disjoint mod 2 pi. Determinants are evaluated in exact rational
complex arithmetic (`certify.py` helpers). A negative test (dropping two
brackets of `n4_minimal`) makes (X) fail, as it must.

| witness | n | controls | Fermi points | min pair-sum chord | min abs det at bracket ends | error bound |
|---|---|---|---|---|---|---|
| `n3_minimal` | 3 | mu, kappa_R | 4 | 0.3524 | 1.1e-6 | 1.5e-42 |
| `n4_hR` | 4 | mu, h_R, kappa_R | 6 | 0.0630 | 4.5e-15 | 3.6e-41 |
| `n4_minimal` | 4 | mu, kappa_R | 4 | 0.353 | 7.4e-9 | 3.0e-41 |

The exact controls (units of u) are in `witnesses/*.json`; the brackets,
enclosures and Fourier data in `certificates/band_*.json`.

## Reproducing

Python 3.11 with numpy, scipy, mpmath (no other dependencies). Threads
pinned to 1-2. Runtimes on one Apple-silicon core.

    python3 certify_blocks.py 3 ; python3 certify_blocks.py 4     # leading blocks, 6 s + 42 s
    python3 certify_inertia.py 3 4                                  # inertia of sym T_1, l
    python3 certify_band.py witnesses/n3_minimal.json               # 2 s
    python3 certify_band.py witnesses/n4_hR.json                    # 62 s
    python3 certify_band.py witnesses/n4_minimal.json               # 33 s
    python3 witness.py 3 mu kRre kRim                               # n = 3 search (binary64), ~5 min
    python3 witness_mp.py --n 4 --top 3 --cancel mu,hR,kRre --detune kRim --name n4_hR   # 16 min
    python3 witness_mp.py --n 4 --top 2 --cancel mu,kRre --detune kRim --name n4_minimal  # 5 min
    python3 scan_necessary.py 4 40 500 mu kRre kRim                 # minimal controls miss 6, ~17 min
    python3 flow_search.py 3 2 300 mu hR nWR nLW nRW nWL kRre kRim kLre kLim   # flow search, minutes
    python3 finite_blocks.py 3 3 3200 800 200 50                    # 223,630 geometries, 2 min
    python3 finite_blocks.py 4 3 3200 800 200 50                    # 853,050 geometries, 11 min
    python3 finite_blocks.py 2 4 3200 800 200 50                    # 2,279,445 geometries, 12 min, 1.6 GB
    python3 finite_analysis.py 3 3 witnesses/n3_minimal.json        # n = 3 finite-D_b counts, ~5 min
    python3 witness_mp.py --n 4 --top 3 --cancel mu,hR,kRre --detune kRim --name n4_hR \
            --start witnesses/n4_hR.json --db 3200,800,200,50       # n = 4 finite-D_b counts, 20 min
    python3 witness_mp.py --n 4 --top 2 --cancel mu,kRre --detune kRim --name n4_minimal \
            --start witnesses/n4_minimal.json --db 3200,800,200,50  # 13 min
    python3 convergence.py 2 ; python3 convergence.py 3 ; python3 convergence.py 4
    python3 check_leading_free.py 3 3 ; python3 check_leading_free.py 4 3
    python3 brute_literal.py 2 3 hard 50                            # 3.4M literal states, 17 min
    python3 brute_literal.py 2 3 hard 800                           # 12 min
    python3 brute_literal.py 2 2 audit 50 ; python3 brute_literal.py 3 2 hard 50

Files: `wallseg.py` (geometry reduction, finite and leading modes),
`bloch.py` (blocks, control profiles, binary64 symbol tools),
`brute_literal.py`, `finite_blocks.py`, `certify_blocks.py`,
`certify_inertia.py`, `certify_band.py`, `witness.py`, `witness_mp.py`,
`scan_necessary.py`, `flow_search.py`, `finite_analysis.py`,
`convergence.py`, `check_leading_free.py`; outputs in `data/`,
certificates in `certificates/`, logs in `logs/`.

## Relation to the rest of the repository

Answers the periodic-ring question left open by the
[December 3 audit](../d7_obstruction_audit_20261203/README.md): with the
walls made of the head letter and free to move, the open-segment internal
hop survives on the ring and the leading symbol does carry 2(n-1) Fermi
points at n = 3, 4, but only in background windows of width ~1e-6 u
(n = 3) and 1e-15 ... 1e-12 u (n = 4). All of T_1 at leading order comes
from ports in which the wall head itself is charged and converts the bits
of the left cell (type I above), in line with the audit's finding that
wall conversion produces the whole off-diagonal coefficient. This does not by itself change "Where things
stand": a growing count of leading modes exists only as a super-exponentially
fine-tuned family, which is weaker than the robust growth the small-d
construction needs.
