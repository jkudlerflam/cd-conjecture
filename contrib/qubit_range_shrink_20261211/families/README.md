# families: Theorem G applied to the chiral d=8 wall members and the chiral d=7 trimer; fixed-bond lower bound (partial)

Claude Opus 5.5 (agent `families`) for Sal Pace, 2026-12-11. AI-produced, not reviewed by a human. "Range" = number
of consecutive physical qubits a term touches. Every qubit chain is one-site translation invariant; every qubit is
counted. Codeword positions are frozen, so by the project's frozen-cell convention these chains are akin to blocking.

## 1. Theorem G covers the chiral members [checked: hypotheses read off the literal bond code]

**Hypotheses of Theorem G** ([../gapper](../gapper/README.md)): any Hermitian nearest-neighbour bond h on C^d,
repeated at every site of a periodic ring (no other condition on h). Checked against the literal code:

| family | literal bond (imported, not retyped: `bonds.py`) | one-site invariant, NN, Hermitian | hidden structure? |
|---|---|---|---|
| d=8 chiral wall members ([d8_arbitrary_chirality](../../d8_arbitrary_chirality_20261207/README.md), [uniform walls](../../d8_uniform_walls_20261207/README.md)) | `d8_wall_band_20261204/bond.py::full_bond(w,D,g,lam,U,field=tau u,a,termination=V,wall_mu)` + `i tau chi(|10><01|-|01><10|)` exactly as `chirality/certify_chiral.py::chiral_bond`; 64x64 | yes (same 64x64 matrix at every bond; on-site energies are split half/half into the bond, identical on rings) | none: no period-2 couplings, no longer-range terms, no site-dependent fields, no twist. The wall pattern (period b = n+3) is **selected by the bond**, not imposed [checked by adversary round 3, see ../adversary/ATTACK_ROUND3.md] |
| d=7 chiral trimer ([d7_fixed_coupling](../../d7_fixed_coupling_20261207/README.md)) | `d7_wall_compression_20261207/trimer.py::transitions, diagonal` + `i eps chi(|10><01|-|01><10|)` (sign as `wall_moves.py`); 49x49 | yes | none (no twist, no site-dependent term); period-p selection is **open** in the source (markers move, WWb <-> bWW) [checked by adversary round 3, see ../adversary/ATTACK_ROUND3.md] |

`python3 bonds.py` checks Hermiticity and that the parameter patterns reproduce the literal off-diagonal bonds.

**Compiled range** [proved by Theorem G; literal checks below]: d=8 members: words `xyz0001` (l=7), gate range 10, penalty
range 8 => **range 10**. d=7 trimer: words `xyz001` (l=6), gate 9, penalty 7 => **range 9**. Letter i of the
alphabet (bond.py order `0 1 A B XA XB P Q`; trimer order `0 1 A B XA XB W`) gets word i of `../gapper/designs.py`.

**Ring sizes.** Theorem G gives, for L = l N >= L0 (23 for d=7, 26 for d=8), the legal sector = l copies of the
parent N-site ring spectrum (shift -N lambda_max(h)) and everything else >= Lam - 4 Delta above the legal ground
energy. Hence any statement about the parent ring on N sites transfers verbatim to the qubit ring L = l N.
d=8: wall selection is proved in the source for parent rings N in bN (b = n+3; d8_uniform_walls: N >= max{3b,
16(16-nu)_+/kappa}, uniform gap), so it transfers to qubit rings with **7(n+3) | L** (plus the parent's own
N >= N0) [checked by adversary round 3, see ../adversary/ATTACK_ROUND3.md]. d=7: the source proves only that on
every sufficiently long compatible ring (N = Jp, J >= M) the ground state contains marker triples (with density
bounds), and bounds on defects inside the conserved target sector. Period-p selection and the identity of the
minimising sector are **open** in the source (d7_fixed_coupling_20261207/README.md). Those proved statements transfer
to qubit rings L = 6Jp, J >= M (so 6(n+3) | L); no selection statement does. L >= L0 is then automatic (n >= 1).
Ground multiplicity on d=8 compatible rings = l x (parent ground multiplicity), which is >= b (d8_uniform_walls
proves the ground space lies in the b wall translates, not that each translate has a unique ground state). For l | L with
b not dividing N, the qubit ring shows whatever the incompatible parent ring does; for l not dividing L there is no
legal state and the whole spectrum is >= E_open(floor(L/l)) + Lam - 4 Delta (no parent statement transfers).

**Penalty requirement in the members' couplings** [computed; `bonds.py` + eigvalsh]: Delta = bandwidth of the whole
bond, dominated by the largest diagonal control:
* d=8 (g=t, lam=t^5, U=t^-30, D=4^(n+4) or 4096, a=4): Delta = max diagonal entry + O(off-diagonal) ≈ max(U, D)
  (the largest of the U- and D-controlled diagonal entries). It equals U(1+o(1)) only for t^-30 >> D = 4^(n+4), e.g.
  not at t=0.5, n=18, where Delta = D = 16384 U (adversary round 3, `r3_delta.py`). In the sources' regime
  t <= t0(n) (e.g. 2^-400 at n=11), Delta ~ U. So **Lam > 4 Delta**, which reads **Lam > 4 t^-30** only in that regime.
* d=7 (g=t, h=t^-3, U=t^-12, lam=t^5): Delta = U + a + D + O(1) (Delta/U = 1.00001 at t=0.3; Delta - U = a + D exactly). So **Lam > 4 t^-12** [checked by adversary round 3, see
  ../adversary/ATTACK_ROUND3.md].

Honest reading (Sal's simplicity criteria): the compiled chain adds one coupling Lam that is ~4-5 times the parent's
largest coupling U; it does not add a new small scale. The total hierarchy (largest/smallest literal coefficient)
grows only by that factor ~5 over the parent's own, which is already enormous: smallest data terms are
tau chi = t^12 chi with chi = 10^-e |T00| (e.g. n=18: e=72; |T00| ~ 1e-240 at n=11) for d=8 and eps chi = t^30 chi/4
(chi = 1e-66 at n=8) for d=7, against U = t^-30 / t^-12. Also note h' = h - lambda_max carries diagonal entries
~ -U on generic gate windows; this is not a new coupling (it is the parent's U), but it is why Lam must exceed U.
Numerically (below) Lam ~ 0.5-1 Delta already suffices on l | L rings and ~1-2 Delta on l-not-dividing-L rings, i.e.
Lam ~ U, not 4U, is enough there.

### Literal compiled-chain checks [checked; reproduced by adversary round 3 with independent code, see ../adversary/ATTACK_ROUND3.md]

Relaxed couplings (all scales visible in double precision): d=8: w=0.3, D=2, g=0.3, lam=0.05, U=20, a=4, V=1,
field tau u and exchange i tau chi with u=chi=1, tau=(lam g)^2 (set 0) or weak scale 0.2 instead of tau (set 1).
d=7: w=0.3, D=2, g=0.3, lam=0.05, U=20, h=3, nu=0, e=chi=1, eps = tau g^2 (set 0) or 0.2 (set 1).

(a) Full 2^L check (`literal_family.py` = `../gapper/literal.py` with the literal bond injected; all 2^L strings,
exact lowest illegal energy). Margin = (lowest illegal energy - ref)/Delta at Lam = kappa Delta:

| bond | L | l divides L | kappa 0.5 | 1 | 2 | 4 | 5 | legal spec err | leakage | zero penalty <=> legal |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---|
| d8 set 0 | 14 | yes | 0.65 | 2.00 | 4.00 | 8.00 | 10.00 | 1.0e-13 | 0 | yes |
| d8 set 1 | 14 | yes | 0.66 | 2.01 | 4.01 | 8.01 | 10.01 | 1.1e-13 | 0 | yes |
| d8 set 1 | 15 | no | -0.98 | 0.03 | 1.15 | 3.15 | 4.15 | - | 0 | yes |
| d7 set 0 | 12 | yes | 0.50 | 2.00 | 4.00 | 8.00 | 10.00 | 1.3e-13 | 0 | yes |
| d7 set 1 | 12 | yes | 0.52 | 2.01 | 4.01 | 8.01 | 10.01 | 1.8e-13 | 0 | yes |
| d7 set 1 | 13 | no | -0.41 | 0.09 | 1.09 | 3.09 | 4.09 | - | 0 | yes |
| d7 set 1 | 17 | no | -1.41 | -0.91 | 0.09 | 2.09 | 3.09 | - | 0 | yes |
| d7 set 1 | 18 | yes | 0.52 | 2.01 | 4.01 | 8.01 | 10.01 | 6.0e-13 | 0 | yes |

In every run the proof's inequality (`proof_ok`) holds. For l not dividing L the reference is E_open(floor(L/l)), and
a negative margin there is not a violation (no legal state exists; the theorem only asserts >= kappa - 4). d8 L=21
(2^21) exceeded the memory budget with this code and was killed; not reported.

(b) Legal-sector check on larger rings (`legal_only.py`, independent code, no 2^L arrays): every legal string, every
qubit position, every nonzero bond element; checks no leakage, no misaligned gate firing, zero penalty on legal
strings, and that the compiled N-word matrix equals the independently built parent ring matrix **entrywise**
(error 0.0) and spectrally. Passed for d8 N=2,3,4 (L=14, 21, **28**) and d7 N=2,3,4 (L=12, 18, **24**), both coupling
sets. L=28 = 7 x 4 and L=24 = 6 x 4 are the compatible rings l*b for n=1 (b=4) and lie in Theorem G's regime
(L >= 26 / 23). The gap at these L is not checked numerically (2^24, 2^28 beyond our ED budget); it is the theorem.

## 2. Codeword lower bound for these fixed sparse bonds [partial; search incomplete]

Theorem A's "positive measure in Herm" step does not apply to a fixed bond. `lbfam.py` solves the off-diagonal
linear system (*) of ../lowerbound for the bond's actual **parameter family**: h_offdiag = 1*M_1 + w M_w + g M_g +
sqrt(lam U) M_s + i chi M_chi (d=8) and 1*M_1 + w M_w + h M_h + g M_g + lam M_lam + i chi M_chi (d=7). Every
inconsistency produces a residual linear form in the couplings; a configuration is rejected only if that form
**cannot vanish for any member** (0 < w <= 1/2, g, sqrt(lam U), h, lam > 0 free and independent; chi enters the
imaginary part separately). The search runs over all letter -> word assignments (labellings matter), every word
length l, with exact span pruning (a two-word element a b -> a2 b2 needs span(diff(w_a,w_a2) u (l+diff(w_b,w_b2)))
<= r) and partial checks whose equations use only contexts in a sub-alphabet and targets that are determined.
Validation: the same code reproduces SWAP at d=3 (compiles at r=5, not at r=4; ../adversary) and the generic d=3
bound r=6 with its design 0001/1001/1101.

Results so far:
* **l >= r-1 is impossible for both bonds [proved, elementary; needs w > 0, not chi; checked by adversary round 3, see ../adversary/ATTACK_ROUND3.md]**: the swaps s b <-> b s (all four heads, both bits)
  force r >= l + 1 + spread(diff(w_s,w_b)), so l <= r-1; at l = r-1 every w_s is at Hamming distance 1 from both
  w_0 and w_1, which are at distance 2 (distance 1 is impossible: a common neighbour of two words at distance 1 does
  not exist), and two words at distance 2 have only 2 common neighbours, fewer than the 4 heads. (The span filter
  alone also gives 0 assignments for d7 r=8 l=7, d8 r=8 l=7.)
* l = 1, 2: no assignment (d=7, 8 need >= 7 distinct words; rejected) [checked].
* The l=3 results below are [checked for chi != 0 members only: span pruning uses the exchange element <10|h|01>].
  The real (chi = 0) member of each family is not covered.
* d=8, r=9, l=3: **no survivor** (complete DFS, 1886 s; `lb_d8_r9_l3_firstrun.txt`) [numerical, single run, not
  reproducible from committed code]: the run used a pre-commit code version (c00e44b0 plus uncommitted "full interior
  checks"); its rejection rule is stricter and independent of w, so it covers every w > 0, but the replay with the
  committed code (W_MAX=1000) did not finish (see ../adversary/ATTACK_ROUND3.md).
* d=7, r=8, l=3: **no survivor** (complete DFS, 628 s; `lb_d7_r8.jsonl`) [checked, chi != 0]. Rerun by adversary
  round 3 with w unbounded (W_MAX=1000, committed code): 0 survivors, so it holds for every w > 0 [checked by
  adversary round 3, see ../adversary/ATTACK_ROUND3.md].
* d=8, r=9, l = 4..7 and d=7, r=8, l = 4..6: **not completed**. The DFS has ~10^4 two-letter roots per l with
  subtrees of ~20 s each (rejection rate of the partial checks is low because the residuals of a multi-parameter
  family often can vanish), i.e. hours to days of CPU; runs were stopped at the end of the session budget.

So **it is open** whether the sparse d=8 wall/chiral bond or the d=7 trimer admits a codeword compiler below
range 10 / 9. Nothing found below. Effective local dimension: for d=8, wall positions and the charge are conserved;
for d=7, markers move (WWb <-> bWW via heads) and only the cyclic parity sequence is conserved. In both cases a C_inv compiler must reproduce the whole parent ring (all sectors), so all d letters need distinct words.
A "sector compiler" reproducing only the selected wall sector (2 wall letters, 6 bulk letters at period b) is a
different object (outside C_inv, and akin to blocking a b-site cell); it was not analysed.

## Reproduce (from this folder, OMP_NUM_THREADS=1)

* `python3 bonds.py` (s). `python3 literal_family.py d8 8 14 1 1.0 0.5,1,2,4,5` (s; L=15..18 take up to ~1 min, ~1-3 GB;
  L=21 needs > 12 GB). Output `lit_family.jsonl`.
* `python3 legal_only.py d8 4 1` (~1 min), `python3 legal_only.py d7 4 1` (~10 s). Output `legal_only.jsonl`.
* `python3 lbrun.py d8 9 3 3` (~30 min) etc.; output `lb_<bond>_r<r>.jsonl`.
