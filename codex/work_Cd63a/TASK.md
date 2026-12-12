# Is the doubling constant C(d) finite? Prove it or disprove it (Cd63a).

You are working alone on one research question. Read only the files in this directory and write only inside it. Do not run network commands. There is no time limit. Work until you have a proof, a disproof, or a precise account of where each route you tried stops.

## Setting

A one-site translation-invariant nearest-neighbour chain H_L = sum_x h_{x,x+1} on a ring of L sites with local dimension d, h a Hermitian d^2 x d^2 matrix. M is the gauge-optimized half-spread of the bond,

    M = min over alpha, o of (lambda_max(h') - lambda_min(h'))/2,   h' = h + alpha 1 + o (x) 1 - 1 (x) o,

which leaves every ring Hamiltonian unchanged up to a constant. E_L is the ring ground energy and e_0 the infinite-chain energy per site. When the infrared is a finite set of CFT sectors with central charges c_a and velocities v_a, the Casimir coefficient is A = sum_a c_a v_a, with E_L = e_0 L - pi A/(6L) + o(1/L) and L (E_{2L} - 2 E_L) -> pi A/4. The conjectured replacement for the Latorre–Sierra bound c <= d - 1 (which is false at large d in this project) is A <= pi M log_2 d.

The target is

    C(d) = sup over bonds h with M(h) > 0 and over L >= 2 of L (E_{2L} - 2 E_L)/M,

where only the positive part matters (frustrated lengths make E_{2L} - 2E_L negative, which is harmless). If you need to restrict L to "vacuum-compatible" lengths, give that phrase a precise meaning and say why the restriction is necessary.

## What counts as an answer

(P) A proof that C(d) is finite for every d, with any explicit function of d, however fast it grows. Equivalent and also acceptable: an O(1/L) join, meaning a construction of a 2L-ring trial state from two copies of the L-ring ground state (or from its marginals) with energy at most 2E_L + K(d) M/L. A proof at d = 2 for every qubit bond also counts as a major partial result.

(D) A disproof, namely a family of nearest-neighbour bonds at one fixed d along which L(E_{2L} - 2E_L)/M (or A/M) is unbounded. Standard: explicit Hamiltonian, controlled perturbation theory and renormalization group, numerics calibrated against exactly solvable references. A harmonic velocity ladder c_k = 1, v_k of order M/k for k = 1, ..., N already gives A of order M log N.

A partial result is worth reporting only if it lies on the path to (P) or (D): a lemma the proof needs, an obstruction showing a route cannot work, or a construction whose failure point is located precisely.

## What is already known (read the files)

1. `_STATUS.md`, the project summary. Section "A replacement bound" is the relevant one.
2. `_REPORT_bound_rounds.md`, every round on this bound: §9.68 to §9.109, then §9.207 (C200 to C204), §9.210 (Cd62), §9.211 (Cd62b). Do not repeat a route these sections record as ruled out (in particular C125's crossed-channel no-go in §9.88, the unfiltered level counting of C115, and exact convexity, which fails near the ferromagnetic point of XXZ).
3. `_C201_PROOF.md`, Theorem A of C201: for every d, sup_h (L e_0 - E_L)/M -> 0 and the positive part of (E_{kL} - k E_L)/M -> 0 uniformly in the bond, by joining ring marginals with the rotated Petz recovery map of Junge–Renner–Sutter–Wilde–Winter at a scale chosen by chain-rule decoupling. The rate is a tower of exponentials. Its stated obstruction: each recovery-map join costs the square root of an information quantity, giving at best L^(-x/(2x+1)) on conformal ring states; a join with O(1/L) trace-norm (or energy) error is the missing estimate. A red team found the d = 4 antisymmetric construction defeats the full-window decoupling step (2.2) on polynomial spans, but not joins that decouple only end sites, control only the observables the two connecting bonds pull back to, or reconnect rather than decouple.
4. `_Cd62_PROOF.md`, the previous attempt at this exact question (GPT-6.2 Astra, effort max). It proved an explicit ferromagnetic-strip constant at d = 2 and a velocity budget for second-order cell constructions, and stopped because a general bond has neither the ordered Bethe counting equation nor a cell representation.

In brief: the bound is proved for quasi-free chains (A <= 2M, sharp), classical and commuting chains, independent XX stacks, WZW sectors tied to on-site symmetries, the exchange class at every d at zero interaction, Potts at Q = 3, 4, and the whole d = 2 U(1) class (XXZ plus DM along z plus field). No chain checked so far violates A <= pi M log_2 d. The known c > d - 1 constructions (d = 9, 10, 11, 13, 4464) have velocities that fall geometrically across sectors, so A stays bounded while c grows.

## Two observations from earlier rounds

1. Partition functions and every infrared consistency condition (modular invariance, crossing, positivity) are invariant under rescaling each sector's velocity together with its moduli, so none of them can produce M on the right-hand side. M has to enter through an operator inequality for h at the scale of the ring.
2. Every known obstruction is a long-crossover effect. A proof has to bound the doubling defect at length L using only data at length L, or must survive a z = 2 to z = 1 crossover.

## Suggested directions (not binding)

- The O(1/L) join. Given the L-ring ground state psi_L, build a 2L-ring state whose energy exceeds 2E_L by O(M/L). Cutting one bond of each copy and reconnecting costs O(M) at the two seams; the task is to spread or cancel that cost. Ideas worth testing: twist the seam by a local unitary averaged over a window of length ell and optimize ell (a Bloch-type or Lieb–Schultz–Mattis-type variational argument controls energy changes of order 1/ell); use the ring's own translation and reflection to choose a seam where the reduced state is nearly a product; or work with Gibbs states at temperature of order M/L and the ratio R_L(beta) = log[Z(L,beta)^2/Z(2L,beta)].
- Make the bond bottleneck rigorous: a velocity-resolved count N(u) = sum_{v_a >= u} c_a <= B(d)(M/u)^p with p < 1 gives A <= B(d)(4e)^(1-p) M/(1-p).
- For (D), look for a fast tower: sectors produced at bounded perturbative order whose velocities decay only polynomially, and decide whether the d^2-dimensional bond bottleneck forces geometric decay.

## Deliverables

- `PROGRESS.md`, kept current while you work.
- `RESULT.md`. Outcome first, (P), (D) or neither. Then each claim tagged [proved], [numerical], [heuristic] or [assumed].
- `PROOF.md`, the complete proof or construction, every step checkable by hand. State every external theorem you use with its exact hypotheses and a citation.
- Python check scripts (python3, numpy, scipy) in this folder for every numerical claim, with one line in `RESULT.md` saying how to run each. Exact diagonalization on small rings (L up to about 12 at d = 2, 8 at d = 3) is a useful sanity check of any inequality you claim.

If the target is false or ill-posed as stated, say so and give the corrected statement. No probabilities, odds or percent-confidence anywhere. Plain prose, no em-dashes.
