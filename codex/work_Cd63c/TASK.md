# The doubling constant beyond U(1) at d = 2: XYZ and the qubit bonds without a conserved charge (Cd63c)

You are working alone on one research question. Read only the files in this directory and write only inside it. Do not run network commands. There is no time limit. Work until you have a proof or a precise account of where each route you tried stops.

## Setting

A one-site translation-invariant nearest-neighbour qubit chain H_L = sum_x h_{x,x+1} on a ring of L sites, h a Hermitian 4 x 4 matrix. M is the gauge-optimized half-spread of the bond,

    M = min over alpha, o of (lambda_max(h') - lambda_min(h'))/2,   h' = h + alpha 1 + o (x) 1 - 1 (x) o,

which leaves every ring Hamiltonian unchanged up to a constant. E_L is the ring ground energy. The quantity to bound is

    Q_L(h) = L (E_{2L} - 2 E_L)/M,

positive part only, uniformly in L >= 2. If the infrared is a finite set of CFT sectors with central charges c_a and velocities v_a, then Q_L -> pi A/4 with A = sum_a c_a v_a, and the conjectured bound is A <= pi M log_2 2 = pi M.

Up to a local unitary and the gauge above, every qubit bond is

    h = sum_{a} J_a sigma^a (x) sigma^a + D . (sigma (x) sigma)_antisym + (b/2) . (sigma (x) 1 + 1 (x) sigma),

that is XYZ couplings (J_x, J_y, J_z), a DM vector D and a uniform field b: nine real parameters.

## Where things stand (details in `_REPORT_bound_rounds.md` and `_STATUS.md`)

- U(1) class (J_x = J_y, D and b along z): sup Q_L is finite on every bond (§9.207, §9.210), with constants 0, 6.91, about 10^20, 4078 and 10781 across Delta = J_z/J_x.
- Quasi-free class (bonds that are quadratic after Jordan–Wigner, which includes XY in a transverse field, any J_x, J_y with J_z = 0 and b along z, D along z): A ≤ 2M, sharp.
- Classical and commuting bonds: C = 0.
- Everything else is open, in particular the zero-field XYZ chain with J_x, J_y, J_z all distinct, XYZ with a DM vector along a principal axis, and the generic bond with field.

## Target, in order of preference

1. (Main) Prove sup_L Q_L(h) ≤ K with an explicit K for the zero-field XYZ chain, all (J_x, J_y, J_z), every L >= 2 (state what happens for odd L and for frustrated signs). The chain is Baxter-integrable (eight-vertex model), but its ring ground energies are not given by an ordered counting equation of the XXZ type, so the XXZ proofs do not transfer directly. Useful facts you may prove or cite with exact statements: the Baxter TQ relation and its Bethe-type equations for even L, the Jordan–Wigner map to free fermions on the XY plane J_z = 0, the map of XYZ to XXZ with a boundary twist on the lines where two couplings coincide, the Peschel–Emery / disorder-line constructions where the ground state is a product or simple MPS, and the fact that the gapped XYZ ground state has Q_L -> 0 exponentially. A proof that combines a uniform-in-L bound near each critical line (where the chain reduces to XXZ) with an exponential bound in the gapped bulk, with every constant explicit, would be ideal.
2. Extend to XYZ plus a DM vector along a principal axis (a twist), or plus a field along a principal axis (no longer integrable in general, so a perturbative or variational argument is needed).
3. Any general d = 2 statement: either a proof that sup_L Q_L(h) is finite for every qubit bond, or a family of qubit bonds along which sup_L Q_L/M is unbounded.

A partial result is worth reporting only if its constants are explicit and its hypotheses are stated exactly.

## Deliverables

- `PROGRESS.md`, kept current while you work.
- `RESULT.md`. Outcome first, then each claim tagged [proved], [numerical], [heuristic] or [assumed].
- `PROOF.md`, the complete proof, every step checkable by hand. State every external theorem you use with its exact hypotheses and a citation.
- Python check scripts (python3, numpy, scipy) for every numerical claim, including an exact-diagonalization check of the final inequality on random XYZ bonds (L up to 12 against 2L as far as feasible), with one line in `RESULT.md` saying how to run each.

No probabilities, odds or percent-confidence anywhere. Plain prose, no em-dashes.
