# Cross-team audit of the seven-state finite seed

2026-11-28 UTC. **[Independent exact scalar and
band check; physical control projections proved; no microscopic CFT
theorem.]** Auditor `/root/independent_audit`, requested `gpt-6-astra`,
reasoning `max`. Team A's newer seven-state seed is more decisive than
its initial eight-state proposal for this checkpoint. Both proposals
retain their own parameters and hypotheses.

## Actual sources and scope

Opened Team A's `INTERFACE.md`,
`compression_rules/{exact_seed7.py,exact_seed7.json,bond7_chiral.py}`,
`candidate_checks/{bond8.py,full_fock8.py,bond7_background.py}`,
`independent_audit/audit_d7.py`, and `SELECTION.md`.

The seven physical states are `L0,L1,R0,R1,W,A,B`. The proposed seed uses
the antisymmetric port

    +|B A><W W|−|A B><W W| + h.c.,

the usual single-rail walks and A↔B conversion, L1/R1 fields, and
equal complex LL/RR bit swaps. The swaps are new physical operators,
not a renaming of the old seven-state deletion. They preserve the
orientation of every site. Consequently they preserve each forbidden
LR indicator and each frozen boundary projector. Their complex phase
does not change this statement.

The initial d=8 proposal instead has one XA express state and asymmetric
ports `WW↔XA B` and `WW↔B A`. Its rule support preserves the same local
grammar, charge and head number. This supplies no reason to import the
two-express d=9 Gram identity, and its current n=1 zero-field symbol has
no roots before readout compensation. This audit establishes no d=8
band theorem from that observation.

## Independent rational reconstruction of the d=7 n=2 hopping

The path has three carrier vertices and mass two. Set

    H=2I−Adj(path_3),     K=H⊗I+I⊗H.

The path adjacency has eigenvalues 0,±sqrt(2), so K is annihilated by

    p(x)=(x−4)[(x−4)²−2][(x−4)²−8]
        =x⁵−20x⁴+150x³−520x²+816x−448.

It follows directly that

    R=K⁻¹=(K⁴−20K³+150K²−520K+816I)/448.

This is a different computation from Team A's rational matrix inversion.
The auditor's script verifies `p(K)=0` and `KR=I` exactly, uses the
literal endpoint source `|2,0>`, and contracts the two active conversion
rows/columns. It obtains exactly

    T=[[-4071/1404928, −1367/702464],
       [−12343/702464, −9/1024]].

All four entries agree with Team A's saved values. This independently
checks the scalar coefficient. Team A's separate full-Fock audit links
this coefficient to the literal model; its numerical reconstruction was
read, not re-executed by this auditor. The two levels remain distinct.

## Actual physical control projections

The n=2 W-clock ground-state probabilities are exactly `(1/4,1/2,1/4)`.
An L1 field therefore projects to diagonal payload weights `(3/4,1/4)`.
The total L1+R1 field projects to the identity on the one-particle space.
The LL swap acts only when the clock is at the right endpoint, and the
RR swap only at the left endpoint. Equal complex swaps of amplitude
kappa therefore project to one-particle upper offdiagonal `kappa/2`.

Thus the four physical real controls mu, eta, Re kappa and Im kappa span
every Hermitian 2 by 2 onsite matrix at leading order. In particular an
imaginary physical swap `+2i delta` gives upper offdiagonal `+i delta`.
The sign agrees with the displayed physical matrix unit
`|L1 L0><L0 L1|` and the ordering of the payload flavours.
The coefficients displayed here are in units
`W=lambda² g² |v_0 v_2|²=lambda² g²/16`. The physical background
fields and swaps must be multiplied by W when comparing with T;
they are not unscaled order-one additions to the microscopic bond.

This surjectivity is special to the finite n=2 statement. For arbitrary n
the same two fields and equal complex swaps span at most four real
directions in the onsite logical matrix; swaps only connect neighboring
payload bits. Allowing separate complex LL/RR amplitudes gives at most
six directions. Neither description spans arbitrary Hermitian n by n
matrices at n≥3. This is an obstruction to an *arbitrary-onsite-matrix*
transfer argument, not an obstruction to a specially chosen all-n family.

## Independent chiral root and pair-sum certificate

Write `S=(T+Tᵀ)/2`, `a=(T12−T21)/2=1/128`. The actual rational hopping
has det S<0 and det T<0, with `det T=det S+a²`. Team A chooses a real
onsite matrix for which the reciprocal determinant is

    C[r²−(cos k−c0)²],
    C=−4 det T>0, r=2/3, c0=1/5.

This identity follows independently by diagonalizing the real symmetric
S: `|S|=(tr(S)S−2 det(S)I)/sqrt(tr(S)²−4det(S))`, setting
`rho²=a²/(−det S)`, `x0=(1−rho²)c0`, and
`epsilon²=4[rho²+(1−rho²)(r²−rho² c0²)]` in
`M=epsilon |S|−2x0 S`.

Explicitly, the two eigenvalues of S have opposite signs. In their real
orthogonal eigenbasis the determinant of
`epsilon |S|+2S(x−x0)+2iA y`, where A is the antisymmetric part of T,
is

    (−det S)[epsilon²−4(x−x0)²]−4a² y²
      =(−det S)[epsilon²−4((x−x0)²+rho²(1−x²))].

Substituting x0 and epsilon² gives
`4(−det S)(1−rho²)[r²−(x−c0)²]`. Since
`det T=det S+a²`, its coefficient is precisely `C=−4det T`.
This derives the reciprocal identity from the actual implementable M.

Adding upper offdiagonal `+i delta`, with `delta=1/10000`, gives

    det h(k)=C[r²−(cos k−c0)²]−4a delta sin k−delta².

The auditor reconstructs the rational quartic after `u=tan(k/2)`, checks
that substitution at exact rational points, and isolates four roots
from separate rational starting brackets. Four disjoint sign changes
exhaust a quartic, so all four roots are simple. Exact interval images
under `z=(1−u²+2iu)/(1+u²)` enclose all ten unordered pair products.
Rectangular complex interval arithmetic, independently implemented,
proves that every two such boxes are disjoint, with a certified chord
distance greater than **1/5**. A less rounded bound is 0.2035454645.
The root-angle decimal displays are

    −2.1193978533, −0.4608333182, 0.5959486784, 1.9842824930.

This confirms finite leading-band nonresonance of the chiral seed.
The exact rational data and the source-file hash are in
[team_a_exact.json](team_a_exact.json). Reproduce with
`python3 contrib/unbounded_minimality_20261128/audit/team_a_exact.py`;
the standard-library calculation takes about 0.004 seconds. No cluster
job or many-body finite-size extrapolation was needed.

The compared Team A output is preserved verbatim in
`inputs/team_a_seed7_20261128.json`, SHA-256
`208bfd40f174b2dd78a2b89dccf12493942d04d262a0ebf728f7b49499e33d13`.
The default check uses that immutable snapshot so reproduction does not
depend on another team's uncommitted or later modified files. Optional
`--compare-live` also verifies that the original peer path still matches.

## Further independent scope checks

Team A's zero-port selection argument was checked algebraically. The A
parity gauge changes a crossed-bit sum; LL/RR swaps preserve that sum,
so the active and W cell Hamiltonians at zero conversion remain gauge
copies differing by Delta even with the complex backgrounds. The one-head
conversion is a matching, of norm at most |g|. Thus its uniform active
comparison `E_active≥E_W+Delta−|g|` is valid. The convexity/length-selector
and background norm allowance in `SELECTION.md` also have the stated
compatible-ring, zero-port scope. They do not prove nonzero-port selection.

Team A reports that the *reciprocal* seed's generated quartic lies outside
its tested weak-coupling irrelevant basin. This auditor has not reproduced
that RG computation, and does not mark its numerical coefficient checked.
The chiral certificate addresses the momentum resonance by changing a
physical coefficient; it is a different seed. The reciprocal failure
must not be combined with a success claim at the chiral parameters.

The following remain open for the chiral microscopic seed: control of
higher conversion/port corrections, nonzero-port thermodynamic ground-sector
selection, volume-uniform matching, interacting infrared stability and
identification of a compact unitary CFT. A finite leading n=2 symbol is
neither unbounded c nor a counterexample to c≤d−1 at d=7. An all-n route
would additionally need a theorem for the restricted physical control
profiles, rather than freely assigning an n by n readout matrix.
