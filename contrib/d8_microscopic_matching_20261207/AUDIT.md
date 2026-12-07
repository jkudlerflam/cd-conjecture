# Independent checks of periodic-sector matching

December 7, 2026. **[Checked.]** This audit covers the eight-state
period-$(n+3)$ wall sector with at least three cells, at fixed $n$ and
fixed finite carrier and weak-control parameters. The interaction test
uses $n=2$, $a=4$, $w=1/2$, $D=64$ and unit express termination.
[Normal form](NORMAL_FORM.md) · [Exact local coefficient](COEFFICIENT.md)

## Charge and endpoint excursions

The 16 undirected off-diagonal entries of the physical chiral bond
impose five independent linear constraints on eight additive on-site
charges. Bulk count, wall count and the charge vector
$(0,2,-1,1,-1,1,0,1)$ span their kernel over the rationals, in the
order $0,1,A,B,X_A,X_B,P,Q$. A short literal history is

$$
 P010\ \longrightarrow\ QA10\ \longrightarrow\ QB00\
 \longrightarrow\ Q0B0\ \longrightarrow\ PBB0.
$$

Each step has nonzero bond amplitude and total charge two. The number
of letters $1$ falls from one to zero at the conversion. On return to
a pinned all-data word the total charge equals twice the interior
occupation. The $Q$-wall rotation, carrier inverses and endpoint
projectors all preserve this charge. These facts prohibit anomalous
matrix elements in any code-to-code history. [Physical bond](../d8_wall_band_20261204/bond.py)

The physical data exchange mixes a zero endpoint and an occupied
adjacent bit at order $\tau=t^{12}$. In one cell write $Z$ for the
pinned data projector, $p$ for the remaining data block, $d$ for the
number of occupied endpoints and $W$ for the unit exchange. Acting
on a pinned word, $pWZ$ produces one occupied endpoint. Its position
fixes the return hop uniquely. Hence

$$
 ZWp(d|_p)^{-1}pWZ=n_0+n_{n-1}
$$

on the $n$ interior bits, counting the sole bit twice when $n=1$.
The exchange-only second-order energy in the isolated pin problem is
$-\chi^2\tau^2(n_0+n_{n-1})/\lambda$, of order $t^{19}$. The
checker reconstructs $pWZ$ from the literal exchange on all 30
pinned words for $n=1,2,3,4$. In the full operator the joint endpoint
rotation includes its $O(\tau/\lambda)=O(t^7)$ generator. Other
endpoint couplings can contribute beyond order twelve.

## Independent interaction witness and closing sign

The local checker inverts one $64\times64$ scalar pair tree by
Gauss–Jordan elimination modulo $1009$. It applies each species
conversion to its ordered data bit with the prefix parity and includes
the full left-tape parity on the left $X_A$ source. In this gauge,
for $R=K_0^{-1}$ on two carriers, source $S$ and conversion $V$,
the diagonal at order $g^{2j}$ is minus the $R$-quadratic form of
$(VR)^jS|b\rangle$. This implementation is independent of the
literal-word coefficient contraction. The four words use orbitals
$(L_0,L_1,R_0,R_1)$.

| Pinned word | $g^0$ residue | $g^2$ residue | $g^4$ residue |
| --- | ---: | ---: | ---: |
| 0000 | 28 | 81 | 399 |
| 1000 | 28 | 81 | 266 |
| 0010 | 28 | 81 | 689 |
| 1010 | 28 | 81 | 398 |

The mixed diagonal $d_{1010}-d_{1000}-d_{0010}+d_{0000}$ is
$851\bmod 1009$ at $g^4$. All rational denominators exist at this
prime, as witnessed by inversion of the reduced tree. Constants and
one-body terms have zero mixed diagonal. Every other edge in a ring of
at least three cells sees at most one of the two varied bits. This is an
interaction of order $\lambda^2g^4=t^{14}$ in the stated normal-form
gauge. A change of basis inside the code can change individual
coefficients. [Independent finite-field checker](audit_check.py) ·
[Exact word calculation](coefficient_check.py)

For a hop crossing the closing bond of a ring, the two complementary
Jordan–Wigner strings have combined occupation $N-1$ in an
$N$-particle word. The physical two-cell spin sign equals the globally
ordered fermion sign times $(-1)^{N-1}$. The checker compares both
actions on all 384 allowed intercell moves for a three-cell, two-orbital
ring. Omitting the twist gives 64 wrong signs.

## Audit of the uniform and infrared claims

* Distinct upper-wall rotations have disjoint three-site physical
  supports for $n\ge1$. After the $U$ term is conjugated explicitly,
  its local remainder is $O(Ux^3)=O(\lambda x)$ for
  $x=\sqrt{\lambda/U}$. Conjugating the bounded physical terms costs
  $O_n(x)$. The cell rotations differentiate $H_0$ before bounding
  the commutator series. This keeps the $U$-sized on-site norm out
  of the constant. The endpoint generator preserves the all-data
  projector on the union of overlapping supports. Its commutator with
  an $A_X$ annihilating that block still annihilates it on both
  sides. The two-carrier return is even in $g$ by species parity.
  These steps give a pinned interaction remainder $O_n(t^{14})$
  and a possible defect-mixing remainder $O_n(t^{15})$, uniformly
  in ring length. [Normal form](NORMAL_FORM.md)
* Pair-sum separation rules out a neutral momentum-conserving quartic
  with different incoming and outgoing unordered Fermi-branch pairs.
  It allows the forward density interactions. For example the six
  momenta $(-1,1,5,13,29,39)2\pi/101$ have 21 distinct unordered
  pair sums including doubles. The first two sum to zero, and
  $-1+5+39=1+13+29$. The first relation would allow a
  translation-invariant anomalous pair without the exact charge
  symmetry. The second permits a neutral six-field process. These
  phases test a logical implication independently of the physical
  band certificate.
* A local reset to the code can change physical charge. The direct
  lower bound obtained this way minimizes over all charges in the
  prescribed wall sector. An exact charge tilt and charge-preserving
  trial states yield the canonical leading energy at a regular filling.
  Fixing a density constrains one total occupation. Keeping all Fermi
  edges at predetermined momenta requires control of their individual
  self-energy shifts. [Energy and filling](LOW_ENERGY.md)
* I checked the occupied-projector jump determinant, its sectorial
  invertibility, the integer Rényi factorization, the half-line Hankel
  trace norm and the limiting measure at nearly empty and nearly full
  interval modes. These give the $F/3$ von Neumann coefficient for
  the negative-band state. Applying it after a fixed-window weak-coupling
  limit preserves that order of limits. A fixed-positive-$t$ microscopic
  compact unitary Virasoro $c$ requires a further infrared theorem,
  including control of velocities. [Free-state proof](FREE_ENTROPY.md) ·
  [Block Toeplitz theorem, Corollary 2.4](https://arxiv.org/pdf/2307.00825)

## Reproduction and provenance

The coordinator launched the dedicated auditor as GPT-6.2 Astra with
max reasoning. I sent the endpoint and charge challenges to the
coefficient and normal-form researchers, checked their derivations and
independently reproduced the rational coefficient JSON byte for byte.
The coordinator and I exchanged checks of the energy and entropy
arguments. The tests ran locally in under one second each. No Typhon job
was submitted by the auditor. The tests use NumPy, python-flint 0.9.0
and the repository's physical bond modules. Run from this directory.

~~~sh
python3 -B audit_check.py --output /tmp/d8-matching-audit.json
cmp /tmp/d8-matching-audit.json audit_check.json
python3 -B coefficient_check.py --output /tmp/d8-matching-coefficient-replay.json
cmp /tmp/d8-matching-coefficient-replay.json coefficient_check.json
~~~
