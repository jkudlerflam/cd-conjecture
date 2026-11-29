# Cross-team audit: what the seven-state background controls can implement

2026-11-28. **[Proved projected-control statement; small full-Fock checks.]**
Independently derived by Team B researcher 1. Researcher 2 independently
obtained the matched-swap profiles; Team B's auditor separately reproduced
the rational two-flavour hopping and chiral root certificate. This is
complementary to their computations and does not rerun the microscopic
carrier elimination.

Sources inspected: Team A's [interface](../../unbounded_smaller_d_20261128/INTERFACE.md),
[exact seed](../../unbounded_smaller_d_20261128/compression_rules/exact_seed7.py)
and [literal/Fock auditor](../../unbounded_smaller_d_20261128/independent_audit/audit_d7.py).
Those sources use the seven physical letters
`L0,L1,R0,R1,W,A,B`. Adding background swaps and separate L1/R1
fields does not add a physical state. It changes the actual Hamiltonian,
so the earlier seven-letter deletion scan is not a test of this seed.

## 1. Exact projection, at arbitrary cell length

Let a cell contain `n` payload bits and one vacuum head, with orthonormal
code states

\[
|b_0\cdots b_{n-1}\rangle_{\rm code}
=\sum_{j=0}^n v_j
 |L_{b_0}\cdots L_{b_{j-1}}W R_{b_j}\cdots R_{b_{n-1}}\rangle,
\quad \sum_j|v_j|^2=1.
\tag{1}
\]

Assume this vacuum clock is independent of the bit word. Set
`p_j=|v_j|^2`. For the unbiased head walk used by Team A,

\[
p_j=\frac{2}{n+2}\sin^2\frac{\pi(j+1)}{n+2}.
\tag{2}
\]

Denote by `f_i` the logical fermion at bit position `i`, with the
ordinary increasing-position Jordan-Wigner convention. Direct projection
of the physical L1 and R1 populations gives

\[
PN_LP=\sum_i\gamma_i f_i^\dagger f_i,
\qquad
PN_RP=\sum_i(1-\gamma_i)f_i^\dagger f_i,
\qquad
\gamma_i=\sum_{j=i+1}^n p_j.
\tag{3}
\]

For a swap of logical neighbours `i,i+1` to be a physical LL swap,
the head must lie to their right, `j>=i+2`. For a physical RR swap,
it must lie to their left, `j<=i`. The projected forward-swap weights
are therefore

\[
\ell_i=\sum_{j=i+2}^n p_j,\qquad
r_i=\sum_{j=0}^i p_j,\qquad 0\le i\le n-2.
\tag{4}
\]

There is no action when the head lies between the two bits. A hop
between neighbouring logical fermions has no intervening occupation
string, so these identities hold on the **whole** `2^n`-dimensional
Fock code, not just the one-particle subspace.

In the convention where a forward physical swap sends `01` to `10`
with coefficient `kappa`, independent complex LL/RR strengths implement

\[
\begin{aligned}
M_{ii}&=\mu+\eta\gamma_i,\\
M_{i,i+1}&=\kappa_L\ell_i+\kappa_R r_i,\\
M_{i+1,i}&=\overline{M_{i,i+1}},\qquad
M_{ij}=0\quad(|i-j|>1).
\end{aligned}
\tag{5}
\]

Here physical L1 and R1 field coefficients are `mu+eta` and `mu`.
For matched swaps `kappa_L=kappa_R=kappa`, this simplifies to

\[
M_{i,i+1}=\kappa b_i,\qquad b_i=1-p_{i+1}.
\tag{6}
\]

A fixed pre-existing carrier self-energy would add a fixed matrix to
this control space; it would not increase its number of independent
directions. Team A's equal-gap antisymmetric-port seed reports zero
combined onsite self-energy at leading conversion order at `n=2`.
We do not assume that cancellation at arbitrary `n` merely from the
saved finite matrix.

## 2. Why the two-flavour construction is legitimate

For `n=2`, `(2)` is `(1/4,1/2,1/4)`. Thus

\[
\gamma=(3/4,1/4),\quad \ell_0=r_0=1/4,\quad b_0=1/2,
\qquad
M=\begin{pmatrix}\mu+3\eta/4&\kappa/2\\
\bar\kappa/2&\mu+\eta/4\end{pmatrix}.
\tag{7}
\]

Every Hermitian `2x2` matrix is available. The inverse control map is

\[
\eta=2(M_{00}-M_{11}),\qquad
\mu=M_{00}-3\eta/4,\qquad \kappa=2M_{01}.
\tag{8}
\]

Consequently the real onsite matrix used in `exact_seed7.py` is a
literal first-order compression of physical fields and swaps. The
chiral addition `M_01 -> M_01+i delta` requires a matched imaginary
swap coefficient `Im kappa=2 delta`, with the adjoint coefficient its
complex conjugate; Hermiticity is preserved. This is an actual control,
not an independently assignable entry in an abstract logical matrix.

## 3. Exact limitation beyond two flavours

For any strictly positive clock probabilities, `gamma_i` decreases
strictly. Thus the diagonal subspace in `(5)` has dimension two for
`n>=2`, and dimension one for `n=1`. If `n>=3`, `ell_i` decreases
strictly and `r_i` increases strictly over at least two positions;
the two positive vectors cannot be proportional. Therefore:

| Allowed physical control family | Real dimension at `n=1` | At `n=2` | At `n>=3` |
| --- | ---: | ---: | ---: |
| Two fields, matched real LL/RR swaps | 1 | 3 | 3 |
| Two fields, matched complex LL/RR swaps | 1 | 4 | 4 |
| Two fields, independent real LL/RR swaps | 1 | 3 | 4 |
| Two fields, independent complex LL/RR swaps | 1 | 4 | 6 |

In particular the matched complex seed cannot implement a generic
Hermitian `n`-by-`n` onsite matrix when `n>=3`. Even the independent
complex-swap extension is limited to dimension six and is tridiagonal.
At `n=3`, for example, `M_02=0`, and the symmetric clock gives
`gamma_0+gamma_2=1`, `gamma_1=1/2`, hence

\[
M_{00}+M_{22}=2M_{11}.
\tag{9}
\]

An arbitrary matrix-function prescription such as an absolute-value
matrix `|Sym T|` cannot be imported at general `n` unless it is shown
to satisfy these literal control restrictions, or additional physical
rules are supplied and checked.

This is a controllability statement, **not** a root-count no-go. A
four-parameter family can have `2n` simple Fermi points for every `n`
without spanning all Hermitian matrices. Proving or disproving that
property for the actual `T_n` and the profiles `(3),(6)` remains a
valid smaller-alphabet research route.

## 4. Physical scale and the finite-cluster limitation

The saved `T` and `M` are normalized leading coefficients. If
`alpha^4=|v_0v_n|^2`, their physical common scale is

\[
W=\lambda^2 g^2\alpha^4.
\tag{10}
\]

The physical L1/R1 field and LL/RR swap coefficients must therefore
be `W` times those in `(5)-(8)`. At `n=2`, `alpha^4=1/16`, so
`W=lambda^2 g^2/16`. Reading the reported `mu≈0.02671`,
`eta≈-0.01359`, `Re kappa≈0.02251`, or `Im kappa=0.0002` as
unscaled microscopic coefficients would change the clock/carrier
problem underlying the saved `T`.

At a fixed cell size with an isolated auxiliary gap, finite-cluster
analytic perturbation theory gives the following conservative types
of corrections, with finite **model- and cluster-dependent** constants:

- Next conversion terms have size `O(lambda^2 g^4)`, or relative
  `O(g^2)` after division by `(10)` at fixed `alpha`.
- A generic fourth-order port remainder has size `O(lambda^4)`, or
  relative `O(lambda^2/g^2)` at fixed `alpha`. A special cancellation
  could improve it, but is not assumed here.
- Pure background-control dressing is `O(W^2/gap)`, or relative
  `O(W/gap)`. Insertion of a background control in a port resolvent
  gives terms of size `O(lambda^2 W)` with the requisite gap powers.

Accordingly a finite-cluster existence ordering is to fix the logical
band point and positive tolerances, take `g` small, and then take
`lambda` sufficiently small relative to `g`. The selected microscopic
cell pattern must also survive the resulting perturbation compared
with its actual selector gap. The original `a=2` scalar carrier is
not a uniform gap prescription as `n` grows: its least eigenvalue
is `2-2cos(pi/(n+2))`, which tends to zero. That is permitted for an
`n`-dependent family, but must be budgeted afresh at each `n`.

None of these finite-cluster orders gives a thermodynamic CFT or a
volume-independent remainder. Many-cell elimination, sector selection,
all actually generated interactions, and compact conformal matching
remain separate tasks. The successful two-flavour seed establishes a
concrete compression route, not unbounded central charge.

## Reproduction

[TEAM_A_controls.py](TEAM_A_controls.py) projects the fields and swaps
directly from physical words, independently of Team A's builders. It
checks the whole Fock code through `n=5`, and the control ranks through
`n=8`, using only the Python standard library. Output is
[TEAM_A_controls.json](TEAM_A_controls.json). The script is lightweight
and does not perform a many-body carrier diagonalization or claim a new
microscopic central-charge measurement.
