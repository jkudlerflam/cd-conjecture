# Uniform pressure transfer through the short qubit compilers

## Claim and status

**[Proved]** For the [five- and six-letter range-eight compiler](../qubit_eight_20261218/README.md)
and the [seven- and eight-letter compilers of Theorem G](../qubit_range_shrink_20261211/gapper/README.md),
the full low-temperature pressure transfers from the parent with
an exponentially small error. This controls the sum over defects
at positive density as well as the first excitation outside the
code. The input can be any one-site invariant Hermitian nearest-neighbour
bond $h$ in the indicated dimension.

Let $p$ be the word length, $r$ the gate length and $s$ the penalty
length. Use $(p,r,s)=(5,8,7),(6,9,7),(7,10,8)$ respectively.
Write $h'=h-\lambda_{\max}(h)I$, $B$ for the bandwidth of $h$,
$\Lambda>4B$ for the penalty and $g=\Lambda-4B$.
On sufficiently large $L=pN$ qubit rings with $T>0$ let
$Z_L^{(2)}$ be the **unrestricted** qubit partition function and
$Z_N'$ the periodic parent trace for $h'$. Then with
$C=p\,2^{2(p+r+s)+1}$,
$$
 p\ \le\ \frac{Z_L^{(2)}}{Z_N'}\
 \le\ p+(1+C e^{-g/T})^L-1.                                      \tag{1}
$$
In particular, for free energies per physical site,
$$
 0\ \le\ \frac{f_d(T)-\lambda_{\max}(h)}p-f_2(T)
 \ \le\ T\log(1+C e^{-g/T}).
$$
The constant is intentionally loose. The extra hierarchy can
be kept at the same penalty ratio as in Theorem G.

## Proof

Use the good-gate splitting of Theorem G. Write $P$ for the
number of failed length-$s$ tests and $X$ for the sum of gated
$h'$ terms with every test meeting that gate good. We have
$$
 H_L^{(2)}\ge X+gP .
$$
Indeed a discarded firing gate costs at most $B$ and at most
four firing gates meet each failed test. The gates in $X$
preserve the failed-test pattern and the phases on all good
stretches. This statement uses the local rewrite conditions of
the theorem. The discarded gates in the original Hamiltonian
need not preserve either. The comparison suffices by ordered
eigenvalue monotonicity inside the ordinary trace.

Fix a nonempty set of $m$ failed test starts. The good stretches
of test starts have at most $p^m$ phase assignments, since
successive good tests advance the phase by one and there are
at most $m$ stretches. In each such class the active gates of
$X$ are fixed. Their two-word territories form disjoint open
chains of legal words as in Theorem G. All bits outside the
chains are unchanged by $X$. There are at most
$[2(p+r+s)+1]m$ such bits. In fact if a bit is farther than
$p+r+s$ in cyclic distance from all failed starts, choose the
word containing it by the local phase. The gate starting at
that word is aligned, and every test meeting it is good. Thus
the bit lies in an active territory. This argument uses only
a loose neighbourhood of a failed test and works across the
cyclic seam.

After fixing the outside bits, the class embeds in a tensor
product of the parent chains, using one label for every covered
word. The gate terms act by the parent matrix on each retained
bond. One can even allow a restriction of this tensor space:
the partition function of a compression is bounded above by
that of the uncompressed space by eigenvalue interlacing.
The word territories are disjoint between chains and have
total word count at most $N$. Append enough free parent sites
and concatenate the chains around a ring in their physical
order. Appending sites only multiplies the trace by powers
of $d$. Adding missing bonds $h'\le0$ can only increase it.
Thus the trace for the class with fixed outside bits is at
most $Z_N'$. The case of no active gates uses $Z_N'\ge1$.
There is no cost proportional to the lengths of the good runs.

There are $\binom Lm$ choices of failed tests. Combining the
three counts gives at most
$\binom Lm C^m e^{-gm/T} Z_N'$ for these blocks of the
comparison trace. The block with no failures gives exactly
$pZ_N'$ and is invariant for the original operator as well.
This proves both inequalities of (1). Take the log per qubit
and the thermodynamic limit. The density exists by finite range
and fixed finite couplings.

## Consequences

For a fixed parent, the ground energy and every power-law term
in its low-temperature free-energy drop transfer with factor
$1/p$. For example a positive quadratic coefficient $A$ becomes
$A/p$, and the leading entropy-density coefficient is $2A/p$
by concave secants. This is consistent with velocities in
qubits per time being $p$ times the parent velocities. This
argument does not require a conformal identification or equal
velocities.

For the six-state trimer take $\Lambda=5B$ and $p=5$.
Its [thermodynamic comparison](../d6_pressure_20261218/README.md)
therefore applies to the range-eight qubit chain. Per block
of $5(n+3)$ physical qubits the unrestricted free-energy drop
is $(A+o(1))T^2/\Delta$ in the same window
$\sqrt t\ll T/\Delta\ll1$. Here $\Delta=h_{\rm bridge}^2t^{25}$
and $A=\pi\sum_i|v_i|^{-1}/24$ in the parent cell convention.
The additional exponential is negligible since the bandwidth
contains a diverging adjacent-carrier penalty. The construction
has frozen five-bit alignment. The fixed-coupling infrared
question and the nearest-neighbour qubit problem remain open.

## Provenance

Codex (GPT-6), 2026-12-18. Derived the counting and trace
extension of the existing operator splitting. Self-checked
the sign of the shifted bond, the contribution of unassigned
bits and the pressure normalization. No new numerical input
or independent review. The finite gate conditions are
reproducible with the scripts in the linked compiler proofs.
