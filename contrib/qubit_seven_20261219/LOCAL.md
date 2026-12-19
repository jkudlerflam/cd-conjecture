# A uniform local comparison for all three short simulations

**[Proved, including finite support checks.]** For parent
dimension $d=3,4,5$ take the [short schemes](SHORT.md) at
$d=3,4$ and the weighted version below at $d=5$. The respective
word lengths $p$ are $4,5,5$ and the interaction supports $r$
are $5,6,7$ consecutive qubits. Let $h$ be any fixed Hermitian
nearest-neighbour parent bond and take a fixed solution of the
linear synthesis equations. Constants can depend on these
choices. They are uniform when $\|h\|\le1$ and the minimum
Euclidean norm solution is used, since the matrices of the
fixed linear systems have full row rank.

On every sufficiently long $L=pN$ qubit ring, at large $U$,
let $Z_2,Z_d$ be the full physical and $N$-site parent traces
at the same temperature $T>0$. With $\epsilon=C/\sqrt U$,
$$
 p e^{-\epsilon L/T}\le Z_2/Z_d
 \le e^{\epsilon L/T}\big[p+(1+C e^{-U/(3T)})^L-1\big].      \tag{4}
$$
In particular for free energies per site after the thermodynamic
limit, including the limit $T=0$,
$$
 |f_2(T)- f_d(T)/p|\le C/\sqrt U + CT e^{-U/(3T)}.
$$
For arbitrary physical units one can apply the theorem to
$h/b$ and multiply the entire simulation by $b>0$.
For $b\ge\|h\|$ this gives uniform errors
$Cb/\sqrt U+CT e^{-bU/(3T)}$, with dimensionless $U$.
These estimates incur a density error even at zero temperature.

## Weighted seven-site scheme

Keep the word list, middle strings, fixed matrix, allowed
variable entries and full row ranks of [the five-state
proof](README.md). Use a **single** high cost $Q$ on
length-seven strings. Give zero to legal factors and one
to all others except the following, in the order indicated
$$
 \begin{array}{c|ccccc}
  \text{string}&0100100&0111011&1100001&1100101&1111001\\
  \text{cost}&2&2&4&2&4 .
 \end{array}
$$
The weights were found by linear optimization on the
neighbourhood constraints. Each middle string has a
constant total cost on the full ring, in the old order
$$
                  (9,7,10,11,11,8,11,10).
$$
This is an [integer check](check.py) on **every** allowed
output and all exterior words. For each middle $s$ multiply
both emissions by the square root of this cost $w_s$,
leaving $F$ unchanged. Remove the separate $\sqrt U P$
term of the original version. Thus for all three schemes
the physical interaction has the form
$$
           H=U Q+\sqrt U\,G+\Sigma F ,
$$
where $Q$ is a translated sum of nonnegative diagonal
tests, $G$ the sum of weighted emissions and adjoints.
The term counts stay within the previous upper bounds.
At $d=5$ there are 73 bad seven-site strings, all
charged at the high scale. The relative cost of
nonzero entries of that penalty is at most four.
The simulation as a whole still uses a large hierarchy.

The kernel of $Q$ consists of the $p$ alignments of the
whole parent space. The same Schur calculation as in the
[short schemes](SHORT.md) gives the fixed-size spectral
statement since the weights cancel the high denominators.

## Local operator bounds

Let $P$ now count bad starts without weights. Include a
parent term on the segment spanning the two data strings
and their separator only when the entire neighbourhood is
good and the segment is aligned. For example require
all tests within $20r$ of the start to pass. Write $X$
for this cut sum with the original $h$, without an energy
shift. On such a stretch all phases are determined, and
replacing the data preserves every test that sees them.
It also preserves phases, since the rewrite extends to
a word concatenation with that alignment. A sufficiently
long good stretch always has such an extension. Every
word touching the rewrite is included in the stretch.
Hence $X$ preserves the whole bad set and the phases on
all good stretches.

There is a bounded-depth circuit $W$, changing a marginal
on $k$ sites by at most $C k/\sqrt U$ in trace norm, with
the full operator bounds
$$
 X+U Q-C\sqrt U\,P-\epsilon L
       \ \le\ W H W^\dagger\ \le\
 X+U Q+C\sqrt U\,P+\epsilon L .                                \tag{5}
$$

To construct it, take each directed emission divided by
its total output cost $w_s$, **including** the weight
$\sqrt{w_s}$ in the numerator, restricted at the input to
a good neighbourhood of radius $5r$. Subtract its adjoint
and sum to obtain $S$. Only tests meeting the changed
bits can change cost. Hence $G+[S,Q]=R$ consists of the
omitted emissions and their reverses. Both endpoints
of each such entry have a nearby bad test, the input by
the cutoff and the output by the forbidden middle string.
Consequently $|R|$ in quadratic form is bounded by $C P$,
using $2|ab|\le |a|^2+|b|^2$ on each local entry.

Use the [palindromic local rotations](../small_marker_order_20261219/ROTATIONS.md)
for $S/\sqrt U$, colouring the bounded support intervals
with a bounded number of colours on the ring. To second
order conjugation gives
$$
 W H W^\dagger
   =U Q+\sqrt U R+\Sigma F+\tfrac12[S,G]+\tfrac12[S,R]
                               + O(L/\sqrt U).
$$
Indeed each local term has a bounded causal cone.
The first two Taylor coefficients for the unitary
are $S,S^2/2$ by reversing the layer order, and the
third-order remainder on each local term before its
prefactor is $O(U^{-3/2})$. Telescoping the same gates
on a sample gives the trace-norm bound.

On two locally good endpoints the order-one operators
give exactly $X$ after grouping by link. Here are the
locality details. Expand commutators only for overlapping
supports, and use a larger fixed buffer, for example
$100r$, for the two endpoint tests in this argument.
An outer $R$ kills a clean endpoint. For $[S,G]/2$,
the two clean endpoints can be extended to legal rings.
They have the same alignment on the buffer by an
unchanged factor of length $r-1$ or longer outside the
moves. Thus the common intermediate can come only from
the same link and middle, because the separator is
changed. Its coefficient from the two orders is the
negative Gram return, with both halves having the
same denominator. All pairs of emissions at that link
have overlapping supports and are included. With $\Sigma F$
the local matrix is exactly the synthesized bond. This
computation includes diagonal entries. One can group
the two direct windows and all same-link products by
their common separator, using the separator position
in each emission rule, before comparing with $X$.
All other products vanish between clean endpoints.

Every remaining order-one local entry therefore has
at least one endpoint with a nearby failure. A term of
bounded modulus costs at most $C\sqrt U$ on that endpoint
and $C/\sqrt U$ on the other by the two-by-two form
bound. The number of local terms and entries charging
one failure is bounded independently of length. This
proves (5).

## Traces and ordered levels

On perfect blocks $X$ gives the $p$ copies exactly.
On a nonempty failed set of size $m$ there are at most
$p^m$ choices for the good phases. Within a class the
active sites of $X$ form disjoint open runs of parent
words, since only full words in good stretches enter
the retained bonds. All but $C_0 m$ qubits are covered
by these words. In fact farther than $30r$ from any
failed start, a qubit belongs to a word whose adjacent
bond tests all pass in the required buffer. This leaves
at most $2^{C_0 m}$ choices of outside bits. Once fixed,
the block embeds into the tensor product of the retained
chains. Each partial configuration of the retained words
can be rewritten freely since the surrounding tests
pass. A compression would also suffice by interlacing.

As in the [exact compiler pressure estimate](../qubit_pressure_20261218/README.md),
fill the missing parent sites arbitrarily and join
the runs in order. Their count and the number of
added sites are both $O(m)$. Adding unused sites
increases the unrestricted trace before inserting
their bonds. The full parent operator differs from the
open sum on the enlarged space by at most $C_h m$ in
norm, including for bonds of either sign. Thus each
defective class has trace for $X$ at most
$e^{C_h m/T}Z_d$ and bottom at least $E_d-C_h m$,
where $E_d$ is the periodic parent minimum.

In the lower operator bound in (5), $UQ-C\sqrt U P$
pays at least $U m/2$ on this set, leaving $U m/3$
after joining at large $U$. Sum over the
$\binom Lm$ choices and use ordered eigenvalue
monotonicity. The upper operator bound on perfect
blocks supplies the opposite inequality by interlacing.
This proves (4). Likewise the ordered qubit levels
whose corresponding repeated parent levels lie below
$E_d+U/3$ differ from those parent levels by at most
$\epsilon L$. Extra levels cannot enter below
$E_d+U/3-\epsilon L$.

## Reproduction

Codex GPT-6, 2026-12-19. No independent review.
Use `compile_bond(h, weighted=True)` in
[seven.py](seven.py). Run `python3 check.py --literal`
and `python3 short.py --literal` with NumPy for all
support and synthesis checks including the two
seven-site choices, under one second each locally.
[Seven-site output](checks.txt) and [shorter output](short.txt).
The trace bounds use the proofs above.
