# Low-temperature entropy and field response for a simple qubit bond

## Claim

**[Proved]** Consider the physical one-site uniform nearest-neighbour
Hermitian qubit chain
$$
 H=\sum_i |v\rangle\langle v|_{i,i+1},\qquad
 \langle v|=(0,-1,1,g),\qquad 0<|g|<\infty
$$
with $g$ fixed, in particular $g=1$. Write
$N=\sum_i |1\rangle\langle1|_i$. No conservation of $N$ is
assumed. Take the thermodynamic limit first, with open or
periodic boundaries. For **each** of the following positive
quantities $X(x)$ one has
$$
 \log X(x)=-\sqrt{2\log 2\,\log(1/x)}
                   +O_g(\log\log(1/x)) \qquad(x\downarrow0).    \tag{1}
$$

* At temperature $x$ take the log partition function per site
  (pressure divided by $x$), entropy per site or $\langle N\rangle/L$.
* At zero temperature for $H-xN$ take the negative ground energy
  per site divided by $x$, or $\langle N\rangle/L$ in any
  ground state.
* At energy density cutoff $x$ for $H$ take $L^{-1}$ times
  the logarithm of the number of eigenvalues at most $xL$,
  counted with multiplicity.

All bounds apply to the liminf and limsup individually. Thus
no uniqueness or differentiability assumption is needed.
The entropy goes to zero more slowly than any positive power
of temperature. This is an explicit nonconformal low-temperature
law at microscopic $d=2$. A diverging entropy-to-temperature
ratio here does not give a large Virasoro central charge.

## Two block sizes

Use the [open-chain gap and interior trial](../qubit_jordan_20261218/EXTENSION.md).
For each sufficiently large block of length $M$, let $P_M$
denote the open zero projector. Its rank is $M+1$ and
$P_M N_M P_M\le C_g P_M$ for the block occupation $N_M$.
For the latter, multiply each weight in the proof of the
extension norm bound by $|T|$. The resulting sum is bounded
by a constant since
$\prod_{j\ne i}(1+z/(|g|^2|i-j|^2))\le e^{zS}$ at any
fixed real $z>1$, and $|T|^2$ is bounded by a constant
times $z^{|T|-1}$. The input single-particle norm does
not exceed the total norm.

Put $A=1/(2\log 2)$, $u=\sqrt{\log(1/x)/A}$.
Choose integers $M_\pm$ by rounding $\exp(u\pm C\log u)$.
For $C=C(g)$ sufficiently large, the open gap on $M_-$
sites is at least $x M_-^3$, and $M_+$ sites support a unit
trial of energy at most $x/4$, with at least two occupations
in every word and vacuum on both ends. In fact the gap lower
bound and trial upper bound have logarithms
$-A(\log M)^2+O_g(\log M\log\log M)$. Enlarging $C$ absorbs
the error and the displayed polynomial factors.
Both lengths have logarithm $u+O_g(\log u)$.

## Lower bounds by independent choices

Tile long chains with $M_+$ blocks. Choose the vacuum or
the interior trial on each, leaving any extra sites in
the vacuum. They are orthogonal, all bonds joining blocks
annihilate the resulting space, and the compressed block
Hamiltonian is diagonal since it annihilates the vacuum.
Thus $n$ complete blocks give a $2^n$ dimensional subspace
of energy at most $nx/4$. The variational eigenvalue
principle gives at least this many states below $xL$ and
a log partition function at least $n(\log2-1/4)$.
The entropy is at least the log partition function by
nonnegativity of $H$. Occupying every block gives
$\langle H-xN\rangle\le -7nx/4$. This proves lower
bounds of order $1/M_+$ for all quantities except thermal
occupation. In the field problem nonnegativity of $H$
gives a matching lower bound on occupation directly.

## Upper bounds by dropping positive bonds

Drop bonds between $M_-$ blocks. The log partition function
can only increase by eigenvalue ordering, and each full
block contributes at most
$$
       \log(M_-+1+2^{M_-} e^{-M_-^3}).
$$
A leftover interval costs at most $M_-\log2$. Hence the
thermal log partition function per site is at most
$O_g((\log M_-)/M_-)$ in the thermodynamic limit.
Use the same bound at temperature $2x$. For a Gibbs state
at $x$, the Gibbs variational inequality at $2x$ gives
$S_x\le 2\log Z_{2x}-\log Z_x$ since
$S_x=\log Z_x+\langle H\rangle_x/x$.
This is the required entropy upper bound.
For the count at energy $xL$, use temperature $xM_-$
instead. Its block bound has $e^{-M_-^2}$ in place
of $e^{-M_-^3}$, and the exponential counting inequality
adds only $1/M_-$ to the per-site logarithm.

For any state of mean energy density $e$, the orthogonal
decomposition by $P_M$ and $\|N_M\|\le M$ give on each
full block
$$
      \langle N_M\rangle\le2 C_g+
                   2M\,\langle H_M\rangle/\operatorname{gap}H_M .
$$
Sum and divide by $L$, keeping $M=M_-$ fixed while $L$
grows. The result is bounded by
$2C_g/M+2M e/\operatorname{gap}H_M+o_L(1)$.
Here $e\le x$ in the field ground problem by comparison
with the vacuum, and $e\le x\log 2$ in the Gibbs state
by the entropy bound and $Z_x\ge1$. Thus the occupation
is $O_g(1/M_-)$ in both cases. This also bounds the
negative field ground energy divided by $xL$.

Finally, for mean occupation density $\rho$ the entropy
per site is at most the binary entropy of $\rho$, by
subadditivity, onsite dephasing and concavity.
It is therefore at most $\rho\log(e_{\rm Euler}/\rho)$.
The entropy lower bound forces thermal occupation at least
a constant times $1/(M_+\log M_+)$ for small $x$.
All these estimates give (1).

## Zero-energy density

A translation-invariant infinite-chain state with exactly
zero energy density must be the vacuum. Each finite interval
has zero expectation of its open Hamiltonian and hence at
most $C_g$ particles in expectation, uniformly in length.
Translation invariance forces zero one-site occupation,
which fixes every finite marginal. This is compatible with
many low-energy states at arbitrarily small positive energy
density.

## Provenance and reproduction

Codex (GPT-6), 2026-12-18. Analytic proof from the interval
estimates and block trials. The asymptotic in (1) is derived
without finite-size fitting. No independent review is claimed.
