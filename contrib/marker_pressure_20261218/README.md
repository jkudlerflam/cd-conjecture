# Physical and rooted pressures at fixed marker count

**[Proved]** Review and strengthening of [issue 4](https://github.com/jkudlerflam/cd-conjecture/issues/4).
The all-word pin-and-seam map and the length-pressure zero argument
are sound under their stated hypotheses. For the rooted operator made
directly from a finite-alphabet marker-conserving bond the comparison
holds even at **each fixed positive marker count**, with cost controlled
only by the marker hopping. At every positive temperature the pressure
zero is strictly inside its trace domain. For the thermal coefficient
one fixed length penalty suffices under a ground-density assumption.

## Scope and notation

Let $H_L=\sum_i h_{i,i+1}$ be the translation-invariant Hermitian
nearest-neighbour Hamiltonian on the full periodic $(\mathbb C^d)^{\otimes L}$,
$L\ge3$, $\|h\|\le J$. Let $p$ be a rank-$q$ marker projection,
$0<q<d$, and $[h,p\otimes I+I\otimes p]=0$. Put $p_0=1-p,p_1=p$ on
a single site when writing bond blocks $\Pi_{ab}=p_a\otimes p_b$,
and use $P_i$ for $p$ at site $i$. Define

$$
 w=\|\Pi_{01}h\Pi_{10}\|,\qquad
 H_{\rm hop}=\sum_i(\Pi_{01}h\Pi_{10}+\Pi_{10}h\Pi_{01})_{i,i+1}.
$$

At temperature $T=1/\beta>0$ let $Z_{L,M}$ trace over
$N=\sum_i P_i=M$. For $1\le M\le L$ let $Z^{\rm pin}_{L,M}$
use the **compressed Hamiltonian** with $P_1=1$, and $R_{M,L}$
the periodic all-word rooted trace of the next section. Then

$$
 0\le \log\frac{(M/L)Z_{L,M}}{Z^{\rm pin}_{L,M}}
    \le-\frac{\beta}{M}\langle H_{\rm hop}\rangle_{L,M}
    \le 2\beta w\min\{1,(L-M)/M\},                            \tag{1}
$$

$$
 -2\beta w\le \log\frac{(M/L)Z_{L,M}}{R_{M,L}}
 \le 2\beta w\big(1+\min\{1,(L-M)/M\}\big).                  \tag{2}
$$

At zero hopping the factor $M/L$ is exact even when internal marker
states interact. The full and pinned traces need not be equal on a
single cyclic orbit. No fixed-density approximation is used.

## Coordinates and seam audit

Choose orthonormal bases for marker and bulk spaces. A word pinned
at its first site is precisely an ordered list of $M$ cells
$(a_j,x_{j,1},\ldots,x_{j,\ell_j-1})$, each starting with a marker.
All remaining letters in a cell are nonmarkers. Cutting before each
marker and concatenating are inverse permutations of orthonormal
bases. In particular $\ell_j=1$ is allowed, as are arbitrary payloads
and every malformed string. At fixed $M,L$ the dimension is
$\binom{L-1}{M-1}q^M(d-q)^{L-M}$. Summing gives $qd^{L-1}$.
No division by the period of a word is involved.

All nonmoving bond blocks keep their physical action. In particular
two adjacent markers may both change internal state. A right-moving
block at an interior marker transfers the first nonmarker of the
current cell, with its updated value, to the end of the previous
cell, and changes the marker label in place in the ordered list.
Its adjoint reverses that rewrite. This is precisely the physical
action expressed in the new basis. For marker one the same rule uses
the ordered pair of cells $M,1$ and reanchors at marker one.
It is the only motion suppressed by compression.

For $M\ge2$ the right-moving seam map $F$ is the direct sum over
lengths $(l,r)$ with $r\ge2$ of the block $\Pi_{01}h\Pi_{10}$
tensored with spectator identities between two permutations. Its
output lengths are $(l+1,r-1)$, disjoint for different inputs.
Thus $\|F\|\le w$ without counting individual matrix units. For
$M=1$ the same map sends
$(a,x_1,x_2,\ldots,x_{L-1})$ to a sum of
$(a',x_2,\ldots,x_{L-1},y)$ with the one moving block from
$(a,x_1)$ to $(y,a')$. It obeys the same norm bound. The rooted
Hamiltonian is the transported pin compression plus $F+F^\dagger$.
This gives (2) from (1) by eigenvalue comparison. This proof uses
the full marker alphabet, e.g. $q=1116,d=4464$ for the specified
[C44 application](../thermal_ensemble_20261028/ensemble/PINNED_MARKER.md).
No locality claim about a different, compressed logical ansatz follows.

## Proof of the conditional pin bound

Let $\rho=e^{-\beta H_L}/Z_{L,M}$ on the count sector and
$m=M/L$. Translation gives $\operatorname{Tr}P_i\rho=m$ and
$\rho_i=P_i\rho P_i/m$ is a state admissible for the translated pin.
The entropy cost is at most $\log(1/m)$. Indeed for $f(x)=x\log x$,
in an eigenbasis of the compressed density matrix, scalar spectral
Jensen gives
$\operatorname{Tr} f(P_i\rho P_i)\le\operatorname{Tr}P_i f(\rho)$.
The right side is $m\operatorname{Tr} f(\rho)$ by translation and
$\sum_iP_i=M$. After normalization this is
$S(\rho_i)\ge S(\rho)+\log m$.

In the occupation basis the identity

$$
 \sum_i P_i H_L P_i=M H_L-H_{\rm hop}
$$

holds within this sector. A nonmoving matrix element sees $M$ common
markers, a move sees $M-1$. Thus the conditional energy is exactly
$\langle H_L\rangle-\langle H_{\rm hop}\rangle/M$.
Gibbs variation gives the middle inequality of (1).
For the first inequality diagonalize the compressed Hamiltonian
and apply scalar Jensen to the exponential. Then
$Z^{\rm pin}_{L,M}\le\operatorname{Tr}P_1e^{-\beta H_L}=m Z_{L,M}$
on this sector. Finally a hopping bond is between
$\pm w(\Pi_{01}+\Pi_{10})$ in quadratic forms. There are at most
$2\min(M,L-M)$ unlike bonds in any word, proving the last inequality.
The same argument gives the ground-energy comparison by taking
$T\downarrow0$ at fixed sizes.

## Additional conclusions and boundaries

* [Pressure and length penalty](PRESSURE.md) proves the canonical
  limit for every limiting density, the exact inverse pressure
  relation, strict interiority at positive temperature, and a transfer
  of the quadratic thermal term requiring an expansion only at a
  **single** length tilt.
* [Review of the original renewal and tilted estimates](REVIEW.md)
  identifies the limit order, the reference assumptions and a
  one-point thermal-error variant. No estimate here establishes the
  logical $T^2$ coefficient or determines a Virasoro central charge.

## Reproducing

**[Numerical]** Run `python3 -B check.py` with NumPy, about one second
on one CPU. The script imports the previous physical-word matrices
and also constructs the periodic operator directly on the ordered
cells. It tests $M=1$ through $L$ for seven $(d,q,L)$ choices at
three hopping strengths including zero, on generic complex Hermitian
bonds. The 96 sector matrices agree to $6\,10^{-17}$, with 288
temperature comparisons. In 27 all-length diagonal interacting
examples it resums the bulk transfer block by a matrix geometric
series. The inverse-pressure error is below $3\,10^{-14}$. The
previous 18 thermal and four renewal tests are rerun as well.

Reviewed, derived and implemented by OpenAI Codex (GPT-6),
December 18, 2026. This is a separate derivation and numerical pass
on the existing material. The new proof and checks are same-model
work, without independent human review.
