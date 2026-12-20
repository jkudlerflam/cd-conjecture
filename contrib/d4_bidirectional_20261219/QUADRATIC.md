# The interference of the two shifts is exactly quadratic

**[Proved, fixed-ring leading operator.]** Use the
[four-state two-route bond](HANDOFF.md), with its
spacing, isolated ground frames, even $n\ge2$ and
$J\ge3$ cells. One may also use the
[asymmetric real hop](../d4_domain_reader_20261219/ASYMMETRIC.md#eight-reversible-moves)
and a fixed group field as in the
[terminal polynomials](../d4_crossings_20261219/README.md#terminal-polynomials).
Require invertible hops and positive species-zero
ground weight at both ends. For the group field
the physical shift of a path's constant energy
must be retained until the two lengths are combined.

Then [the entire return (6)](HANDOFF.md#return-at-fixed-tape-length)
is scalar plus a free Majorana coupling. Interference
between an [ordinary extension](../d4_domain_reader_20261219/SHIFT.md)
and its endpoint-conditioned counterpart yields
a transfer across **different** tapes. Here
we establish the form without a crossing assumption.

## Four local contractions

At either end omit its subscript for a moment.
Use $P_n$ for the path ground projector and $E_n$
for its energy. Set $f_k=\exp[-s(K_k-E_n)]$,
$s\ge0$. In the $n$-bit ground frame define
$$
 \begin{aligned}
 X_E&=P_n (J^n)^\dagger f_{n+1} F^n P_n,\\
 X_D&=P_n J^{n-1} f_{n-1}(F^{n-1})^\dagger P_n.
 \end{aligned}
$$
These use the two different inserted bits of (5)
at the two ends. Use the
[common Clifford coordinates](../d4_domain_reader_20261219/PAYLOAD.md#a-common-real-coordinate-system)
with $\alpha_i=Z_{<i}X_i,\ \beta_i=Z_{<i}Y_i$,
$\Pi=Z_1\cdots Z_n$. Project the beta modes to
their open-chain ground state. Each of the
diagonal variants $JJ,FF$ in either contraction
is then scalar. The mixed contractions are
$$
 \begin{array}{c|cc}
      &\text{left end}&\text{right end}\\ \hline
 X_E & E_L &-\Pi E_R\\
 X_D & D_L+T_L &-\Pi(D_R+T_R).
 \end{array}                                                     \tag{7}
$$
Here $E_j,D_j$ are real linear combinations of
$\alpha_i$ and $T_j$ are real linear combinations
of products $\alpha_i\alpha_k\alpha_l$, $i<k<l$.
The $E_j,D_j$ in (7) are operator-valued functions
of $s$, with the path energy denoted separately
by $E_n$. In particular the singles are Hermitian
and the triples anti-Hermitian.

Each extension block by itself can grow with $s$.
Products with the indicated deletion blocks decay
by the two-length gap. Write $e_j,d_j$ for the
coefficient vectors of $E_j,D_j$ respectively.
The transfer in common data coordinates is
$$
 B=\int_0^\infty (e_R d_L^t-d_R e_L^t)\,ds,\qquad
 -\frac{16}{121}\sum_{i,k} B_{ik}
            (i_{\rm im}\Pi\alpha_i)\otimes\alpha_k              \tag{8}
$$
per neighboring pair, with $\Pi$ on the first tape.
Indeed the cross product before adding the adjoint
in the positive inverse form of $S_+$ is
$i_{\rm im} X_{E,R}^\dagger\otimes X_{D,L}$,
and for $S_-$ it is
$-i_{\rm im} X_{D,R}^\dagger\otimes X_{E,L}$.
Since $\Pi$ anticommutes with all odd monomials,
the two additions of adjoints kill every triple.
Using full tape parity strings gives the free
link with the usual closing parity twist. This
is where the relative phase in (5) matters.

## Frames and endpoint matrices

Use the prefix gauge of the reader. A terminal
block of any real spectral function of a path
has form
$$
          \begin{pmatrix} A&r\\ r&D\end{pmatrix},
$$
with real scalars and a real vector $r=\alpha(y)$.
This follows by the terminal Schur recursion
and residues. The terminal component of a ground
isometry can be written in local coordinates
as $\sqrt{\rho}(1,u)^t$ with $\rho>0$ and $u$
a real vector. Here and below $1$ stands for the
identity on data. To see this use the ground
residue and take the species-zero coordinate as
frame. Passing from this frame to the common one
rotates all $\alpha$ vectors orthogonally and
preserves $\Pi$ and each $\beta$. Indeed in the
[rotation proof](../d4_domain_reader_20261219/PAYLOAD.md#a-common-real-coordinate-system)
the two lifts of the same terminal direction
differ by a rotation fixing $Z_c$. Its action
on species zero is an even Clifford rotation
of the $\alpha$'s. This also follows with the
[polar factorization of a real hop](../d4_domain_reader_20261219/ASYMMETRIC.md#why-the-payload-calculation-survives).
The commuting $Z_c\beta_i$ are identified with
$\beta_i$ in these frames.

In either extension let $T$ be the hopping
**towards** the extra endpoint, in prefix gauge.
Write
$$
                   T=\begin{pmatrix}a&b x\\ c x&d\end{pmatrix},
$$
where $x$ is the new edge Majorana. Use the
transpose of the forward real hop at the left
end and the forward real hop at the right end.
When a fixed bit is added to one side without
crossing it, the old path at the right extension
has all its energies shifted by minus the group
field. At the left extension the shift is plus
the field. Denote this constant by $\delta$.

## Extension calculation

For the mixed contraction use $f_{n+1}=(z-K_{n+1})^{-1}$
temporarily. The old-to-new resolvent block factors
as the old resolvent, the backward hop $T^\dagger$
and the new terminal resolvent. On the fixed bit
of $J$ the old resolvent at the ground input gives
$(z-E_n-\delta)^{-1}$. The left inserted bit
zero makes the extra prefix sign trivial, and
the right inserted bit one is still beyond the
prefix. Thus the new terminal column at species
zero has entries $A$ and
$$
       k X_*+Z_* r\quad\text{on the left},\qquad
       k\Pi X_*+r\quad\text{on the right},
$$
where $*$ denotes the added bit, $x=X_*$ or
$\Pi X_*$ respectively, $k$ is real at real $z$
and $r$ uses the original $n$ bits. The map $F_L$
takes species $s$ to zero with added bit $1-s$.
The map $F_R$ takes it to zero with added bit $s$
and multiplies by $1,-\Pi$ for $s=0,1$ because
the new prefix is complete.

On the left, contracting the added bit after
$T^\dagger$ gives the species matrix
$$
   M=\begin{pmatrix}
        -c r&a A+c k\\ b A+d k&d r
      \end{pmatrix}.
$$
On the right the same calculation gives
$-\Pi Z_c M$ with the corresponding local inputs.
Sandwiching by the terminal column and multiplying
by $\rho/(z-E_n-\delta)$ gives on the left the
vector proportional to
$$
        -c r+[(a+b)A+(c+d)k]u+d u r u .
$$
Use $u r u=2(u\cdot r)u-\|u\|^2 r$. On the right
one gets minus $\Pi$ times this formula. Taking
residues gives the first row of (7).

The $FF$ contraction is scalar since the upper
diagonal entry at the new terminal is scalar
and $F$ is isometric on the old endpoint. For
$JJ$ use the old-block resolvent identity with
a correction through $T^\dagger G_{\rm new}T$,
where $G_{\rm new}$ is the new terminal block.
This sandwich has scalar diagonals and a vector
on the off-diagonal by the fresh-edge recursion.
Taking the fixed bit kills the fresh coordinate
and leaves a real old vector. Its two contractions
with $u$ add by anticommutation to a scalar.
This proves the diagonal assertions for extension.
## Deletion calculation

Now $*$ is the removed bit, $x$ its Majorana
among the $n$. Denote by $J_*$ the insertion of
that fixed bit at the old terminal and $F_*$
the terminal part of $F$. The ground equation
determines the wavefunction away from the
$n$-path endpoint from its terminal value.
Thus in $X_D$ one contracts
$$
      T J_*
        \begin{pmatrix}A&r'\\r'&D\end{pmatrix} F_*^\dagger
$$
between the $n$-path terminal amplitudes. The
middle matrix is the terminal block on $n-1$
bits for the spectral function
$$
       \frac{\exp[-s(K_{n-1}-E_n)]}{E_n-\delta-K_{n-1}} .
$$
The denominator is invertible by strict subpath
lowering. On the left $r'=Z_* r$ in the extended
Majoranas, on the right $r'=r$. The vector $r$
is orthogonal to $x$. Write $\Pi'$ for the parity
of the retained bits, so on the right
$x=\Pi' X_*$ and $\Pi=\Pi' Z_*$.

Only the species-zero input column of
$J_* G F_*^\dagger$ survives. On the left
its two entries before applying $T$ are
$$
   \binom{ A |0\rangle\langle1|+r' |0\rangle\langle0|}
         {r' |0\rangle\langle1|+D |0\rangle\langle0|}.
$$
Since $Z_*=-i_{\rm im}x\beta_*$, any term with
one $Z_*$ apart from active vectors and $\Pi$
vanishes after the beta projection. Indeed beta
parity is fixed there, and it commutes with
$\Pi$ for even $n$. Use
$|0\rangle\langle1|=(1+Z_*)X_*/2$ to obtain
$$
                     \tfrac12\binom{A x+r}{r x+D}.
$$
On the right the column before applying $T$ is
$$
   \binom{ A |1\rangle\langle0|-r \Pi' |1\rangle\langle1|}
         {r |1\rangle\langle0|-D \Pi' |1\rangle\langle1|}.
$$
Using $|1\rangle\langle0|=(1-Z_*)X_*/2$ gives
$-\Pi Z_c$ times the previous reduced column.
This factor commutes with $T$.

The left answer is consequently
$$
 \frac{\rho}2\,[a(A x+r)+b x(r x+D)
                 +u\{c x(A x+r)+d(r x+D)\}] .
$$
Use the corresponding coefficients and prefix
$-\Pi$ on the right. There are only grades one
and three as claimed. The vector part of $u x r$
is $(u\cdot x)r-(u\cdot r)x$.

For deletion $FF$ use the same old spectral
function without the energy denominator.
The species-zero entry of $F_*G F_*^\dagger$
has diagonal-in-bit part $(A+D)/2$ after
dropping the single $Z_*$. On the left its
off-diagonal-in-bit part is $r' X_*=Z_*r x$.
On the right it is
$r\Pi'(|1\rangle\langle0|-|0\rangle\langle1|)$.
Both vanish after beta projection. For $JJ$
use the old spectral function with squared
denominator. Inserting the fixed bit on both
sides gives half the old extended Clifford
block, up to terms with one $Z_*$. This is
because the fixed bit has $Z_*=+1$ on the
left, where the old off-diagonal vector on the
extended space is $Z_*r$, and $-1$ on the
right, where it is $r$. The sandwich by $T$
and $T^\dagger$ leaves scalar diagonals and
a vector off-diagonal, which compresses to a
scalar as before. This proves (7) and (8).
## Checks

Run `OPENBLAS_NUM_THREADS=1 python3 quadratic.py`
here with NumPy, under one second. The [script](quadratic.py)
tests both ends on two- and four-bit paths with
symmetric and asymmetric hops, including a field
in the latter case. It builds the extensions in
the physical basis and checks the two diagonals
and mixed contraction at three heat times against
the formulas above. For the extension resolvent
factor use the spectral divided difference
$[f(x)-f(E_n+\delta)]/(x-E_n-\delta)$, with a
derivative at equality by continuity. The tests
avoid coincident arguments. These are local
checks independent of spacing at the test points.

Codex GPT-6, 2026-12-19. No independent review.
