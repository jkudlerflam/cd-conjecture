# Checking the finite-cell hypotheses

**[Proved]** This is a new review of [C47 §§1–5](../../codex/work_C47/PROOF.md)
against [finite-cell matching §§1–3](../direct_attack_20261028/infrared/FINITE_CELL_MATCHING.md).
The input hypotheses hold for a nonempty interval of fixed nonzero
couplings, uniformly in ring size and inverse temperature.

## Cell and local rotation

Use the [literal repeated bond](../routeA_demonstrator/cell.py) at
$D_0=D_1=1$, $\kappa_{\rm pair}=3/5$, $J_p=2$, $J_z=-1$,
$\mu=11/20$, $K=2$, and a compatible period-three $PBP$ translate
with $M\ge3$ cells. Subtract the constant $-\mu M$. There are two port
checks per 32-state cell and a port bond $\lambda V$ between adjacent
cells. In the Bell/charged basis each check kills $g=\Phi^+$ tensored
with the logical doublet. On the complement it has two isolated unit
entries and two two-by-two blocks with diagonal one and off-diagonal
$\pm3/5$. The two complement projections commute and their joint
kernel is the code $G\mathbb C^2$. Each check bounds its projection
from below by $2/5$ times that projection. Hence the cell Hamiltonian
$A$ has precisely this kernel and gap $\Delta=2/5$, attained with
one check in its lower excited state and the other pair in $g$.

The cell charge and conjugation are

$$
 Q=(Z_{pL}-Z_{sL}+Z_c-Z_{sR}+Z_{pR})/2,\qquad C=X^{\otimes5}.
$$

The conversion transfers one unit in opposite directions on the pair
and the logical qubit. Under $C$ the charged pair states exchange and
$\Phi^-$ picks up a minus sign, compensated by the sign of the other
conversion. The port bond preserves charge and conjugation. The grading
$(-1)^{1/2-Q}=Z^{\otimes5}$ gives 16 states of each parity with one
code state in each. The kernel carries $Z_c/2$ and $X_c$. A single
traceless port Pauli sends its Bell pair into the complement, so $PVP=0$
and both incident cells are excited by a source.

For an interval $X$ let $P_X$ be its all-code projection. Use the
reduced inverse of $\sum_{i\in X} A_i$ and the termwise generators in
[C47 (11)–(12)](../../codex/work_C47/PROOF.md). All projections and
inverses preserve the above symmetries. The first commutator cancels
the local off-diagonal part of $V$. The next cancels that of
$[S_1,V_{\rm diag}]+[S_1,V_{\rm off}]/2$. Therefore after the exact
rotation the operator is $\sum_i A_i+B+R$, with
$B=\lambda B_1+\lambda^2 B_2$ and **each** $B_X$ reducing $P_X$.
Off-diagonal means between the local all-code space and its full
complement. No diagonal assumption is made within the latter.

For clarity, the constants of C47 can be used as written. For the norm
$\|\Phi\|_a=\sup_x\sum_{X\ni x}e^{a|X|}\|\Phi_X\|$ the bond incidence is
$v=6e^{2a}$, since the port bond has eigenvalues $3,-1,-1,-1$.
Set $a_A=16e^a/5$, $s_1=2v/\Delta$, $t_2=12s_1v$,
$s_2=2t_2/\Delta$. The inverse costs at most $2/\Delta$ and
the commutator of ranges $r,s$ costs at most $2(r+s)$ by summing over
intersections. This verifies the generator bounds $s_1,s_2$. For
$|\lambda|\le\lambda_*=\Delta/(64v)$, $\sigma=|\lambda|s_1+\lambda^2s_2$
satisfies $\sigma\le2|\lambda|s_1$ and $4\sigma\le1/4$.
Starting at range three, the $m$th commutator divided by $m!$ costs at
most $\binom{m+2}{2}(4\sigma)^m$, by growth of at most two sites per
commutator. The sum for $m\ge3$ is bounded by $32(4\sigma)^3$.
The unused terms of the first two commutators cost the first three
terms of $C_a$ below, using $12$ for one commutator and $12\cdot16$
for two. Thus uniformly in $M$,

$$
 \begin{aligned}
 C_a&=12s_2v+96(2s_1s_2+s_2^2)a_A+384s_1^2v+
                 16384s_1^3(a_A+v),\\
 \|B\|_a&\le b_\lambda=|\lambda|v+\lambda^2t_2,\qquad
 \|R\|_a\le r_\lambda=C_a|\lambda|^3 .
 \end{aligned}                                                  \tag{1}
$$

Only the same interface returns at order two. The all-code projection
is the negative source Gram matrix in the reduced inverse. It gives
the logical bond in [C47 (7)](../../codex/work_C47/PROOF.md),
with scalar $-20505/11648$, hopping $-9/32$ and $ZZ$ coefficient
$243/11648$, all times $\lambda^2$. These are also tested below from
the uncompressed two-cell matrix. The staggered anisotropy is $27/182$.

## Symmetric massive representation and the ring seam

Pair each even excited eigenstate of charge $1/2+2k$ and energy $E$
with its conjugate. For each of the 15 pairs use four distinct modes
of energy $E/2$ and charges $(1,2k-1,-1,1-2k)$.
Map the even eigenstate to logical zero and the first two modes filled,
the odd partner to logical one and the last two filled. Map the code
to the full logical doublet with all modes empty. This is an even
isometry $J$ for the usual total grading, with exactly the original
charge under $1/2-n_{\rm log}+\sum q_s n_s$. Conjugation flips the
logical bit and exchanges the two ordered pairs of modes, preserving
the vacuum. Excited energies match, and the positive quadratic mass
has gap $g=1/5$. This verifies [C47 (18)](../../codex/work_C47/PROOF.md).

A useful additional property of this particular embedding is that
**every image vector has even auxiliary parity at each cell**.
An interaction extended by $J_X O_X J_X^\dagger$ is a sum of
auxiliary matrix units even separately on every cell, with coefficients
on the logical factors. If $O_X$ is even, every logical coefficient
is even in total. We may therefore order logical modes first, and
use auxiliary CAR on the remaining tensor factors without any intercell
strings from the auxiliaries. The logical Jordan–Wigner seam uses
**logical** parity. A local wrapping term in the even logical sector
has antiperiodic boundary condition, and in the odd sector periodic.
To see this, move the seam by whole cells. The permutation of $s$
crossing particles past the other $N-s$ has sign $(-1)^{s(N-s)}$,
cancelled by the twist $((-1)^{N-1})^s$. An even operator supported
on a proper interval is therefore represented by the corresponding
lifted interval with the fixed twist. For a full-ring support choose
one cut and the exact spin-to-Fock matrix there. This costs no more
than the full-support bound below. Conjugation exchanges the two
parity sectors for odd $M$. The symmetry then relates their traces.
The valid subspace is preserved by all terms and all symmetries.

## Norms, including instantaneous pins

Write $\widetilde O_X=J_XO_XJ_X^\dagger$ and
$H_{\rm log}=\sum_X G_X^\dagger B_XG_X$ on the logical factors,
extended by the auxiliary identity. Then
$K_X=\widetilde B_X-(H_{\rm log})_X$ kills the local auxiliary
vacuum on both sides for **all** logical states, by local reduction.
Its norm is at most $2\|B_X\|$, and $\|\widetilde R_X\|=\|R_X\|$.
Operators on a full support of $l$ cells have $61l$ modes. Expanding
occupation matrix units with their vacuum projectors bounds the
normal-ordered absolute coefficient sum at weight $h\ge1$ by
$(8h^2)^{61l}\|O_X\|$. This counts $4^{61l}$ units, at most
$2^{61l}$ terms per projector, and at most $122l$ fields per term.
In particular an instantaneous pin of one field costs at most another
$122l$. The scalar is the matrix element on the combined empty Fock
state and is bounded separately by the operator norm.

Take $a=768$ in (1), and impose the actual C47 inequalities

$$
 |\lambda|\le\lambda_*,\quad 2b_\lambda+r_\lambda\le3/2,\quad
 b_\lambda+r_\lambda<1/5.                                     \tag{2}
$$

For [finite-cell matching](../direct_attack_20261028/infrared/FINITE_CELL_MATCHING.md)
use $H=2$, $\delta=2\sqrt{60}$, $\kappa_t=1/10$, $a_x=1$.
Then $\alpha=20,\ \omega=1/6$, and
$H'=2+4\sqrt{60}<33$. Even the larger coefficient weight

$$
  e^{4l}(1+122l)^4(8\cdot33^2)^{61l}\le e^{(768-120)l}          \tag{3}
$$

fits, since $8\cdot33^2<e^{10}$ and $1+122l<e^{5l}$.
This verifies both the pinned and the stronger instantaneous-density
hypotheses, with $k\le 2b_\lambda,\ r\le r_\lambda$.
The inequality $k+r\le1/(4\omega)$ follows. The mass covariance
is diagonal in species and cell. Its one-period integral with
$e^{\kappa_t d_\beta}$ costs at most $1/(g-\kappa_t)=10$ in either
direction. The [published Theorem 4.5, p. 18](https://www.wias-berlin.de/people/koenig/www/FG/PedraSalm.pdf#page=18)
uses the field loss $2\delta$ (the wording of the arXiv version
differs). [A direct proof](TREES.md) below avoids relying on any
transfer of kernel conventions.

The last condition in (2) also gives the invalid-state separation
$g-b_\lambda-r_\lambda>0$ by the cut comparison in C47 (20).
This is independent of the exact trace restriction in [VALID.md](VALID.md).
All bounds are sufficient conditions. The supplied script verifies a
very conservative positive interval by rational arithmetic. The tests
do not validate $\lambda=0.05,0.10,0.15$.
