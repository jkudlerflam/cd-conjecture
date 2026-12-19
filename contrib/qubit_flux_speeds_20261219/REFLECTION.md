# Keeping both fluxes and both reflection sectors

**[Proved, conditional on the folded strip identities.]**
In [the same qubit fits](README.md) the direct flux $M$
and its reflected partner $N$ can be tested **together**
even when the two reflected metric and energy estimates
are discarded. The sharp infimum of the largest speed
is then the larger of the two top direct generalized
eigenvalues and the phase bound (3) below. In
particular the inner 128-site strip needs at least
0.4098323 in place of the direct cap 0.3369296.
At 256 the direct cap alone suffices as an infimum
in all six windows. The reflected metric and energy
estimates themselves need corrections under these
identities, as quantified below. These tests have
no error model for actual finite-chain effects.

## Phase bound

Use the [two flux conventions](../qubit_energy_vertex_20261219/FLUX.md#identifications-and-consequences)
and $A_\pm,U_\pm>0$. Write $M_\rho=(M+\rho N)/2$
for $\rho=\pm1$ and $B_\rho=U_+^{-1/2}M_\rho U_-^{-1/2}$.
Then the third bound on an upper speed $b$ is
$$
              b\ge\max_{|z|=1}\|B_++z B_-\|.                    \tag{3}
$$
For necessity, whiten by $U_\pm$ as in
[the one-sided cap argument](README.md#optimizing-one-side).
The sum in (3) then inserts $V$ times a diagonal
unitary between two coisometries.

To prove sufficiency for the infimum, take $b$
strictly larger than all three bounds. Put
$$
             T=\frac1b\begin{pmatrix}0&B_+\\ B_-^t&0\end{pmatrix}.
$$
Then $I+zT+\bar z T^t$ is uniformly positive definite
on the unit circle. Indeed its top-right block is
$(z B_++\bar z B_-)/b$, whose norm is strictly below
one. Consequently the finite block tridiagonal matrices
with diagonal $I$ and upper diagonal $T$ are bounded
below by some $\eta I$, $\eta>0$ independent of length.
Integrate the symbol against vector polynomials,
choosing the Fourier orientation to match.
Their successive last Schur pivots
$D_1=I,\ D_{n+1}=I-T^t D_n^{-1} T$ thus satisfy
$D_n\succeq\eta I$ by minimization. They are block
diagonal in the two probe signs and decrease by
induction, so have a positive definite real limit
$D$. It follows that
$$
                   \begin{pmatrix}D&T\\T^t&I-D\end{pmatrix}
                            \succeq0 .
$$
Writing $D=\operatorname{diag}(X,I-Y)$ and reordering
gives two independent positive blocks
$$
       \begin{pmatrix}X&B_+/b\\B_+^t/b&Y\end{pmatrix},\qquad
       \begin{pmatrix}I-X&B_-/b\\B_-^t/b&I-Y\end{pmatrix}.
$$
To make both strictly positive first make this
construction at $b'<b$ still above all bounds,
then mix the two matrices with $I/2$ using weight
$b'/b$ on the originals.

Undo the whitening. This partitions each direct
$U_\pm$ into two positive parts $U_{\pm,\rho}$
whose respective flux bounds for $M_\rho$ are
strict. Partition each metric by
$$
     A_{\pm,\rho}=U_{\pm,\rho}/b+(A_\pm-U_\pm/b)/2 .
$$
The strict direct bounds hold on each part too.
Apply the endpoint proof separately to the two
sectors, taking a common small $a>0$, and assign
the prescribed reflection signs to their columns.
This proves the infimum and constructs realizations
with just two distinct speeds at any strictly
larger cap.

Testing only $z=\pm1$ in (3) is insufficient in
general. With both $U_\pm=I$ take $M=I$ and $N$
a real quarter turn in dimension two. Both real
tests give one. At $z=i$ the maximum is $\sqrt2$
by the two eigenvalues $\pm i$ of the turn and
$|1+z|^2+|1-z|^2=4$.

## Least change of the four reflected blocks without a cap

Now retain measured reflected two-point and energy
blocks. Keep **all** direct $A_\pm,U_\pm$ and the
two fluxes fixed. For each reflected block $B$ with
direct partner $A$ allow a symmetric change $E$
with $-\delta A\preceq E\preceq\delta A$.
Without any speed bounds except positivity, the
infimum common radius is
$$
      \delta_*=\max_{(A,B)}\max(0,\|A^{-1/2}B A^{-1/2}\|-1).
                                                                    \tag{4}
$$
Indeed the sum and difference of direct and
reflected blocks must be positive semidefinite.
This forces the bound by testing eigenvectors.
Above the bound clip each whitened reflected
spectrum to an interval slightly inside $[-1,1]$.
All sector blocks are then positive definite and
the cap argument sector by sector realizes the
two fluxes with a sufficiently large finite speed.
The same assertion covers singular observed
reflected blocks. The direct partners must be
positive definite as here.

The [exact rounded-data script](phase.py) gives
the following upper grid endpoints with step $10^{-7}$.

| Full fit | Phase bound | Combined cap infimum without reflected blocks | Radius (4) without a cap |
|---|---:|---:|---:|
| even 128 | .3312029 | .3312029 | 1.7066045 |
| even 256 | .3065552 | .3131833 | .1377470 |
| odd 256 | .3052018 | .3116690 | .1781735 |

Run `python3 phase.py` with standard Python
here in about one second. [All windows](phase.txt).
Bisection checks strict positivity for the two
upper bound tests. For (3) use the Hermitian
block matrix with diagonal $2bU_\pm$ and upper
cross block $M+N+z(M-N)$. Its determinant has
real equal coefficients of $z^j,z^{-j}$ and degree
at most two in $\cos(\arg z)$. Check its minimum
on $[-1,1]$ by endpoints and any interior minimum
with exact integers. Positivity at $z=1$ and
no determinant zero give strict positivity
throughout. The script checks it encounters
no relevant grid tie. Codex GPT-6, 2026-12-19.
No independent review.
