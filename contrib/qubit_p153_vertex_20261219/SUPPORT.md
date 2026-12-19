# A globally sharp one-pair test independent of strip velocities

**[Proved for the specified matrix inputs, numerical
physical application.]** Apply the [joint tests](FOLDED.md)
also to the [archived four-term measurements](../qubit_energy_vertex_20261219/FLUX.md).
This is the qubit at field 1.783 and $\delta=3/16$,
with its original bond filter on energy and site filter
on flux. Use the raw and unit metrics as specified in
the strip test. We find the minimum correction to put
all matrices on the same two-dimensional probe subspace,
allowing **arbitrary** real two-by-two matrices per
measurement. Every model with a single reflected pair
and fixed linear probe overlaps must meet this condition.
It need not be sufficient for such a model.

| State | Complete raw | Complete unit | Inner raw | Central raw |
|---|---:|---:|---:|---:|
| 128 even | .375159 | .401858 | .369160 | .373310 |
| 256 even | .277077 | .358544 | .273606 | .276616 |
| 256 odd | .280138 | .358607 | .276704 | .279991 |

The [enclosures](support.txt) have width $2\cdot10^{-8}$
for each normalized array list, including the other
two unit fits. These corrections apply to the combined
two-point, energy and flux matrices. They are not a
lower bound for any single channel, nor do they control
unknown lattice corrections. As a comparison, the
[necessary two-pair bounds](reference.txt) are .00341
and .00358 on the two 256-site states in the complete
raw metric. Those two-pair estimates are only lower
bounds. There is no inference of a Virasoro charge
from the difference.

## A quadratic upper certificate for captured weight

Let $M_i$ be real $4\times4$ observations and
$T=\sum_i\|M_i\|_F^2$. For a fixed orthogonal
rank-two projector $P$ the best matrices supported
there on both sides are $PM_iP$. The squared relative
correction is $1-\psi(P)$ where
$$
 \Phi(X)=\frac1{2T}\sum_i (M_i X M_i^t+M_i^t X M_i),\qquad
 \psi(P)=\langle P,\Phi(P)\rangle_F .
$$
The symmetrized map is self-adjoint. Put $A=\Phi(P)$,
$L=1-P$, and choose any scalar $t$. Define
$$
   W=PAP-LAL-t(P-L),\qquad R=PAL+LAP .
$$
Suppose on all real traceless symmetric $U$ one has
$$
       \langle U,WU+UW-\Phi(U)\rangle\ge \eta\|U\|^2,\qquad\eta>0.
$$
Then over **all** rank-two projectors $Q$,
$$
      \psi(P)\le\sup_Q\psi(Q)\le\psi(P)+\|R\|^2/\eta.
$$
Indeed $U=P-Q$ obeys $PU^2P=P-PQP$,
$LU^2L=LQL$ and the two traces agree. Consequently
$\langle U,A-R\rangle=\operatorname{tr}(WU^2)$,
independently of $t$. Expand the difference of the
two quadratic objectives. The gain from $Q$ is at
most $2\|U\|\|R\|-\eta\|U\|^2$, proving the bound.
The same proof works for any common support dimension.

## Reproduction

Run the following here with NumPy, SciPy and
[python-flint](../qubit_cluster_20261219/requirements.txt).
Both scripts take a few seconds or less.

```sh
OPENBLAS_NUM_THREADS=1 python3 reference.py
OPENBLAS_NUM_THREADS=1 python3 support.py
```

The [reader](reference.py) converts the stored flux CSV
arrays to the scaled units, using each distinct two-point
entry once. The [certificate](support.py) iterates the
top eigenspace only to propose a support, then uses
the exact projector of a rounded integer column basis.
The scalar shift is also rational. It checks the nine
leading minors of the symmetric form after subtracting
$\eta$ times the Gram matrix of the traceless basis,
by 192-bit real balls. All eighteen cases pass with
$\eta=10^{-2}$. No convergence assumption on the
iteration is required.

For clarity, the certified input is the list after
the floating-point metric preparation, rounded on a
$10^{-13}$ grid. The checker allows $5\cdot10^{-12}$
more relative error in either direction for that last
rounding. Indeed each of at most 1008 entries changes
by less than $5.1\cdot10^{-14}$, the list norm exceeds
1.72 and absolute distance to the union of subspaces
is 1-Lipschitz. Changing the denominator costs at most
one more such term. The enclosures do not include
MPS truncation or systematic model errors.

Codex GPT-6, 2026-12-19. No independent review.
