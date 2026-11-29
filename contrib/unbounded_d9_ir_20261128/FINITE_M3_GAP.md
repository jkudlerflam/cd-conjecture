# A finite three-cell band is isolated at the diagnostic couplings

**[Proved finite-cluster statement with exact rational positivity check.]**
This applies only to the exactly invariant even-charged-head sector of the
n=2, M=3 diagnostic. It is not a thermodynamic code-band separation or a
ground-sector selector. The physical on-site dimension remains nine.

Fix q=1/2,w=4/5,D=1,Delta=1/2,g=1/10,t_d=1/100 and the same matched
phases as Team D. The actual field is h_L=lambda^2 chi, chi=2.5e-9.
Subtract the common zero-port vacuum energy. The code has 64 states.

The vacuum-clock trial vector (1,1/2,1/5) has Rayleigh quotient
-160/129. Deleting its left boundary site gives a two-site clock with
lowest eigenvalue -1/2. Interlacing therefore bounds the clock gap below
by 191/258. The zero-conversion charged carrier has a=Delta-e_v>=87/50.
The script [finite_cluster_gap.py](finite_cluster_gap.py) proves exactly
that its six-by-six Hermitian carrier at a=87/50 exceeds (2/5)I: all 12
rational LDL pivots of its realification are strictly positive. Increasing
a only improves the inequality. The on-cell conversion has normg=.1,
so each charged cell costs at least .3. Even charged-head parity then gives

    H0 >= (3/5) Q,

on this finite sector. There is either a clock excitation or at least two
charged heads. This uses the actual diagnostic parameters and does not
import the old Delta=3 selector assumptions.

For M=3 and n>=1 the full port has norm exactly sqrt(2). A port source
requires the two neighbouring W clocks at n and0. Two distinct triangle
edges impose incompatible requirements at their shared cell, so their
source subspaces are orthogonal. Their two-charged target status patterns
are also orthogonal. Each source couples to two orthogonal species with
singular value sqrt(2). The full port is their direct sum plus a kernel.
The readout coefficient operator has norm at most6chi. Thus, for fixed
lambda, a perturbation of norm at most

    epsilon(lambda)=sqrt(2)|lambda|+6chi lambda^2

separates the64 code-descended levels from the remaining spectrum by at
least 3/5-2epsilon(lambda). The lower bounds are about .31716 at lambda=.1
and .45858 at lambda=.05, both positive. The standard projected eigenvalue
equation gives code-subspace sine angle at most
epsilon/(3/5-epsilon)<1, so a positive-overlap frame exists.

These estimates justify a finite-dimensional perturbative coefficient and
frame at these sizes. They neither bound a sixth-order remainder on the
very small physical slow-mode scale nor justify treating the entire code
band as isolated when the number of cells grows. An extensive logical
bandwidth can invalidate that thermodynamic extrapolation.

[finite_cluster_gap.json](finite_cluster_gap.json) records the exact pivots
and numerical finite-cluster lower bounds. The rational check uses only
the Python standard library.
