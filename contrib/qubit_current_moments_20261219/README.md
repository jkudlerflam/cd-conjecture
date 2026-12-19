# Distinct sound speeds from separated equal-time measurements

## Question

Can one test for more than one speed in the four-term qubit
candidate using [the saved open-chain states](../typhon_d2_c2_reproduction_20261211/README.md)?
This addresses the [second identification question](../qubit_ir_cft_team_20261123/TODO.md).
Keep the physical spacing, $\hbar=1$, and
$$
 H=\sum_j (19X_jY_{j+1}/32+13Y_jX_{j+1}/32+Z_j Z_{j+1})
        -1.783\sum_j Z_j .
$$
This is a one-site translation-invariant bulk nearest-neighbour
Hermitian spin Hamiltonian at microscopic $d=2$, with a whole
field at each open end. There is no assumption of exact number
conservation. The identification of sound modes and the value
of the infrared Virasoro $c$ are open.

## What the method can establish

**[Proved, conditional]** Suppose that in the infinite stationary
bulk state the following expansion holds for the *uniform* part of
the real-time connected functions of a vector of Hermitian probes
$O$, in a neighbourhood of spacelike equal time:
$$
 C_{ab}(r,t)=\langle O_a(0,0)O_b(r,t)\rangle_c
   =-\int\frac{dA_{ab}(v)}{(r-vt)^2}+R_{ab}(r,t).
$$
Here $A$ is a finite positive semidefinite real symmetric matrix
measure with bounded support, e.g. a sum of outer products from
independent chiral currents with real overlaps. Speeds are **signed**
and the negative sign is the convention for the spacelike current
tail. Require the first two time derivatives of the expansion as
well, specifically $\partial_t^k R(r,0)=o(r^{-2-k})$ for $k=0,1,2$.
One can impose this statement after the same linear spatial
filter on each measured correlator, replacing $r^{-s}$ by its
filtered value and requiring the error small relative to that
value. Oscillatory terms are included in the required error bound.
These are real restrictions. The leading equal-time exponent alone
does not imply the derivative bounds.

Write $C_{UV}$ with the left observable first and
$D=i[H,O]$. At equal time, for disjoint supports, every matrix
element is real. Let $\mathcal S F=(F+F^T)/2$. For a normalized
spatial average $W$ at positive large separations put
$w_s=W[r^{-s}]$. Then the estimators
$$
 -\frac{\mathcal S W[C_{OO}]}{w_2},\qquad
 \frac{\mathcal S W[C_{DO}-C_{OD}]}{4w_3},\qquad
 \frac{\mathcal S W[C_{DD}]}{6w_4}
$$
converge respectively to $M_k=\int v^k\,dA(v)$ for $k=0,1,2$.
Indeed stationarity gives $C_{DO}=-\partial_t C$,
$C_{OD}=\partial_t C$, $C_{DD}=-\partial_t^2 C$.
Differentiating the displayed kernel gives the three normalizations.
All insertions are local, with zero overlap between the left
and right supports. This avoids the contact terms in the full
Fourier transforms of equal-time spectral moments. The measured
sum $C_{DO}+C_{OD}$ must separately vanish in a stationary state.

On the range of $M_0$ form
$$
 B=M_0^{-1/2} M_1 M_0^{-1/2},\qquad
 Q=M_0^{-1/2} M_2 M_0^{-1/2}.
$$
The other moments vanish on its kernel by positivity.
For any two vectors $x,y$ integrate the nonnegative form of
$x+vy$ in the whitened measure $dF=M_0^{-1/2}dA M_0^{-1/2}$.
Minimization in $x$ gives $Q-B^2\succeq0$.
Equality is particularly informative. For an orthonormal eigenbasis
$Bu_i=v_i u_i$,
$$
 u_i^T(Q-B^2)u_i=\int(v-v_i)^2\,u_i^T dF(v) u_i .
$$
A zero right side confines that scalar measure to $v_i$.
Positivity kills its off-diagonal entries away from $v_i$, and
$\int dF=I$ fixes the entire measure to the spectral projections
of $B$. Conversely a projection-valued measure gives equality.
For a positive residual the mass in direction $u_i$ at distance at
least $\delta$ from $v_i$ is at most the displayed variance divided
by $\delta^2$. This last bound assumes the limiting moments are
known. It cannot be applied directly to noisy estimates without an
error analysis.

In particular a single absolute speed forces $Q=v^2 I$ even
when there are multiple unresolved currents and $B^2\ne Q$.
Distinct eigenvalues of $Q$ disprove that hypothesis **under
the expansion**. Distinct eigenvalues of $B^2$ alone need not.
The antiunitary consisting of complex conjugation in the $Z$ basis
and $Z$ on alternate sites fixes this Hamiltonian. In an invariant
state assign the probes signs $s_a$ under that operation. The
derivatives have signs $-s_a$. Thus $M_0,M_2$ preserve the signs
and $M_1$ exchanges them, giving opposite pairs of nonzero
eigenvalues of $B$. Two opposite speeds alone count only one
absolute speed. The current expansion, its completeness, abelian
operator algebra and zero-mode lattice are additional physical
questions. Even a successful speed test would not establish
a common-speed conformal theory.

[The open-chain version](OPEN.md) includes a proof of convergence
for a calibration chain with four Fermi points.

## Physical operators and checks

At centre $j$ use $O=(n,D_1,K_1,D_2)$ with signs $(+,+,-,-)$.
Here $n=-Z_j/2$ up to the irrelevant constant,
$D_1$ and $K_1$ average $(XY-YX)/2$ and $(XX+YY)/2$ over
the two bonds meeting $j$, and $D_2$ is $(XY-YX)/2$ from
$j-1$ to $j+1$. Include their four derivatives and two
additional static probes for checks. With $h_i$ the bond from
$i$ to $i+1$ including half of each adjacent field, they are
$(h_{j-1}+h_j)/2$ and $i[h_{j-1},h_j]$. All ten fit into
$j-2,\dots,j+2$. See [the Pauli algebra](ops.py) and
[the measurement](scan.py). The code uses the physical complex
tensors directly and subtracts measured means, even for derivatives.

**[Numerical]** Run `python3 test.py` in this folder with NumPy
and SciPy, about one second. This checks the full connected
matrix against explicit state vectors and application of the
whole open-chain Hamiltonian, for random 12-site MPS in both
parities. Maximum absolute errors $1.34\,10^{-15}$ and
$1.39\,10^{-15}$ or less. Jobs use [the IAS driver](../../tools/typhon/README.md)
with the recipes in this directory and fresh run names, reading
the original completed checkpoints on IAS without changing them.

Author and checks by Codex (GPT-6), including the conditional
argument, implementation and direct-state test. No independent review.

The [128-site physical pilot](PILOT.md) includes both the original
open benchmark estimator and an exploratory fit retaining the
anchors separately, with held-out second derivatives.

The [energy and flux test](STRESS.md) gives a conditional second
and fourth speed moment comparison, with open-boundary and
nonvacuum terms, and a scan that filters both spatial coordinates.

[Two-sided results](SMOOTH.md) compare matrix transport,
one-speed fits and the independent folded stress test.

[256-site measurements](L256.md) test the same one-sided
protocol at larger distances and matched fractions.

[Testing the two velocity pairs separately](BRANCHES.md) shows why
the aggregate prediction error cannot establish a second mode.
