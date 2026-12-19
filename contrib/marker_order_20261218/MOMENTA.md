# Translated copies of the low spectrum at fixed coupling

## Statement

**[Proved]** Under the [six-state spacing hypotheses](RINGS.md),
take all sufficiently small $t>0$ and all sufficiently long
compatible $L$. Write $G=H-E_L$ for the physical Hamiltonian
above its unrestricted minimum. Let $N_P(\lambda)$ count, with
multiplicity, eigenvalues of $G$ at most $\lambda$ in physical
momentum $P$. For positive $a,c,C$ independent of $t,L$,
$$
 N_P(\lambda)\ \le\
 N_{P+2\pi k/b}\big(\lambda+C\tau e^{-a\sqrt L}\big),
 \qquad k\in\mathbb Z,\quad 0\le\lambda\le c\tau .                \tag{1}
$$
Here $b=n+3$, $\tau=h^2t^{20}$. This pairs ordered levels, with
a possible cutoff at the end of the specified window. In
particular there are states within $C\tau e^{-a\sqrt L}$
of the ground energy in **all** $b$ translates of each
ground momentum. The inequality allows exact degeneracies.
It does not assume a gap above these states or fix the
multiplicity in one cell momentum.

## Suppressing a macroscopic mismatch

Choose $\delta$ small enough that $12\delta<1/(2b)$ and use
the scales and cost of [the ring theorem](RINGS.md). For
any dyadic interval of size $R$ between $L/8$ and $L/4$,
support on $d_I\ge2\delta$ costs at least $c_1\tau$ by
[overlapping localization](README.md). Let $d$ be the
minimum Hamming fraction on the **whole** ring.

Take $K=400$ such intervals with starts rounded to integers
from multiples of $L/K$. If all errors are below $5\delta/2$
they have the same phase by overlap. For large $L$ each site
is covered at least $KR/L-2$ times. The full-ring error is
then at most $(5\delta/2)/(1-2L/(KR))<3\delta$.
Ramp each child distance from zero at $2\delta$ to one at
$5\delta/2$, add one minus the maximum and normalize as in
[the criterion](README.md). The number of components is
fixed. For a vector supported on $d\ge3\delta$ the extra
component is zero. Each child component has the asserted cost,
and the localization error is $C_\delta(E+\tau)/L$ by the
[physical walk bound](CARRIERS.md) summed over this fixed
family. This proves the compression
$$
     d\ge3\delta\quad\Longrightarrow\quad G\ge c_2\tau
           \quad\text{in compression}.                          \tag{2}
$$

Let $Q=1_{[0,c_2\tau/2]}(G)$. Put $w=K_0/\sqrt L$ with
$K_0$ a sufficiently large constant. Starting with $f_0=1$,
take $f_j$ to be a linear ramp of $d$ from zero at
$3\delta+2(j-1)w$ to one a distance $w$ higher, clipped
to $[0,1]$. Stop with the top of the last ramp at or below
$4\delta$, using the largest such index $m$. There are at
least $c_3\sqrt L$ ramps for large $L$. Put
$$
   Z_j=\sup_{v\in{\rm ran}\,Q,\ \|v\|=1}
           \langle f_jv,G f_jv\rangle,\qquad W_j=\|f_j Q\|^2 .
$$
For $j\ge1$, (2) implies $c_2\tau W_j\le Z_j$.
For every such $v$,
$$
 \langle f_jv,G f_jv\rangle=
      \operatorname{Re}\langle f_jv,f_jGv\rangle
             -\tfrac12\langle v,[f_j,[f_j,G]]v\rangle .
$$
Since $Gv$ is in the same subspace, the first term is at
most $(c_2\tau/2)W_j\le Z_j/2$. This step works for a whole
spectral subspace, with no factor for the number of levels.

Only bounded walks through data can contribute to the double
commutator. They change $d$ by at most $2/L$. Whenever $f_j$
changes, **both** ends have $f_{j-1}=1$ for $L$ large enough.
The absolute commutator contribution is thus at most
$$
 \frac{C}{w^2L^2}\langle f_{j-1}v,N f_{j-1}v\rangle
 \ \le\ \frac{C'}{w^2L^2}(Z_{j-1}+\tau L W_{j-1}),               \tag{3}
$$
where $N$ counts carriers and the second step uses the
[physical carrier estimate](CARRIERS.md) on a subnormalized
vector. With $Z_0\le c_2\tau/2$, $W_0=1$, it follows that
$Z_1\le C\tau/K_0^2$ and $Z_j\le Z_{j-1}/2$ for $j\ge2$
by choosing $K_0$ large. In particular
$$
         W_m+Z_m/\tau\le C e^{-a\sqrt L}.                        \tag{4}
$$

## A map shifting momentum

Index the $b$ translates so the one-site shift carries phase
$p$ to phase $p+1$. For the full-ring Hamming distance to
that particular phase take $g_p$ equal to one up to $5\delta$,
decreasing linearly to zero at $6\delta$ and zero thereafter.
The supports are disjoint, and no matrix element of $H$
can connect different supports for large $L$ by their Hamming
separation. Use
$$
       U_k=\sum_{p=0}^{b-1}e^{-2\pi i k p/b}g_p,\qquad
                 A=U_k^\dagger U_k=\sum_p g_p^2\le1 .
$$
Conjugation by a translation multiplies $U_k$ by
$e^{2\pi i k/b}$. The missing weight $1-A$ is bounded by
$f_m^2$, so on the range of $Q$ the map is injective with
squared norm loss at most (4). The double commutators of the
$g_p$ are supported on walks where $f_m=1$ at both ends.
Use (3) with fixed ramp width $\delta$ and (4).
For a unit vector $v$ of momentum $P$ in the spectral subspace
$[0,\lambda]$ of $G$ with $\lambda\le c_2\tau/2$ we obtain
$$
 \langle U_kv,G U_kv\rangle
    =\sum_p\langle g_p v,Gg_p v\rangle
    \le\operatorname{Re}\langle A v,Gv\rangle+C\tau e^{-a\sqrt L}
    \le\lambda+C\tau e^{-a\sqrt L}.
$$
Dividing by the squared norm and applying the variational
principle in momentum $P+2\pi k/b$ proves (1).
The maps also preserve the material count and carrier parity.

## Broken-translation ground states

Take a ground vector of definite momentum. The $b$ vectors
$g_p v$ have equal norm, tending to $1/\sqrt b$, and their
individual energies above the minimum tend to zero by the
same estimate with $\lambda=0$. Each normalized vector is
translation invariant by $b$ sites as a state, with the
average mismatch in its phase at most $6\delta$. Hence the
error probability at any one site is at most $6b\delta$.
Choose $\delta$ with $6b\delta<1/2$. Limits along a common
subsequence give $b$ distinct infinite-volume ground states
permuted by translation, each with period exactly $b$.
To verify the ground-state condition, for any fixed local
operator $B$ the expectation of $B^\dagger[H,B]$ in these
vectors is nonnegative up to a vanishing error. The term
$B^\dagger G B$ is positive and the remaining expectation of
$B^\dagger B G$ is bounded by
$\|B\|^2\sqrt{\|G\|\langle G\rangle}$, which tends to zero
since $\|G\|=O_t(L)$. This does not assert extremality or
exhaustion of the set of infinite-volume ground states.

## Provenance

Codex (GPT-6), 2026-12-19. Analytic proof. Exponentially small
in $\sqrt L$ is an upper bound on the splitting. The argument
does not identify a tunneling amplitude or its leading exponent.

The [stronger multi-interval comparison](../marker_exponential_20261219/SIX.md)
improves (1) to an error exponentially small in $L$, in the same
energy units. It also gives exponential tails on subintervals.
