# A packet estimate at a single material label

**[proved]** Take the setup and physical packets of
[PACKETS](../vacancy_excess_20261218/PACKETS.md). For $D(f)$ a
positive-energy particle annihilator or a negative-energy hole
annihilator in the appropriate shell, write
$$
  E_\delta=\sup_{f,\ |I|=m}\mathcal N_I(D(f)),\qquad
  m=\lceil A/\delta\rceil ,
$$
on the normalized class (4) of PACKETS. The fixed shell constants
may be enlarged by fixed factors. Suppose first
$\delta\ge c_0\sqrt{s}$, $c_0>0$. With $n_x$ the occupation of
the site just before the cut in the **output**,
$$
 \begin{split}
 \left(\sum_x\|n_x P_j(x)D_x(f)\Psi\|^2\right)^{1/2}
   &\le C [E_\delta+(N\delta)^{-8}],\\
 \|D(f)\|_j
   &\le C_\gamma [E_\delta+(N\delta)^{-8}]^\gamma ,
                          \qquad 0<\gamma<1 .                  \tag{1}
 \end{split}
$$
These constants are uniform in $j$. The second line uses the
unweighted single-rank seminorm of [RATES](RATES.md). Both norms
also have a trivial constant bound by the CAR and gap moments.
In particular the first line loses **no** power of the shell width
relative to the moving-window estimate. The right-hand sides tend
to zero uniformly at $\delta\asymp\sqrt s$.

## Proof

Partition a shell into a bounded number of pieces where
$|k-k_*|\le C\delta$, with smooth partition derivatives on scale
$\delta$. For each piece recenter at $y=x+u$ with $0\le u<m$.
In Fourier space, ignoring a scalar of modulus one, the recentering
is multiplication by $e^{\pm i u(k-k_*)}$. Its Taylor series
expresses the packet at $x$ as a sum of packets at $y$ with
profiles $[(k-k_*)/\delta]^b\widehat f(k)$ and scalar magnitudes
$(u\delta)^b/b!$. The sign and conjugate convention do not
matter to the bound. The new profiles are in the same class up to
a factor $C^{b+1}(1+b)^{12}$, by the product rule. The series of
these factors times $(A+2)^b/b!$ converges. Chart truncation
errors are at most $C(N\delta)^{-8}$ in packet norm by the same
Fourier tail bound as in PACKETS, since $m\ll N$.
They also obey this bound in a single-rank sum by (2) of
[RATES](RATES.md). One may use a single common open chart for
the whole recentering interval.

Average the squared norm on the left of (1) over $u$, and use
the triangle inequality in the joint Hilbert norm over $x,u$.
For fixed $y$ and a fixed term of the series the output vector
is now independent of $u$ after the scalar has been factored out.
The diagonal bound
$$
       \sum_{u=0}^{m-1} n_{y-u}P_j(y-u)
                             \le\sum_{i=j}^{j+m}P_i(y)         \tag{2}
$$
holds since each particle occurs at exactly one site and the rank
increases by at most one per step. Thus after the division by $m$
each term is controlled by the window estimate, with at most two
windows needed. This proves the first line.

Drop $n_{y-u}$ in (2) but restrict the contributing cuts to
output configurations with $g_j\le K$. The same inequality holds
with an extra factor $K+1$. If the output gap exceeds $K$,
the input has a gap of length at least $(K-1)/2$ within a fixed
number of labels of $j$: adding a particle splits a gap, deleting
one joins two gaps and adds a site. The input cut rank is also
within one of $j$. Apply the CAR norm after these diagonal input
restrictions and sum over the cuts. The squared contribution is
bounded by $C e^{-cK}$ by the gap tail and Cauchy–Schwarz as in
PACKETS. Taking $K$ a sufficiently large multiple of
$1+|\log(E_\delta+(N\delta)^{-8})|$ gives the second assertion
when the bracket is small. Otherwise the trivial bound suffices.

## A summable consequence

Define $b_\delta=\sup_{j,f}\|D(f)\|_j$. On any fixed smooth
dyadic family of such packets, including the low shells truncated
in the chart,
$$
             \sum_\delta \delta^2 b_\delta^2=o(s).             \tag{3}
$$
Use the trivial bound below $\sqrt s/K$, the little-oh statement
for the finite range of ratios between $1/K$ and $K$, and the
second line of (1) with $\gamma>1/2$ above $K\sqrt s$.
There $b_\delta\le C_\gamma (s/\delta^2)^\gamma$ by (5) of
PACKETS and $N\ge c/s$. The high tail costs
$C_\gamma s K^{2-4\gamma}$, so $K$ can be sent to infinity.
The same argument, before squaring, gives
$\sum_\delta\delta b_\delta=o(\sqrt s)$.

As in [ENERGY](../vacancy_excess_20261218/ENERGY.md), apply
the last estimate to the two square-root kinetic profiles.
It follows that each **individual** positive energy square there
satisfies $X_j=o(s)$ uniformly in $j$. These operators depend
on the assignment of the cut rank on the output side of the
field. The assertion is not positivity or a small error bound
for an arbitrarily decomposed microscopic hopping bond.
