# The six-state spacing comparison

This is the leading comparison in [the physical reduction](REDUCTION.md),
in units of $\tau$. At zero conversion and zero turn, the three
one-head paths in an interval with $d$ ordered data are as follows.

* $A_d$ has positions $0,\ldots,d-1$, diagonal $a=4$ and hopping
  $-w$. The right endpoint is excluded by the $AW$ penalty.
* $X_d$ has positions $1,\ldots,d$, diagonal $a+2R$ and hopping
  $-R$. The left endpoint is excluded by the $WX$ penalty.
* $B_{d+1}=aI+R J_{d+1}$ has positions $0,\ldots,d$ where
  $J$ is the path Laplacian with $\rho$ added at each endpoint.
  At $d=0$ both additions are on its only vertex.

These coordinates count data preceding the head. The signs have
been removed as in [the band proof](BAND.md). For $d,l\ge1$ let
$$
 F(d,l)=\xi^2\langle d,0|(X_d\boxplus B_{l+1})^{-1}|d,0\rangle
       +\langle d,0|(B_{d+1}\boxplus A_l)^{-1}|d,0\rangle
$$
with $\boxplus$ the Kronecker sum. Each term individually makes
sense when its B interval has no data. It is the negative of the
corresponding scalar energy contribution from $S_3$. At a length
three marker run with $d$ data before it and $l$ after it, both
terms occur. At length at least four the B head of each orientation
is trapped between two markers and its data count is zero. At
shorter runs neither term occurs. Denote this actual sum by
$F_j$ at run $j$. These rules follow from the two allowed bridge
locations, including the two ends of a run of length four.

## Uniform scalar bounds

Put
$$
 f(d)=\frac{1+\rho d}{\rho(2+\rho d)},\qquad
 G(d)=(1+\xi^2)f(d),\quad d\ge0.
$$
The endpoint inverse of $J_{d+1}$ equals $f(d)$ by solving the
linear difference equation with unit endpoint injection. For
example the column sourced at $d$ has entries
$(1+\rho i)/[\rho(2+\rho d)]$ at $0\le i\le d$.
Dropping the positive other leg and the diagonal $a$ on B gives
$RF_j\le f(d)+\xi^2 f(l)$, including trapped cases since $f$
increases. For fixed $n\ge2$, $RF(n,n)$ is at least
$$
 f(n)-\frac{2a}R\|J_{n+1}^{-1}|n\rangle\|^2
$$
by using $J_{n+1}^{-1}|n\rangle\otimes |0\rangle$ as a trial
vector for the second inverse after scaling by $R$. Here the
variational expression for $v^*H^{-1}v$ is the maximum of
$2\operatorname{Re}v^*x-x^*Hx$.

The escaped-dimer operator can move the marker layout. Its
contribution is bounded below as a quadratic form by
$$
 -S_2^\dagger K_0^{-1} S_2\ \ge\
 -\frac{R^2+w^2}{2h^2}\,N_2 ,
$$
where $N_2$ counts maximal length-two runs. Indeed the two-carrier
gap at zero conversion after cancellation of the counterterm is
at least 4 by the walk row sums, even when both heads occupy the
same interval. Each initial dimer has at most two escapes with
squared amplitudes summing to $(R^2+w^2)/h^2$. An output has
at most two antecedents, obtained by undoing the X or A walk in
$X b A$ and restoring the adjacent marker pair. Apply the squared
two-term sum bound in each output row. This estimate permits
arbitrary superpositions of dimers and data.

## A strict test

Let
$$
 \kappa_0=\tfrac12[G(n+1)-G(n-1)],\qquad
 d_*=\tfrac12[2G(n)-G(n-1)-G(n+1)],\quad e_*=G(n)-RF(n,n).
$$
Both $\kappa_0,d_*$ are positive since
$f(d+1)-f(d)=1/[(2+\rho d)(2+\rho(d+1))]$. For a chemical
coefficient $\nu$ set
$$
 \kappa=\frac{RF(n,n)-3R\nu}{n+3},\quad
 c=R\nu+\kappa,\qquad m_2=\frac{R(R^2+w^2)}{2h^2}.
$$
Require the following numbers to be strictly positive.
$$
 \nu,\quad\kappa,\quad
 d_*-|\kappa-\kappa_0|-2e_*,\quad c,\quad
 G(0)-2c-2e_*,\quad G(0)-c-m_2-2e_*.                             \tag{1}
$$
There is room with $h=R^2$. For fixed $n$ first choose $\rho$
small, then $\xi>0$ small and $R$ sufficiently large. Set $\nu$
to make $\kappa=\kappa_0$. The deficit satisfies
$0\le e_*\le \xi^2 f(n)+(2a/R)\|J_{n+1}^{-1}|n\rangle\|^2$.
At small $\rho$, $G(0)\sim (1+\xi^2)/(2\rho)$,
$G(n)=G(0)+O_n(1)$ and $\kappa_0=O(1)$. Thus $c$ is asymptotic
to $G(0)/3$ as $e_*$ is made small, and $m_2$ tends to zero.
The [simple band conditions](BAND.md) allow this order of choices.

For $M\ge6$ material letters and at least one datum and one marker
in a neutral pattern, index maximal marker runs cyclically. Write
$k_j$ for the run length and $d_j$ for its preceding gap of data.
The target energy per physical site is $-\kappa/R$. Above this
density, multiply the energy by $R$ and assign one gap to each run.
After the dimer bound the lower comparison, ignoring the positive
singleton term, is the sum over $j$ of
$$
 c(k_j-3)+\kappa(d_j-n)+G(n)-G(d_j)
       -e_*+e_j-m_2\,1_{k_j=2},\quad
 e_j=f(d_j)+\xi^2 f(d_{j+1})-RF_j\ge0.
$$
This uses the cyclic sum to combine the two endpoint bounds. The
gap term $\kappa(d_j-n)+G(n)-G(d_j)$ is at least
$(d_*-|\kappa-\kappa_0|)|d_j-n|$ by decreasing increments.
At $k_j<3$ the deficit $e_j$ is at least $G(0)$. At $k_j=3$
with both gaps correct it equals $e_*$. A wrong run length
loses at most one $e_*$, a wrong gap at most two, counting
multiplicity. Thus (1) pays strictly for each wrong run and gap,
even in the presence of dimer motion. The entire target space
saturates at zero excess with no leakage at this order.

The all-marker ring has no low source since each bridge leaves
a penalty, giving density $\nu>0$. The all-data ring has density
zero. When $M<6$, the columns of $Y_P$ have a bounded number of
possible emissions. Each two-head output has boundedly many
antecedents because the adjacent or separated pattern of the two
heads specifies the possible inverse moves. Amplitudes are bounded
independently of $L$ for fixed controls, and the same two-head
gap applies. Thus the leading energy is bounded below by a constant
independent of $L$ in these sectors. For sufficiently large compatible
$L$ the target wins. This proves the full leading comparison used
before taking the small-$t$ limit on each ring.
