# Resolving the next scale of the six-mode qutrit

**[Proved.]** Use the [certified three-letter model](README.md)
with fixed permitted $p,\mu$ and set the coefficient of
its existing YX term to
$$
        -p^2 t^2+g_3 t^3+g_4 t^4+g_5 t^5+g_6 t^6 .
$$
The last two entries can be any fixed reals. Use the
[exact fifth tuning](QUADRATIC.md) and the sixth one
defined below. Define $b$ and a mass parameter $m$ by
$$
\begin{array}{c|cc}
 & b&m\\\hline
 g_5\ne g_5^*&1&g_5-g_5^*\\
 g_5=g_5^*,\ g_6\ne g_6^*&2&g_6-g_6^*\\
 g_5=g_5^*,\ g_6=g_6^*&\infty&0 .
\end{array}                                                     \tag{12}
$$
In particular the original bond (1) is in the **first**
row throughout the certified interval. Take $t\downarrow0$,
$\Delta=t^4$ and $u=T/\Delta$. The following stronger
physical comparisons all use unrestricted rings.

1. In compatible translation-invariant states of energy
   at most $J\Delta\varepsilon$ above the minimum on $5J$
   sites, the interval entropy is
   $$
   S(5\ell)=\frac13\log\ell+
       \frac16\log(\min(\ell,t^{-b}))+o(\log\ell),\qquad
   1\ll\ell,\quad
      \ell(\sqrt\varepsilon+t^{11/5}+1/J)\to0 .                 \tag{13}
   $$
   Use just $\ell$ in the minimum in the last row.
   In Gibbs states use $u$ for $\sqrt\varepsilon$.
   Thermodynamic limits can be taken first.
2. For $t^{11/5}\ll u\ll1$ the thermodynamic free-energy
   drop per five sites divided by $T^2/\Delta$ is
   $$
       {\pi\over24}\sum_{i\ {\rm away\ from}\ \pi}|v_i|^{-1}
            +F_\pi(m t^b/u)+o(1),
   $$
   where the first sum uses the four original slopes away
   from $\pi$, the argument is zero in the last row, and
   $$
    F_\pi(y)={1\over4\pi}\int_{\mathbb R}
       \operatorname{tr}\log(I+\exp(-|xD_\pi+2i y J_2|))\,dx ,
    \quad J_2=\begin{pmatrix}0&1\\-1&0\end{pmatrix}.             \tag{14}
   $$
   $D_\pi$ is the original real symmetric velocity matrix.
   The function at zero adds the two missing slope terms.
   At $|y|\to\infty$ it tends to zero. The entropy densities
   divided by $T/\Delta$ have twice the first constant
   plus $2F_\pi(y)-y F_\pi'(y)+o(1)$, using the limiting
   values at the ends.
3. At $J\to\infty$, $Jt^{11/5}\to0$, the ordered levels
   and exponential traces of $(J/\Delta)(H-J f(0))$
   match five copies of $J(Y_t-J e_{Y_t})$ as in
   [the earlier spectral assertion](PHYSICAL.md). If
   $J t^2\to0$ one may simply use the exact free fourth
   and fifth coefficients $X_t$ below.

Thus the original chain shows a logarithm with coefficient
$1/3$ continuing after the shorter logarithm stops.
Tuning only through degree five keeps the full coefficient
$1/2$ for $\ell\ll t^{-2}$, and tuning through degree six
keeps it through $\ell\ll t^{-11/5}$. These are asymptotic
coefficients on moving lengths. The [interval calculation](SIXTH_INTERVAL.md) gives $g_6^*<0$
throughout the certified interval.

## Which coefficients to keep

Run the [local rotation construction](../d3_flat_wall_20261219/LOCAL.md#a-bounded-rotation-at-each-degree)
through degree eight. For the symmetric products use one
further composition cancelling the seventh-degree logarithm
with $p_7=(2-2^{1/7})^{-1}$ and steps $p_7,1-2p_7,p_7$.
It is exact through order eight. The cold interval
inverses, the bounded support at each degree, the scalar
subtraction and the estimates at the ends of good stretches
are exactly as in [the degree-six proof](FIFTH.md#uniform-physical-transfer).
Write $V_j$ for the entire degree-$j$ perfect coefficient
after a fixed scalar convention, including the changes
above. They are bounded finite-range even spin interactions
by the same parity coding. The result of (7) is now
$$
       K_t=X_t+t^2 W_t,\qquad
       X_t=X+t V_5,\qquad W_t=V_6+t V_7+t^2 V_8,
$$
with physical remainder $O(t^9 L)$, and the scalar per
cell through degree eight. The [quadraticity theorem](QUADRATIC.md)
is essential here. $X_t$ is exactly free, with symbol
$h_t=h+t m_5$, using $m_5$ for the full fifth symbol
including $g_5$.

Let $M_t$ be the Wick quadratic symbol of $W_t$ at the
$X_t$ sea, and $Y_t$ the free chain retaining the scalar
and quadratic Wick changes, with symbol $h_t+t^2 M_t$.
For the sixth tuning first set $g_5=g_5^*$ and $g_6=0$.
Compute $M_0$ for $V_6$ in the original $X$ sea, and set
$$
                        g_6^*=-{(M_0(\pi))_{12}\over2i}.
$$
This is finite-range cluster arithmetic followed by
ordinary finite-distance contractions in a specified
two-band vacuum. The rotation at lower degrees does not
depend on $g_6$ and the degree-six contribution of this
new term compresses directly to $g_6\sum_j iL_jR_j$ up
to scalars. In the rest of the proof $M_0$ includes
the chosen $g_6$. At the fifth tuning $M_0(\pi)=
2i(g_6-g_6^*)J_2$. The same projection summation as
in the [response estimate](../majorana_even_20261219/SECOND.md#the-residual-at-low-energy-transfer)
gives
$$
                 M_t=M_0+O(t\log(2/t))
$$
in every fixed derivative norm. Indeed fixed-distance
contractions change by at most the integral of
$\min(1,C t/\mathrm{dist}(k,\{q\}))$, and Wick ordering
here involves boundedly many such contractions.
## Exact zeros at the first scale

At each simple interior crossing of $h$ the corresponding
zero of $h_t$ moves analytically by $O(t)$, with velocity
changed by $O(t)$. At zero momentum $m_5(0)$ is an
imaginary skew matrix. If it vanishes the original double
zero stays exactly at zero, with a definite derivative.
Otherwise the pencil $xD_0+m_5(0)$ has two distinct
real simple roots. At $\pi$ the determinant in
[the fifth test](FIFTH.md#defining-the-tuning) gives
either no root or an exact double zero of $h_t$ at
$\pi$ with indefinite nonsingular derivative. This lists
every zero at small $t$. Indeed in arcs of radius $C t$
divide by $t$ and use scaled momentum. The simple roots
and their projections then move analytically at order
$t$ in those coordinates, and at a retained double
zero one factors out the displacement exactly. Outside
the arcs use the old linear separation. The smallest
absolute energy is thus bounded below by a constant
times the distance to the actual roots or $t$ inside
the arcs, taking the smaller quantity, and by the old
linear bound outside. All slopes stay bounded away
from zero.

In particular $X_t$ has a uniform linear mode count and
an excitation in either mesh of energy at most $C/J$,
by the interior roots. Uniform variation of its negative
projection follows also from [the algebraic bound](../majorana_even_20261219/MOVING.md#two-automatic-variation-bounds).
At each actual root $a(t)$ use the limiting zero space
and velocity $D_a$ of that root and compress $M_0(a(0))$
to that limiting space, writing $N_a$ for the result.
For a newly split root use the limiting one-dimensional
eigenspace of the first pencil, which the scaled implicit
function argument gives to error $O(t)$. On
$|k-a(t)|\le C' t^2$ the small eigenvalues of $Y_t$ are
those of
$$
             (k-a(t))D_a+t^2 N_a
$$
up to absolute errors $O(t^3\log(2/t))$. For a double
zero this follows directly by Taylor expansion. For
a simple zero the other eigenvalue has gap at least
$c t$ locally, so using the compression instead of
the full matrix costs $O(t^4/t)$ by the two-by-two
Schur formula. The soft frame error is at most $O(t)$.
The new pencils are scalar at simple roots, definite
in velocity at a retained double zero at zero momentum,
and as in (14) at a retained $\pi$.

For a sufficiently large $C'$ the same separation
argument between these arcs and the first scale gives
a $Y_t$ count through $v$ of at most
$C(1+J(v+t^3\log(2/t)))$, and some mode per mesh
through $C(1/J+t^3\log(2/t))$. For the count within
the new arcs use the preceding error and transverse
linear pencils, including the no-root case. For the
latter mode use an interior branch. Thus [the moving
reference theorem](../majorana_even_20261219/MOVING.md)
applies with $s=t^2$, since $t^3\log(2/t)=o(t^{11/5})$.

## Thermal and level conclusions

For the quadratic drop, at bounded $t/u$ rescale near
each original crossing by $u$. At $u/t\to0$ with
bounded $t^2/u$ instead centre at every $a(t)$. On
this scale the Taylor remainder from the closest
nonzero band, divided by $u$, is $O(u/t)$ for bounded
scaled displacement, since its gap is at least $c t$.
Here the term $t^2 M_t$ is $O(u)$. At $u/t^2\to0$
use the last pencils at their roots and the error
$o(u)$ verified above. In each case the linear lower
bounds at the preceding scale give integrable exponential
tails as in [the spin calculation](../majorana_even_20261219/CROSSOVER.md#one-particle-estimates).
An arc with gap of order $t$ or $t^2$ costs at most
$C(d/u)e^{-c d/u}$ in drop units when its width is of
that same order $d\gg u$.

For the simple and definite branches the sum of inverse
absolute velocities is preserved at both successive
scales by [the position-sum identity](../majorana_even_20261219/DEFINITE.md#the-trace-per-energy-is-constant).
Only the $\pi$ pair can leave the count, giving precisely
(14). The gapped pencil at nonzero mass has energies
bounded below in absolute value by $c(|x|+|y|)$ since
the velocity determinant is negative and the mass is
imaginary skew. This gives the decay also for
$y F_\pi'(y)$ at infinity. Temperature secants give
the derivative statements.

In physical free energy the error from joining is
$O(t^9+T e^{-c/T})$ per cell. After division by $\Delta$
the power error is $O(t^5)=o(t^{22/5})$. Likewise
$J^2 t^5\to0$ in the level comparison, with the same
exponentially small defect factor as at degree six.
This proves the thermal and level conclusions by the
moving theorem. The replacement by $X_t$ for $Jt^2\to0$
uses its variation bound for differences of sea sums.
## The three length ranges in (13)

Use (33) of [the moving estimate](../majorana_even_20261219/MOVING.md#entropy-transfer).
In each new arc of radius $C't^2$ take the projection
of the last pencil in its limiting soft space together
with the limiting occupied complement there. Elsewhere
use the exact $Y_t$ projection. This defines $P^\sharp$.
It has uniformly bounded variation. On the arcs the
mean squared projection error in either mesh is at most
$$
       C(t^4+t^3\log(2/t)+1/J)
$$
from the $O(t)$ frame error and summing the squared
leakage $\min(1,Ct^3\log(2/t)/d)^2$ at distance $d$
from a last pencil root position, capping the distance
at $t^2$. Thus (33) holds. The extra jumps at the
arc ends have size at most $O(t\log(2/t))$.

For clarity, apply the [boundary moment calculation](../majorana_even_20261219/TWO_SCALES.md#boundary-moments)
with a further split. Each end now has three index
squares cut at $\lfloor1/t\rfloor,\lfloor1/t^2\rfloor$
and half the sample length, omitting empty pieces.
Every removed rectangle still costs bounded squared
Hilbert-Schmidt norm.

* On the first square use the old projection as there.
  Its squared $L^2$ difference from $P^\sharp$ is
  $O(t)$ by the sign comparison and the small arcs.
* On the second use the true $X_t$ projection. Its
  squared $L^2$ difference is $O(t^2)$ by the uniform
  linear mode count and symbol displacement $O(t^2)$.
  Its Fourier coefficients at positive displacement $j$
  equal the leading jump sum at the positions $a(t)$
  with error $O(1/(t j^2))$. Indeed the derivative
  has supremum $O(1/t)$ on the smooth pieces, by
  the resolvent estimate outside the first arcs and
  the scaled smooth frames inside, factoring at exact
  double zeros. The derivative variation has the same
  bound by [the algebraic lemma](../majorana_even_20261219/MOVING.md#two-automatic-variation-bounds).
* On the third use the jumps of the last pencils.
  Away from their arcs the exact projection derivative
  is bounded by $C/t^2$ by sign separation. Inside,
  the bound follows by scaling. The derivative
  variation has the same bound on these pieces.
  The Fourier error is therefore
  $O(1/(t^2 j^2)+t\log(2/t)/j)$ including the cut jumps.

In the first two replacements Parseval and the upper
cutoffs give bounded squared Hilbert-Schmidt error.
The Fourier errors then cost $o(\log\ell)$ in squared
norm by the lower cutoffs. In each square the separation
of distinct jump phases times the lower cutoff is bounded
below. In the last square this includes two roots of
a split pencil at the same first-scale position. Thus
the same oscillatory estimate retains only common-jump
products in each logarithmic contribution. The jump
counts on the three ranges are six, six less two if
$b=1$, and six less two if $b$ is finite, respectively.
Halving the complex entropy gives exactly (13).

Finally the physical record and sampling costs in
[the earlier proof](FIFTH.md#uniform-physical-transfer)
now use mean uncovered fraction
$O(\Delta(\varepsilon+t^5))$ and spin excess
$O(\varepsilon+t^5)$. For Gibbs states the free trace
bound gives $O(u^2+t^{22/5}+J^{-2})$ in the excess
estimate. Translation averaging after the microscopic
gates costs $O((\ell+1)t^9)$ on interval probes by
the same relative-unitary calculation through degree
eight. All resulting entropy errors besides bounded
boundary costs are $o(1)$ under (13). This proves the
physical interval statement.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
An [open-cluster calculation](SIXTH_MATRIX.md) now gives
the sixth tuning including the Wick contribution. See the
[verified calculation](SIXTH_BOUNDS.md) at $p=1/64$.
