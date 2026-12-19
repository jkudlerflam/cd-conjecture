# The six-to-four crossover and a fifth-order tuning on three states

**[Proved.]** Use [the certified qutrit bond](README.md)
at any fixed allowed $p,\mu$. Permit the one change
$$
              H\ \longmapsto\ H+g_5 t^5 Y_*                   \tag{8}
$$
to the **existing** YX coefficient. There is a unique
real $g_5^*$ specified below with the following property.
Keep $g_5$ fixed as $t\downarrow0$. Let $\Delta=t^4$,
$u=T/\Delta$ and $v_i$ be the six slopes of (2).
Retain all six indices if $g_5=g_5^*$, otherwise remove
the two at $\pi$. Call this list $I$.

* At $t^{11/10}\ll u\ll t$ the thermodynamic free-energy
  drop per five physical sites satisfies
  $$
   f(0)-f(T)=
      \left({\pi\over24}\sum_{i\in I}|v_i|^{-1}+o(1)\right)
                                                    T^2/\Delta .
  $$
  At $t\ll u\ll1$ the sum uses all six. The full
  intermediate crossover at fixed $t/u$ is (21) of
  [the spin comparison](../majorana_even_20261219/CROSSOVER.md)
  in these units. The one-sided entropy densities have
  the corresponding limits there.
* In physical translation-invariant states on compatible
  rings $L=5J$ within $J\Delta\varepsilon$ of the minimum,
  $$
   S(5\ell)=\tfrac12\log(\min(\ell,1/t))+
          {|I|\over12}\log(1+\ell t)+o(\log\ell),
   \quad 1\ll\ell,\quad
      \ell(\sqrt\varepsilon+t^{11/10}+1/J)\to0 .                \tag{9}
  $$
  Use $u$ in place of $\sqrt\varepsilon$ for Gibbs
  states. Compatible thermodynamic limits are allowed
  first. In particular at the tuning the coefficient
  $1/2$ continues to $\ell=o(t^{-11/10})$.
* At $J\to\infty$, $Jt^{11/10}\to0$, the centred levels
  and exponential traces in [the physical comparison](PHYSICAL.md)
  match five copies of $J(Y-J e_Y)$ with the corrected
  free chain $Y$ below. At $Jt$ of order one the
  momentum shifts and any mass must therefore be kept.
* Writing $a(t)$ for the scalar per cell through degree
  six with a fixed convention for removing scalars,
  the physical ground density per cell is
  $$
   f(0)=a(t)+\Delta\left[
    e_X+t a -
    {4(g_5-g_5^*)^2\over 2\pi (|v_{\pi,1}|+|v_{\pi,2}|)}
                   t^2\log(1/t)+O(t^2)\right] .                \tag{10}
  $$
  Here $a$ is the sea expectation of the fifth spin
  coefficient after the scalar convention.

The physical wall order at sufficiently small fixed
hopping still holds. The number of reversible pairs
remains four, and (8) adds at most one real control.
The tuning prescribed below leaves none extra. This
is a result on moving limits. It does not prove
microscopic criticality at fixed hopping.

## Defining the tuning

Use the [local rotations](../d3_flat_wall_20261219/LOCAL.md#a-bounded-rotation-at-each-degree)
in [the six-mode application](PHYSICAL.md#keeping-the-fifth-coefficient).
Let $V_5$ denote the entire degree-five coefficient at
$g_5=0$ on consecutive perfect cells, summed by cell
translation. Use the $L_j,R_j$ ordered logical Majoranas
of (2). In its Wick quadratic excitation symbol $m_5$
at the sea of $X$, put
$$
                        g_5^*=-{(m_5(\pi))_{12}\over 2i}.
$$
This prescription uses only finite clusters and fixed
separation contractions of a two-dimensional symbol.
In particular the indicated entry is purely imaginary
by Majorana conjugation. Scalars have no effect.

The direct projection of $Y_*$ onto a four-spin gap is
$iL_jR_j$ up to a scalar. The neighbouring terms each
contain an active coordinate and no contribution to
that bilinear, by [the static factorization](REDUCTION.md).
Take $V_5'=V_5+g_5\sum iL_j R_j$ up to the scalar
convention and use the Wick reference of $X+t V_5'$
for $Y$. Its first-order perturbation at $\pi$ is
$$
         2i (g_5-g_5^*)\begin{pmatrix}0&1\\-1&0\end{pmatrix}.
$$
The velocity matrix at this momentum is real symmetric
with one eigenvalue of each sign. In a real eigenframe
the skew part retains its modulus. Thus the pencil has
determinant
$$
        v_{\pi,1}v_{\pi,2}x^2-4(g_5-g_5^*)^2 .
$$
Exactly at the tuning it has two transverse real
branches. Otherwise it has none. The two zero-momentum
branches have positive definite velocity and each
interior crossing is simple. Their pencils always have
all roots real and transverse, with the same sum of
inverse absolute velocities by [the definite trace
identity](../majorana_even_20261219/DEFINITE.md#the-trace-per-energy-is-constant).
This proves the count and the coefficient of (10) by
[the response formula](../majorana_even_20261219/RESPONSE.md).
## Uniform physical transfer

Run the same rotation induction for one more degree.
At each step the bounded interval, fixed walls and
positive gap on the orthogonal complement give the
generator displayed in the local proof. The symmetric
product there already agrees with the formal sum
exponential through degree **six**, since its logarithm
is odd and the cubic and quintic terms were cancelled.
The extra degree only enlarges the fixed cones. The
first static wall test is unchanged, and (8) contributes
at order five to the local order payments. Each resulting
perfect interaction preserves spin parity, by the
parity-preserving coding and inverse of the original
proof. Keep also the entire bounded sixth coefficient
$Z_6$ and put
$$
              K=X+t V_5'+t^2 Z_6.
$$
Thus (7) of that proof holds with this $K$, the updated
scalar and remainder $Ct^7 L$ in both bounds. Indeed the
degree-six off-block entries after rotation still require
a defect at both ends, and replacing shortened intervals
by their perfect translation sums costs only at ends of
good stretches. All discarded Taylor terms now begin at
degree seven.

The same joining and record counts give error
$O(t^7+T e^{-c/T})$ in physical free energy relative
to $a(t)+\Delta f_K(u)$. In spin units this costs
$O(t^3)$ at zero temperature and is negligible in
the stated thermal windows. At the finite-level scale
the error is $O(J^2 t^3)=o(1)$ and the extra defect
factor tends to zero. The [even crossover theorem](../majorana_even_20261219/CROSSOVER.md)
applies by the pencil test above. One can also resolve
the nonlogarithmic shift by keeping $e_Y+t^2 B_2$
in place of the bracket in (10), with $O(t^{11/5})$
error, by [the second-order comparison](../majorana_even_20261219/SECOND.md).

For the interval, translation averaging after the
microscopic rotation must be controlled at the longer
length. The coding commutes with translation. In each
rotation stage a change to a translated gate colouring
costs $O((\ell+1)t^7)$ on an interval contraction.
To see this, compare the two products of gates via
their relative unitary. Through degree six it is the
identity by equality with the same formal exponential.
The logarithmic derivative of the relative product is
a sum of bounded local terms, obtained by differentiating
one gate and conjugating by its finite cone. Its Taylor
coefficients through degree five vanish as operators.
Discarding these zero sums leaves $O(t^6)$ per local
term. Integrating its commutator against the fixed probe
gives the asserted bound by bounded incidence. The
argument also applies to the full product and any
translate. Hence the entropy cost of this averaging is
$o(1)$ since $\ell^2 t^7\to0$. The circuit itself
still costs only $O(1)$ at the two ends.

After the record measurement and joining as in
[the interval proof](PHYSICAL.md#physical-entropy),
the mean uncovered fraction is at most
$C\Delta(\varepsilon+t^3)$ and the spin excess density
at most $C(\varepsilon+t^3)$. The sampling error is
therefore within the same entropy allowance. Use the
[interacting spin interval result](../majorana_even_20261219/INTERACTING.md)
with $d_0=6,d_1=|I|$ on the joined state to obtain
(9). For Gibbs states its estimate (27) and the
physical trace bounds at twice the temperature give
excess $O(u^2+t^{11/5}+J^{-2})$ in spin units, since
at least four roots remain. This proves the stated
replacement.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
The [quadraticity proof](QUADRATIC.md) and
[interval certificate](FIFTH_BOUNDS.md) evaluate the
tuning directly and put the original bond on the
four-slope side throughout the certified interval.
