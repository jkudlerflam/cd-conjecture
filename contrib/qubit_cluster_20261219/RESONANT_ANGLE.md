# A resonance curve for the real part in the moving gauge

**[Proved.]** In the [tilted symmetric gas](SLIDING.md)
use $k$ itself as a small real control. Put
$$
     c=\cos 2k,\quad \sigma=\sin 2k,\quad
     u e^{i\theta}=e^{ik}(4c+H-2i\sigma).
$$
For $H$ near $h=u_c-4$ the single-particle bottom is
at $k$ in the staggered gauge. Indeed it is stationary
and the unique quadratic minimum persists by continuity.
In the gauge centred there the two forward amplitudes
are $-(4c+H)+2i\sigma$ and $c-i\sigma$, and
$E_1=-6c-2H$. In particular the second hop retains unit
modulus. The physical bond uses $iu e^{i\theta}/2$
in [(23)](REDUCTION.md).

There is an explicit analytic choice $H=h_c$ near
$c=1$ such that the **real part** of the excess over
$NE_1$ has a two-body resonance, is nonnegative in all
counts and satisfies the local profile estimates below.
At $c=1$, $h_1=h$. We use a subscript on $h_c$ to
denote dependence on $c$, unrelated to central charge.

## Rank-one equation

For $v=e_1+e_2$ and the half-line Neumann path Laplacian
$\Delta^N$, define
$$
      J(H,c)=H I+c\Delta^N-(1-c)e_1e_1^t,\qquad
      v^t J(h_c,c)^{-1}v=3 .                                    \tag{V}
$$
At $(h,1)$ the equation holds by (6). The inverse
is positive definite in this neighbourhood, and the
derivative of the test with respect to $H$ is strictly
negative. This proves analytic existence and uniqueness
locally. The normalized vector
$$
       d=J(h_c,c)^{-1}v\ \big/\sum_j (J(h_c,c)^{-1}v)_j,
          \qquad \omega_j=\sum_{l=1}^j d_l,\quad\omega_0=0
$$
is strictly positive and obeys $Jd=pv$,
$p=\omega_2/3$. Indeed the inverse has strictly positive
entries by factoring the strictly dominant diagonal
and expanding the nearest-neighbour matrix. For $j\ge2$
one has $d_j=d_2 r^{j-2}$ with $r\in(0,1)$ solving
$c(r+r^{-1}-2)=h_c$. All estimates below are uniform
for $c$ sufficiently close to 1.

On each insertion interval use the
[threshold gradient convention](CONTACT.md). Relative
to the atomic value, the real form at $H=h_c$ is
$$
 M_c=\langle q,F_m q\rangle
      -\tfrac13(|q_1+q_2|^2+|q_m+q_{m-1}|^2),\quad
 F_m=h_c I+c\Delta_m^N-(1-c)(e_1e_1^t+e_me_m^t).
$$
Indeed the compressed squared Dirichlet Laplacian
already subtracts $c$ at each end. The two actual
attractions are unchanged. On the half-line omit the
absent end. Then the null gradient $d$ integrates to
a bounded nondecaying solution $\omega$ starting from
zero. This is the resonance. Increasing $H$ by $a$
adds exactly $a\mathcal D$ in the full excess.

## Uniform bounds at both ends

Use $A=f_2/\omega_2$, $B'=f_{m-2}/\omega_2$,
$U=|A|^2+|B'|^2$, $z=q-Ad+B'\operatorname{rev}(d)$
with the same omission rules as in (7). On finite
intervals
$$
    M_c\ge C^{-1}(\|z\|^2+r^m U),\qquad
    |M_c-\langle z,F_m z\rangle|
                     \le C r^m(U+\|z\|^2).                      \tag{W}
$$
In the second inequality the factor on $U$ need not
include an extra interval length. For $m\ge4$, the
truncated relation reads $F_m d=pv-\eta e_m$ with
$\eta=c(d_m-d_{m+1})+(1-c)d_m$. Put
$\chi=p(d_{m-1}+d_m)+\eta d_1$. The expansion of
[(9)](CONTACT.md) is unchanged,
$$
 M_c=\langle z,F_m z\rangle
 -2\eta\operatorname{Re}(\bar A z_m-\overline{B'}z_1)
       +(\chi-\eta d_m)U-\chi|A-B'|^2 .
$$
Here $\eta,\chi$ are comparable to $r^m$. For the
second estimate use $|A-B'|^2\le2U$. For the first
use $|A-B'|^2\le m\|z\|^2/\omega_m^2$ and absorb
the mixed term at large $m$, retaining a positive
part of $\chi U$ and of $F_m\ge(h_c-(1-c))I$.
For the finitely many short lengths use strict
[positivity at $c=1$](THRESHOLD.md) and continuity.
On a half-line the error vanishes exactly.

In particular [(18)](EXCLUSION.md) holds with these
profiles, $M_c$ and $r$. Its telescoping proof uses
only (W), geometric tails, the positive lower bound
on $\omega_1$ and bounded norm of $F_m$. The span
estimate (15) follows as well, with unchanged proof
using the positive middle tag at $m=2$. Write
$\mathcal M_c$ for the sum of the $M_c$. With
$y_i=x_i-2i$, let
$$
       W(y)=\prod_{i=1}^{N-1}\omega_{y_{i+1}-y_i+1},
                     \qquad G(y)=f(y)/W(y).
$$
For any $N$ and compactly supported $f$, summing
over all forward unit edges $e=(y,y+e_i)$ staying
in the ordered chamber gives
$$
     \sum_e W(y)^2|\nabla_e G|^2\le C\mathcal M_c[f].
                                                                    \tag{X}
$$
In fact only the two profiles touching the moving
tag change. All spectator factors are constant
along its insertion interval, so (18) applies
without any count-dependent lower bound on $W$.
The weights at endpoints of a unit edge are
comparable uniformly in $N$. These estimates concern
the real part of the operator only.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
## Algebraic evaluation

Eliminate positions $j\ge3$ in (V) using the decaying
root. The remaining matrix is
$$
       \begin{pmatrix}c(r+r^{-1})-1&-c\\-c&c/r\end{pmatrix}.
$$
Testing the vector $(1,1)$ gives
$$
        c r^3+(2c-1)r^2+5c r-3c^2=0,\qquad
             h_c=c(r+1/r-2).
$$
The polynomial is strictly increasing on $[0,1]$
near $c=1$ and has opposite endpoint signs. This
specifies the curve without any large matrix limit.
The [check](angle_resonance.py) evaluates the curve,
assembles the real form two ways through $m=29$, and
checks the end residual. [Output](angle_resonance.txt).
Run `python3 angle_resonance.py` with NumPy and SciPy in
a few seconds. The sampled angles do not set the
neighbourhood size in the analytic proof.
