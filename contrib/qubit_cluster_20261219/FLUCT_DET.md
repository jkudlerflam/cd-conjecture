# The count and the quantum entropy in one interval determinant

**[Proved.]** Use [the occupied zero-temperature covariances](FLUCT_BOUNDARY.md).
Set $s(q)=|q|/\sqrt{1+q^2}$ and $d(q)=iq/(1+iq)$, using
the Fourier convention with derivative $iq$. Let $0\le u<1$
be fixed. Define a positive matrix symbol, up to the measure-zero
point at the origin, by
$$
 G(q)=\begin{pmatrix}s(q)&u d(q)\\ u\overline{d(q)}&s(q)\end{pmatrix},
 \qquad G_\infty=\begin{pmatrix}1&u\\u&1\end{pmatrix}.
$$
With the entropy integrand $F_L$ of (LIB4), the following
reduction holds for $L=ml\ge2$,
$$
       \log(mV/p)+F_L(u)=\mathcal E_L(G)+O_u(1).                \tag{LID2}
$$
In particular one can retain the count term in the calculation.
Replacing the singular covariance $1/s$ by its unrestricted
interval compression would not define a finite operator.

For matrix multipliers $R$ with positive limit $R_\infty$
and $R-R_\infty\in L^2$, write $W$ for compression to
$(0,L)$ and use the normalized determinant
$$
 \mathcal E_L(R)=\log\det{}_2(R_\infty^{-1} W(R))
     -L\int_{\mathbb R}\log\det{}_2(R_\infty^{-1}R(q))
                                                    \frac{dq}{2\pi}.
                                                                    \tag{LID3}
$$
Here $\det_2(I+T)=\det((I+T)e^{-T})$ removes the first
trace. In the applications the compressions are invertible
and the integral exists. The expression is unchanged by a
constant invertible congruence, by similarity after normalization.
For two such symbols $R,S$ with the same limit and $R-S$
integrable, the difference of (LID3) is
$$
 \log\det[W(R)W(S)^{-1}]
    -L\int \log\det[R(q)S(q)^{-1}]\,\frac{dq}{2\pi}.             \tag{LID4}
$$
Indeed the compressed difference is trace class by integrating
plane-wave kernels. Its normalized trace equals the integral
of that trace times $L$. These two linear corrections cancel.
The determinant quotient identity follows first in finite
dimension and then by finite-rank projections tending strongly
to identity, using Hilbert-Schmidt convergence of the two
perturbations, trace convergence of the difference and
uniform invertibility after normalization. For the determinant
continuity here one can expand $(I+T)e^{-T}-I$ starting at
degree two in trace norm.

## Removing a localized direction

Compare $G$ with the symbol
$$
 G_0=\begin{pmatrix}1&ud\\u\bar d&s^2\end{pmatrix}.
$$
Their determinants are both $(1-u^2)s^2$, and they differ
by integrable diagonal entries. Write $H=W(s)$, $Y=W(d)$
and $R=W(s^2)$. By the scalar inequality for the cross term
the compressed matrices dominate $1-u$ times their own
block diagonals. Both $H$ and $R$ are invertible for fixed
$L$ by the same argument as in (LIB2).

Restrict the **second** copy of $L^2(0,L)$ to $\mathcal U=v^\perp$
for $v(x)=e^{x-L}$. This changes the log quotient in (LID4)
by $O_u(1)$. The Schur complement for the one omitted
direction multiplies the restricted determinant ratio
relative to the full one by
$$
   \frac{\langle 0\oplus v,W(G)^{-1}(0\oplus v)\rangle}
        {\langle 0\oplus v,W(G_0)^{-1}(0\oplus v)\rangle}.
$$
Each pairing is bounded below by a constant since the norms
of the compressions are bounded. Both are bounded above
using $H\ge R$ and $R\ge e^{x-L}/2$. In fact $R$ is identity
minus the kernel $\tfrac12 e^{-|x-y|}$ and the latter
inequality retains just the exterior to the right in the
zero-extension difference form.

The map $f\mapsto f'+f$ takes $H^1_0(0,L)$ bijectively onto
$\mathcal U$ by the first-order equation. Put $y=f'+f$.
With zero extension, $d$ takes $y$ to $f'$. Thus
$T=Y|_{\mathcal U}$ maps $\mathcal U$ boundedly and
invertibly onto $\mathcal K$, the mean-zero subspace,
using the primitive for the inverse at fixed $L$.
Moreover
$$
 R|_{\mathcal U}=T^* T,\qquad H|_{\mathcal U}=T^* B T
$$
as compressed forms, since $|d|^2=s^2$. Taking Schur
complements of the first block for the two restricted
matrices now gives respectively
$$
       T^*(B-u^2 H_c^{-1})T,\qquad (1-u^2)T^*T.
$$
The ratio of these complements has log determinant
$F_L(u)-\log\det H_c$ by (LIB2) and (LIB4).
The first blocks add $\log\det H$, so
$$
 \mathcal E_L(G)-\mathcal E_L(G_0)
       =\log\langle e,H e\rangle+F_L(u)+O_u(1),                 \tag{LID5}
$$
where $e$ is the normalized constant. Here the Schur
formulas for ratios only use trace class changes in blocks.
For instance in the block unitriangular factorizations,
corresponding factors differ by trace class, and the
unitriangular quotients have determinant one.

## The reference determinant

Apply the constant triangular change $(x,y)\mapsto(x-uy,y)$
to $G_0$, then normalize the second slot by $(1-u^2)^{-1/2}$.
The limit is identity. The first diagonal stays identity,
the upper right is a multiple of $d-1$ and the second
diagonal differs from one by an integrable multiple of
$1-s^2$, since $\operatorname{Re}d=s^2$. For blocks
$\left(\begin{smallmatrix}I&F\\F^*&I+E\end{smallmatrix}\right)$
with $F$ Hilbert-Schmidt and $E$ trace class, the regularized
determinant is $\det(I+E-F^*F)\exp(-\operatorname{Tr} E)$
by finite-dimensional approximation. The trace cancels in
(LID3). Evaluating the Schur complements yields
$$
 \mathcal E_L(G_0)
   =\log\det\frac{R-u^2Y^*Y}{1-u^2}
          -L\int\log s^2\,\frac{dq}{2\pi}.
$$
The difference $R-Y^*Y$ is $|v\rangle\langle v|/2$.
Indeed the line operator for $d$ is identity minus convolution
by $1_{x>0}e^{-x}$, with the exterior output supported on
the right and proportional to the pairing with $v$. The
localized inverse bound above makes this rank-one change
cost $O_u(1)$ in the log determinant. The bulk integral is
$-1$, by integration by parts.

Finally $\det R=e^{-L}(1+L/2)$. For a direct check, use
the Fredholm series of identity minus $\tfrac12 e^{-|x-y|}$.
In ordered coordinates the determinant of
$[e^{-|x_i-x_j|}]$ is the product of $1-e^{-2(x_j-x_{j-1})}$
over the internal gaps, by subtracting consecutive rows
starting from the last. Taking the Laplace transform in
$L$ at large $z>0$ gives
$$
 \frac1z-\frac1{2z^2}\sum_{j\ge0}
       \left(-\frac1{z(z+2)}\right)^j
     =\frac1{z+1}+\frac1{2(z+1)^2}.
$$
The ordered integrals are bounded in absolute value by
$(L/2)^k/k!$ at order $k$, justifying the series calculation.
This gives $\mathcal E_L(G_0)=\log L+O_u(1)$, and (LID5)
proves (LID2) with $mV/p=L\langle e,H e\rangle$.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
