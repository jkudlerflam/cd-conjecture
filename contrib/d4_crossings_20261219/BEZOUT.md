# Two positive matrices from just the ground root

**[Proved.]** For the [four-state terminal recurrence](README.md#terminal-polynomials)
take a real invertible hop, a simple lowest root $E$ of
the monic terminal determinant $D$, and positive left
species-zero ground weight. For each channel of gap
$g\ge0$ the whole quadratic transfer is obtainable by
solving two positive systems of sizes $n+1,n$. The only
spectral root needed is $E$. Arbitrary coincidences among
excited roots are allowed. The signed wall has a strictly
ordered set of $2n+1$ inertia transitions **before**
restricting to terminal data, as shown below.

These claims concern the projected coefficient. To infer
a physical leading charge one still needs selection, the
stated high and weak limits, spectator splitting and a
crossing count.

## Coefficient formula

Use the [ground frames](README.md#recovering-orientations-without-exponential-size-matrices).
At end $j=0,n$ let $U_j$ be the last $n$ rows of the
transposed frame and $p_j$ the ground weight. Use $r_j$
for the terminal vector numerator. Set
$$
 a=E-g/2,\qquad b=g/2,\qquad d=2n+1,\qquad
 v(x)=(1,x,\ldots,x^{d-1})^t .
$$
Form the monic degree-$d$ polynomial and the $n$ by $d$
coefficient matrices
$$
 q(x)=\frac{D(x+a)}{x-b},\qquad
 R_j v(x)=p_j U_j\frac{r_j(x+a)-r_j(E)}{x-b}.
$$
The subtraction is harmless since $U_j r_j(E)=0$.
All roots of $q$ are strictly positive. They are the
excited gaps increased by $g/2$, counted with multiplicity.
Define the symmetric Bézout matrix $H$ by
$$
        v(x)^t H v(y)=
         \frac{q(-x)q(-y)-q(x)q(y)}{x+y}.
$$
The numerator vanishes at $y=-x$. The quotient is even
under simultaneous sign reversal, so the even and odd
powers decouple. Then $H$ is positive definite and
$$
  \int_0^\infty e^{-gs} f_n(s) f_0(s)^t \,ds
                      = R_n H^{-1} R_0^t.                    \tag{22}
$$
Each channel uses its own shift in this formula. Combine
the answers with the [signed weight](SIGNED.md) and add
any [exterior correction](TILT.md) afterwards.

## Proof including repeated roots

Let $e$ be the last standard basis vector and define the
companion matrix $C$ by $C v(x)=x v(x)-q(x)e$. In
particular $(xI-C)^{-1}e=v(x)/q(x)$. The rational
terminal functions $R_j v(x)/q(x)$ therefore give
$$
                  e^{-gs/2} f_j(s)=R_j e^{-Cs}e.
$$
Indeed the residue at an excited root is precisely the
projected vector residue with weight $p_j$. The ground
pole has disappeared. The terminal resolvent is that of
a finite self-adjoint matrix, so higher poles cancel
even when $q$ has multiplicities. Equivalently integrate
the resolvents against $\exp(-sx)$ around the spectrum.

The last row satisfies $e^t H v(x)=(-1)^d q(-x)-q(x)$.
Substituting the companion identity in the bivariate
formula gives
$$
              C^t H+H C=H e e^t H .
$$
Sandwich by $e^{-C^t s},e^{-Cs}$ and integrate. Decay
holds even with Jordan blocks, so $H$ is positive
semidefinite. Its kernel would be $C$-invariant. Every
eigenvector is proportional to $v(t)$ at a root $t$,
where $e^t H v(t)=(-1)^d q(-t)\ne0$. This proves strict
positivity. Multiplying by the inverse on both sides
and integrating once more gives
$$
                H^{-1}=\int_0^\infty
                 e^{-Cs}e e^t e^{-C^t s}\,ds ,
$$
proving (22).

## Simple thresholds in the full coefficient space

Fix $g>0$. Use the unshifted companion at $g=0$ in a
common basis. Its $d$ impulse components span the space
$\mathcal V$ of $s^k e^{-t s}$ for each distinct positive
gap $t$ of multiplicity $m_t$, with $0\le k<m_t$. The
matrix exponential lies in this space and the unshifted
Gram matrix is strictly positive. Write $G_g,G_0$ for
the Gram matrices of these **same** components with
weights $e^{-gs},1$. The generalized eigenvalues of
$G_g$ against $G_0$ lie in $(0,1)$, are all simple,
and decrease strictly with $g$ by positive comparison.
Thus $G_0-\eta G_g$ loses one positive direction at
each reciprocal eigenvalue, all above one.

For simplicity, a nonzero real function in $\mathcal V$
has at most $d-1$ zeros with multiplicity on $[0,\infty)$.
Multiply by $e^{ts}$ for one gap and differentiate to
reduce its multiplicity by one, then apply Rolle's theorem
inductively, treating a constant separately. If $F$ is
a generalized eigenfunction, $(e^{-gs}-\rho)F(s)$ is
orthogonal to $\mathcal V$ in ordinary integration.
It needs at least $d$ interior sign changes. Otherwise
impose zeros at all its sign changes on a test function
in $\mathcal V$ and use any remaining conditions up to
$d-1$ as zeros with multiplicity at zero. A nonzero
solution exists by dimension. It has exactly those zeros
by the bound, so the inner product has strict sign.
This contradiction shows that $F$ has $d-1$ simple
interior zeros and cannot vanish at zero. A repeated
eigenspace would admit such vanishing, proving simplicity.

Adding one more positive gap, including a repeated one,
gives strict interlacing. The min-max principle gives
weak interlacing, and equality would put a full-space
eigenfunction in the smaller space by compression to a
hyperplane and simplicity. Its zero count forbids that.
The physical transfer uses two different rectangular
factors in general. The inertia statement alone gives
no count of its momentum crossings.

## Reproduction

Run `python3 bezout.py` in this folder with NumPy and
[python-flint](requirements.txt), about one second.
The [verifier](bezout.py) brackets the lowest root by
prefix definiteness at the lower end, a sign change and
a derivative interval excluding zero. Bisection and
Newton iterations only supply a candidate. It checks
three repeated-root walks against [Clifford powers](direct.py)
using the square-free annihilator, valid by self-adjointness.
It also reproduces every crossing sign for [ten](TEN.md),
[twelve](TWELVE.md) and [field-free twelve](ONE_TWELVE.md)
bits and checks transfer enclosures against the residue
method. The latter comparison shares the terminal
recurrence and ground frames. [Output](bezout.txt).
Codex GPT-6, 2026-12-19. No independent review.
