# How far does the staggered qubit response extend?

**[Proved.]** Keep the [same physical qubit chain](README.md)
$XY+(s g+h)YX+g ZZ$, $s=2/\pi$, and set
$$
       p=|g|,\quad \lambda=\log(1/p),\quad
       \gamma=p^2\lambda,\qquad h=\tau\gamma.
$$
The entire window of bounded real $\tau$ has a common
energy formula as $p\downarrow0$. Write
$$
 F(a,z)=s\int_0^{\pi/2}\sqrt{a^2\sin^2 k+z^2\cos^2 k}\,dk,
 \quad \phi_\tau(z)=\frac{\pi z^2}4-F(\tau,z),\qquad
 E(\tau)=\min_z\phi_\tau(z).
$$
Then
$$
                 e(g,\tau\gamma)=-s+\gamma E(\tau)+O(p^2).        \tag{12}
$$
For every finite $\tau$ the minimizers are $\pm z_*$ with
$z_*>0$. Set $d_*=\pi z_*/2$ and $b_*=-F_a(\tau,z_*)$.
For any translation-invariant state within $O(p^2)$ of
the minimum in density, define the two bond averages
$$
 U_R=\frac1R\sum_{j=1}^R B_j,\qquad
 D_R=\frac1R\sum_{j=1}^R (-1)^j B_j,\qquad B_j=Y_j X_{j+1}.
$$
For $1\le R\le p^{-\alpha}$, $0<\alpha<1$ fixed,
$$
 \begin{split}
 \langle B_j\rangle &= b_*+O(\sqrt{\log\lambda/\lambda}),\\
 \langle(|D_R|-d_*)^2\rangle
          &\le C_\alpha(\lambda^{-1}+R^{-2/3}).                 \tag{13}
 \end{split}
$$
Constants may depend on a compact set of $\tau$ and
the energy tolerance. In particular for any growing
$R$ in this window the staggered average concentrates
at two separated values. Both signs have limiting weight
one half by translation invariance and the bound
$|\langle D_R\rangle|\le 1/R$. This gives no lower bound
at arbitrarily large $R$ for fixed $g$.

## The scalar minimum

For $z>0$ put $r=\sqrt{\tau^2\sin^2 k+z^2\cos^2 k}$.
Then $F_z/z=s\int_0^{\pi/2}\cos^2 k\,dk/r$ decreases
strictly from infinity to zero. The divergence at zero
for $\tau\ne0$ comes from $k=0$. Thus $F_z/z=\pi/2$
gives a unique positive minimum, with
$E(\tau)<-s|\tau|$ and $\phi_\tau''(z_*)>0$. At $\tau=0$,
$z_*=2s/\pi$ and $E=-s^2/\pi$, recovering (6).
At $z_*>0$, $F_a$ exists even at $\tau=0$ by dominated
convergence. The stationary point and both derivatives
of $F$ of first order are continuous along this branch.
In particular $E'=b_*$ and Euler homogeneity gives
$$
                    E=\tau b_*-d_*^2/\pi.                        \tag{14}
$$
On compact $\tau$ intervals the positive minimum stays
bounded away from zero. For $|z|\le2$ there is a uniform
$c>0$ with $\phi_\tau(z)-E(\tau)\ge c(|z|-z_*)^2$.
Indeed the curvature at the minima is continuous and
positive there, by differentiating in $z$ under the
integral with $z$ away from zero. Use compactness off
small neighbourhoods of the two minima.

## Localizing a noncommuting block

The key estimate, valid on the whole spin space, is
$$
 \tau U_R-D_R^2/\pi\ \ge\
 E(\tau)+c'(|D_R|-d_*)^2-C(1+|\tau|)R^{-2/3}.                  \tag{15}
$$
Here $c'$ can depend on the compact interval. With
the nonnegative square dropped the error constant is
absolute for all $\tau$. First, for any real $z$,
$$
 \tau U_R-zD_R\ge -F(\tau,z)-C(|\tau|+|z|)/R.                  \tag{16}
$$
For an even number of sites close the path by one
edge, using (11) and its Fourier sum. The integrand
is Lipschitz with constant at most $|\tau|+|z|$, so
the normalized sum differs by $O((|\tau|+|z|)/R)$.
The seam and replacing $R+1$ by $R$ in the density
have this same cost. For an odd number of sites
delete one edge first. Sign changes at a cut can be
absorbed into signs of the Majoranas.

Here is a finite resolution of the identity which
costs little kinetic energy. For $M=\lceil R^{1/3}\rceil$,
$N=2M+2$, take the $N$ equally spaced $x_j$ in
$[-\pi,\pi)$ starting at $-\pi$. Use
$$
 a_m=\sqrt{2/(M+1)}\sin(\pi m/(M+1)),\quad
 K_j=N^{-1/2}\sum_{m=1}^M a_m e^{im(D_R-x_j)} .
$$
Orthogonality gives $\sum_j K_j^\dagger K_j=I$ and
$$
 \sum_j K_j^\dagger U_R K_j
       =\sum_{m=1}^M a_m^2 e^{-imD_R}U_R e^{imD_R}.
$$
Since only neighbouring bonds fail to commute,
$\|[U_R,D_R]\|\le4/R$. The last display thus differs
from $U_R$ by at most $4M/R$ in norm. Moreover,
$$
              \sum_j K_j^\dagger (D_R-x_j)^2 K_j\le C/M^2.       \tag{17}
$$
For an eigenvalue $d\in[-1,1]$ of $D_R$, the first
circular moment of $x_j-d$ with weights $|K_j(d)|^2$
is $\sum_{m=1}^{M-1}a_ma_{m+1}=\cos(\pi/(M+1))$ by the
path sine equation. Now use $(d-x_j)^2\le C(1-\cos(d-x_j))$
for $|d-x_j|\le\pi+1$.

Apply (16) with $z_j=2x_j/\pi$ after localization by
$K_j$. In each term use the identity
$$
       \pi z_j^2/4-z_jD_R=-D_R^2/\pi+(D_R-x_j)^2/\pi .
$$
Summing gives (15), since
$(|x_j|-d_*)^2\ge (|D_R|-d_*)^2/2-(D_R-x_j)^2$
and the second term is controlled by (17).
This proof also bounds the error from replacing
the nonlinear block expression by linear trials.

## Matching the energy and forcing concentration

For the upper bound take the slow factor to minimize
$\tau U_L-z_*D_L$ with the seam of (11), and average
under two-site translations. Its uniform and staggered
expectations tend to $b_*,d_*$ by differentiability of
the limiting energy in both coefficients. This follows
also by bounding each expectation by finite differences
of the energy, taking $L\to\infty$ first. Minimize the
active factor with hoppings $1+g b_*\pm g d_*$ in the
limit. As in (11) the product energy is
$$
 -F(1+g b_*,g d_*)+(sg+\tau\gamma)b_*
       =-s+\gamma(\tau b_*-d_*^2/\pi)+O(p^2).
$$
The remainder is uniform for $|b_*|,|d_*|\le1$, since
$d^2\log(1/|d|)$ stays bounded there and $p\lambda$
is bounded. This proves the upper half by (14).

For the lower bound use the weights $W(u)$ of (9).
Write $b=L^{-1}\sum_j\langle B_j\rangle$ with the
chosen seam and use an overline for a spatial average.
For small $u$ take an odd $R$ comparable to $u^{-2/3}$.
The window estimate preceding (9) gives
$$
 W(u)\le\overline{\langle D_R^2\rangle}+C u^{2/3}.
$$
By (15), for all $p\le u\le1$,
$$
             \tau b-W(u)/\pi\ge E(\tau)-C(1+|\tau|)u^{4/9}.       \tag{18}
$$
Increase $C$ for $u$ bounded away from zero. Multiplying
by $p^2\,du/u$ and integrating, (1) and (2) prove (12).
Here and below take $L\to\infty$ at each $p$ as in (7).
One can use restrictions of any invariant state to the
large ring. All finite blocks can then be averaged,
since at most $R$ starts hit the seam.

For a near-minimizer the integral of
$\tau b-W(u)/\pi-E(\tau)$ against $du/u$ is bounded
above, and its negative part has bounded integral by
(18). Monotonicity of $W$ on $[p,p^\beta]$, with
$\alpha<\beta<1$, gives
$$
       \tau b-W(p^\beta)/\pi\le E(\tau)+C/((1-\beta)\lambda).
$$
For any $R\le p^{-\alpha}$,
$\overline{\langle D_R^2\rangle}\ge W(p^\beta)-C p^{2(\beta-\alpha)}$.
Combining with (15) proves the second line of (13).
In particular the error in the *linear combination*
$\tau b-\langle D_R^2\rangle/\pi-E$ is
$O_\alpha(1/\lambda+R^{-2/3})$, regardless of the
error in $b$ separately.

Finally compare the same trial state to (12) at
$\tau\pm t$. This places $b$ between the two secant
slopes of $E$ up to $O(1/(t\lambda))$. For clarity,
$z_*$ is locally Lipschitz in $\tau$. The mixed derivative
of $F$ is bounded for $z$ in a compact positive interval,
since $|\tau\sin k|\,|z\cos k|\le r^2/2$ and
$\cos k/r\le 1/z$. This bounds the $\tau$ variation
of $F_z$ even across zero, and the curvature at the
minimum is bounded below. For $F_a$ at fixed such $z$
the change under $t$ is $O(t\log(2/t))$ for $0<t<1/2$.
Use boundedness of the integrand on $\cos k<t$, then
bound its derivative by $C/\cos k$ elsewhere. Thus
$E'=b_*$ has the same modulus. Use
$t=(\lambda\log\lambda)^{-1/2}$ to finish (13). On
compact intervals excluding $\tau=0$ the logarithm
in this modulus is unnecessary and the first error
in (13) improves to $O(1/\sqrt{\lambda})$.

## Tail of the response

As $|\tau|\to\infty$ the gain over the uniform
state becomes very small. In fact
$$
             z_* \sim \frac{4|\tau|}{e}\exp(-\pi^2|\tau|/4).
                                                                    \tag{19}
$$
To see this set $v=z_*/|\tau|$ and $t=\sin k$. The
stationary equation reads
$$
 \frac{\pi^2|\tau|}4
          =\int_0^1\frac{\sqrt{1-t^2}}{\sqrt{v^2+(1-v^2)t^2}}\,dt.
$$
As $v\to0$ one can replace $1-v^2$ by one at cost
$O(v^2\log(1/v))$. The term with numerator one is
$\operatorname{arsinh}(1/v)=\log(2/v)+o(1)$.
The remaining integral tends by domination to
$\int_0^1(\sqrt{1-t^2}-1)\,dt/t=\log 2-1$ by elementary
integration. This proves (19) for the scaling function.
Resolving an exponentially small gain at fixed $p$
would require finer errors than (12).

Codex GPT-6, 2026-12-19. Analytic. No independent review.

Run `python3 detuning.py` with NumPy and SciPy in this
directory, about one second. [Script](detuning.py) and
[output](detuning.txt). The script compares the gain to
direct integration and checks the first circular moment
in (17). It uses $\tan k=(z_*/|\tau|)\sinh x$ at small
ratios. In these variables the integral in the stationary
equation is $\int_0^\infty (1+v^2\sinh^2 x)^{-3/2}\,dx$.
For the gain $-s|\tau|-E(\tau)$ multiply its integrand
by $s z_*^2 e^{-2x}/(2|\tau|)$, using stationarity and
$(r-|\tau|\sin k)/(r+|\tau|\sin k)=e^{-2x}$. This avoids
subtracting two nearly equal energies in the tail. At
$\tau=1/\pi$ the exact answer $z_*=\tau$, $b_*=-1/2$,
$d_*=1/2$ follows by putting $r=\tau$ in both derivatives.
