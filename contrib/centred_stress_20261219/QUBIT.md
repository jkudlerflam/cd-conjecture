# Qubit checks and a parity caveat

## The XX ring at every even size

**[Proved.]** On an even periodic ring, $L\ge4$,
use $h=-(XX+YY)/2$ with a possible improvement
$\lambda(n_j-n_{j+1})$, $n=(I-Z)/2$. At
$q=2\pi m/L$, $0<m<L/2$, set
$t_a=2\pi(a+\tfrac12-m/2)/L$ for $a=0,\ldots,m-1$.
The [positive site response (2)](README.md#exact-microscopic-definition)
and the raw bond response are respectively
$$
\begin{aligned}
 \mathcal F_L(q)&=\frac1{4L}\sum_a
                 \frac{\tan^2 t_a}{\tan^2(q/2)},\\
 F_{h+\lambda\nabla n,L}(q)&=\frac1{4L}\sum_a
 \left(\frac{\tan^2 t_a}{\sin^2(q/2)}
                   +\frac{\lambda^2}{\cos^2 t_a}\right).
\end{aligned}
$$
Indeed the Jordan–Wigner dispersion is $-2\cos k$.
The half-filled state requires antiperiodic momenta
for even $L/2$ and periodic momenta for odd $L/2$.
It straddles each Fermi point at half a grid step.
Summing the geometric series gives energy
$-2\csc(\pi/L)$, strictly below the other grid's
minimum $-2\cot(\pi/L)$ even allowing its zero modes.

A transition moves one particle from $k$ to $k+q$
across $\pi/2$, with midpoint $\pi/2+t_a$ and cost
$4\sin(q/2)\cos t_a$. The hopping bond amplitude
in a bond-centred convention is $2\sin t_a$. The
number gradient adds a purely imaginary amplitude
of modulus $2|\lambda|\sin(q/2)$. Site sharing
multiplies the original hopping amplitude by
$\cos(q/2)$ and removes the improvement by definition.
The particle-hole states are orthogonal, proving
the formulas.

Since $\tan t/t$ increases on $(0,\pi/2)$ and
$\sum_a(a+1/2-m/2)^2=m(m^2-1)/12$,
$$
 \left(\frac{q/2}{\tan(q/2)}\right)^2
       \frac{m-1/m}{12L}
 \le\mathcal F_L(q)\le\frac{m-1/m}{12L}.
$$
In particular the first mode vanishes exactly.
At any fixed $m$, $12L\mathcal F_L/m\to1-1/m^2$,
and $12L F_{h+\lambda\nabla n,L}/m$ has the
additional term $3\lambda^2$ in its limit.
The same formulas give limits $1$ and
$1+3\lambda^2$ for $1\ll m\ll L$.

## Direct spin check

**[Numerical.]** The [script](qubit.py) builds the
full periodic spin matrices and uses the actual
ground parity for every chain. It compares (2)
with (3) on the nonsingular filled-sea grids.
The parameter order is $XX,XY,YX,YY,Z$, with one
full field per site. In the Majorana order $X,Y$
with Jordan–Wigner strings the skew on-site block
is $-2z\,iY$ and the forward block is
$2\left(\begin{smallmatrix}yx&yy\\-xx&-xy\end{smallmatrix}\right)$,
where lower-case pairs denote real coefficients.

One case shows why the filled-sea hypothesis matters.
For $(-0.6,0.7,-0.35,-0.48,0.16)$ at $L=4$ the
even-sector vacuum before parity selection is lower
than the spin ground energy by 0.16906. Using it
gives a mode-one error about 0.00137. In this case
the script also computes the response after exchanging
the lowest positive level and its negative-energy
partner in the occupation list. The same pair creation
calculation holds relative to this excited Gaussian
state, retaining positive total excitation energies.
The bound on the absolute ratio by $1/2$ is no longer
justified, since the two physical one-particle energies
can have the same sign.

Run `python3 qubit.py` here with NumPy in about
one second. With this correction all nonzero momenta
agree within $10^{-10}$ on $L=4,6,8$ for four
different bonds. The tests also include an arbitrary
three-axis telescoping change and scalar shift,
the raw XX response at $\lambda=0,1,3$ and
the analytical values at 4,096 sites.
[Output](qubit.txt). Codex GPT-6, 2026-12-19.
No independent review.
