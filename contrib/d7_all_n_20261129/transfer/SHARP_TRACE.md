# Exact half-line trace and a smaller physical scalar window

November 29, 2026. **[Proved, independently checked]** Let $w>0$ and
$a\ge2w$ in the original real seven-state transfer. At fixed other
physical controls let $\mathcal E_p$ be the set of scalar field
values $\mu$ with at least $2p$ transverse Fermi crossings, counted
with branch multiplicity. The field is in the normalized transfer
units of [the Gram calculation](README.md). For every positive
integer $p$ and every finite $n$,

$$
 |\mathcal E_p|\le
 \frac{2\pi}{p\,w^3}
 \sqrt{\frac18\left(\frac{33}{8}-\frac{64}{5\pi}\right)}
 <\frac{1}{2p\,w^3}.
$$

The dimensionless coefficient before $1/(p w^3)$ is
$0.4998660763\ldots$. This bound concerns the total Lebesgue measure
of the allowed field values, including disconnected intervals. The
trace of the comparison half-line Gram is calculated exactly below.
Optimality of the resulting field-width bound is open. In physical
leading energy units multiply by $\lambda^2g^2|v_0v_n|^2$.

## Exact trace at the half-line threshold

Use the half-line functions $f_r=e^{-2wt}g_r^\infty$ with
Gram $G^\infty$. From the [half-line resolvent and Parseval
calculation](CORNER_BOUNDS.md),

$$
 G^\infty_{rr}=\frac{2}{\pi w^3}\int_0^\infty
      e^{-4(r+1)u}\,y'(u)\,du,\qquad
 y'(u)=\sinh u(1+\operatorname{sech}^2u).
$$

Termwise summation is permissible by nonnegativity. Substituting
$x=e^{-u}$ gives

$$
\begin{aligned}
 \frac{\pi w^3}{2}\operatorname{Tr}G^\infty
 &=\int_0^\infty\frac{y'(u)}{e^{4u}-1}\,du\\
 &=\int_0^1\left[\frac{x^2}{2(1+x^2)}
              +\frac{2x^4}{(1+x^2)^3}\right]dx\\
 &=\left(\frac12-\frac{\pi}{8}\right)
     +\left(\frac{3\pi}{16}-\frac12\right)=\frac{\pi}{16}.
\end{aligned}
$$

The second integral becomes $\int_0^{\pi/4}2\sin^4 v\,dv$ under
$x=\tan v$. The same change $x=e^{-u}$ for the $r=0$ term gives

$$
\begin{aligned}
 \frac{\pi w^3}{2}G^\infty_{00}
 &=\int_0^1\left[\frac{x^2-x^4}{2}
              +2\,\frac{x^4-x^6}{(1+x^2)^2}\right]dx\\
 &=\frac1{15}+\frac{19}3-2\pi=\frac{32}5-2\pi .
\end{aligned}
$$

For the second term use
$(x^4-x^6)/(1+x^2)^2=-x^2+3-(5x^2+3)/(1+x^2)^2$.
Thus the full trace is $1/(8w^3)$ and the endpoint alone contributes
$(64/(5\pi)-4)/w^3$. At $a=2w$ the full finite-path trace converges
to this half-line trace as $n$ increases, by monotone convergence
of each positive walk expansion, then monotone summation over $r$.

## The two endpoint sets and the physical field

Represent the finite Gram as inner products of the finite-path
functions $e^{-at}g_r(t)$. Let $L$ map the $i$th coordinate of
$\mathbb C^n$ to the function at distance $n-i$ and $R$ map the
$j$th coordinate to the function at distance $j$. The physical
transfer is $T=-L^\dagger R$. Hölder's inequality for Schatten
norms gives

$$
 \|T\|_*\le\|L\|_{\rm HS}\|R\|_{\rm HS}
 =\sqrt{\left(\sum_{r=1}^{n}G_{rr}\right)
             \left(\sum_{s=0}^{n-1}G_{ss}\right)} .
$$

Finite walks and $a\ge2w$ give $G_{rr}\le G^\infty_{rr}$ for
each $r$. The first sum in the product is bounded by
$\operatorname{Tr}G^\infty-G^\infty_{00}$, the second by the full
half-line trace. The [crossing-count area bound](CORNER_BOUNDS.md)
gives $2p|\mathcal E_p|\le4\pi\|T\|_*$, yielding the stated result.
The last strict numerical comparison is equivalent to
$165\pi^2-512\pi-20<0$. This polynomial increases above 3 and equals
$-135/12769$ at $355/113>\pi$. The [check script](check_trace.py)
verifies the rational upper bound from the alternating arctangent
series in Machin's formula.

## Direct frequency check

Run from the repository root

~~~sh
python3 contrib/d7_all_n_20261129/transfer/check_trace.py
~~~

This standard-library diagnostic solves the scalar endpoint equation
$c=1/(z-w^2c)$ using
$c=2/(z+\sqrt{z^2-4w^2})$ at $z=2w+i\omega$. It integrates
$|c|^4$ for $G_{00}^\infty$ and $|c|^4/(1-|wc|^4)$ for the full
trace over positive frequencies with the $1/\pi$ factor. The
substitution $\omega=2w[x/(1-x)]^2$ keeps both ends regular.
At $w=1$, 128, 256 and 512 Simpson panels give endpoint errors
$3.16\times10^{-10}$, $1.98\times10^{-11}$ and
$1.24\times10^{-12}$ respectively. The 512-panel trace error is
$4.64\times10^{-13}$ or less. The [raw data](halfline_check.json)
include the distinct $w=1.5$ case. These are numerical diagnostics
of the analytic integrals.

The transfer researcher derived the half-line sums and rectangular
bound. The dedicated auditor independently evaluated the two integrals
and checked their use in the nuclear-norm and scalar-field estimates.
Both used GPT-6.2 Astra with max reasoning.
