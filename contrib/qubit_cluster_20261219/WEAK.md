# A trimer throughout the entire dimer window

**[Proved, computer-assisted.]** In the [effective qubit gas](README.md),
$$
       E_1+E_2-E_3>u^8/10000\qquad(0<u\le0.3).
$$
Together with the [interval and endpoint certificate](INTERVAL.md)
and [all-particle comparison](THRESHOLD.md), this gives the
equivalence for every $u>0$
$$
       E_3<E_1+E_2\quad\Longleftrightarrow\quad
       E_2<2E_1\quad\Longleftrightarrow\quad u<u_c .
$$
The small-$u$ variational bound has leading coefficient
$81/131072$ times $u^8$ for the binding. The true gap could
be larger. Binding relative to separated clusters leaves the
per-particle comparison open at small $u$.

## Two long tails and three shorter waves

Let $w=iv$, $0<v\le3/40$. All square roots below have positive
value at the origin. Set
$$
\begin{gathered}
 x=-4w^2,\quad p=(1-2w^2)^{-1},\quad b=\sqrt p,\quad
 a=\sqrt{(1-3w^2)p},\quad U=4w(1-w^2)a=iu(x),\\
 T=\sqrt{1+U^2/16}+U/4,\qquad t=iT=e^{iK},\\
 c=2wa,\quad d=c/(1-p/3),\quad l=\sqrt{p+c^2/4},
 \quad L_\pm=c/2\pm l,\quad A_+=(d-L_-)/(2l),\quad A_-=1-A_+,\\
 D=1+U+U^2/2,\qquad
 \tau=1-9(1+5U^2)U^4/1024 .
\end{gathered}
$$
Here $u=4v(1+v^2)\sqrt{(1+3v^2)/(1+2v^2)}$ increases from
zero to a value between $0.30$ and $0.31$, so $0<\tau<1$.
The chosen momentum minimizes the atom energy. The two pair
roots $iL_\pm$ have modulus $b<1$. Their combination with
weights $A_\pm$ has initial values $1,id$, the exact pair
in [(1)](README.md). We give the separated atom a much
longer tail, with scale $1/(1-\tau)$ of order $u^{-4}$,
and use three corrections on the pair scale $u^{-2}$.

For the two gaps minus two $r,s$ take the following **seven**
waves $t^{x_1} H Z^r(iW)^s$ and sum them.

| $Z$ | $W$ | $H$ |
|---|---|---|
| $\tau$ | $L_\pm$ | $A_\pm$ |
| $-T L_\pm$ | $\tau T$ | $D A_\pm$ |
| $b$ | $-bT(-w)$ | $-1/2+U/4-5U^2/32$ |
| $b$ | $bT$ | $-1-U/2-7U^2/32$ |
| $-bT^2$ | $bT$ | $-1/2-3U/4-21U^2/32$ |

Since $T(-w)=1/T(w)$, all seven waves are square summable
in the gap variables.

## A sign check with no nearly singular division

Take $(z,q,h)$ from the bra row evaluated at $-w$, and
$(Z,W,H)$ from the ket row at $w$. Set $R=zZ$, $S=qW$.
As in [SEVEN](SEVEN.md) each ordered pair contributes
$hH/[(1-R)(1-S)]$ to the norm squared. Multiply this term
by
$$
  -E_1-E_2+\sum_{f}f(U-f)
     -(1-R)(2+2R/3)-(1-S)(2+2S/3)
$$
to get its contribution to the excess quadratic form.
Here $f$ runs over
$$
      Tz,\quad -Zq,\quad W,\quad -T(-w)Z,\quad Wz,\quad -q .
$$
Indeed the six shift factors are $if$, giving
$u(if)+(if)^2=f(U-f)$. Use $E_1=-2+U^2/4$ and the
[global pair energy](README.md) at $x$.

Clear the **same** product of all 49 denominators from
both sums, obtaining $n(w)$ for the form and $m(w)$ for
the norm squared. The product is strictly positive at
$w=iv$ since diagonal factors are positive and reversed
pairs are conjugates. It suffices to prove negativity of
$$
             F(w)=n(w)+U^8 m(w)/10000 .
$$
All three functions are even, by reality on the imaginary
axis and real Taylor coefficients.

For a simple analytic bound work on $|w|\le1/5$.
Then $|p-1|<0.087$, $|a|<1.11$, $|c|<0.45$,
$|U|<0.93$, $|d|<0.71$ and $|l^2-1|<0.14$.
All radicals have analytic branches there by the binomial
series (for $a^2$ use $a^2-1=-w^2p$).
Thus $|T|<1.27$, $|L_\pm|<1.3$, $|A_\pm|<1.11$,
$|\tau|<1.06$ and the rows obey
$|Z|,|W|<2$, $|H|<4$. The absolute value of the multiplier
of each norm term is below 200 by $|f|<4$ and
$|E_1|+|E_2|<9$. Hence
$$
             |F|<49\cdot4^2\cdot201\cdot25^{48}<10^{74}.
$$

The [exact rational series](weak.py) give first powers 134
and 126 in $n,m$, and $[w^{134}]n/(4^8[w^{126}]m)=-81/131072$.
For the sign, take $M=560$, $V=3/40$ and $y=(v/V)^2$.
In $F(iv)/v^{134}$ the terms below order $M$ of the original
series become a degree-212 polynomial $\sum a_i y^i$.
For degree $d_*=212$ its Bernstein coefficients are
$$
 \sum_{i=0}^j a_i
 \binom{d_*-i}{j-i}\bigg/\binom{d_*}{j},
       \qquad 0\le j\le d_* .
$$
Their maximum is below $-2\cdot10^{22}$. By Cauchy's
estimate the divided tail is at most
$10^{74}(5V)^M/[(1-5V)V^{134}]<3\cdot10^{-14}$.
The Bernstein basis is nonnegative and sums to one.
This proves strict negativity, which also ensures that
the trial vector is nonzero.

Run `python3 weak.py` with [python-flint](requirements.txt).
[Output](weak.txt), a few seconds. Codex GPT-6, 2026-12-19.
No independent review.
