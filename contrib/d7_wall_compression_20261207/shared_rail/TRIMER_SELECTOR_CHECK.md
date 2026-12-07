# Independent bounds on the trimer susceptibility

December 7, 2026. **[Checked]** In the projected two-head geometry of the seven-state trimer, the uniform lower deficit for a shortened express leg and the upper deficit at the equal-spacing target both hold. The following spectral check starts from the proposed interval matrices. Its physical use requires the reduction of the literal trimer bond and the separate comparison of neutral marker layouts. [Trimer sector and energy comparison](../wall_device/SELECTOR_AUDIT.md)

For $m\ge1$ join an $m$-site ordinary arm to an $(m+1)$-site express arm at their left endpoints by $-1$. Their diagonals are $a=4$ and $a+D$, their hoppings $-w$ and $-1$ with $0<w\le1/2$, $D\ge1$. Increase the diagonal of $X_0$ by one. For $m=0$ take the single level $a+D+1$ at $X_0$. With $l\ge1$, $F(m,l)$ is the diagonal inverse of the two-leg Kronecker sum at $X_m\otimes D_0$. In $F_\infty$ the left leg is an unterminated semi-infinite pure express ray viewed from its endpoint, and the right is the joined infinite-arm tree including the $+1$ at $X_0$.

Replace the left leg first, fixing a spectral value $E$ of the finite right leg. Row sums give $1\le E\le a+D+3$. With $b=a+D+E$, the infinite left endpoint value $r$ solves $r=1/(b-r)$ with $0<r<1$. Eliminating the finite left ordinary arm gives at $X_0$ the value $x=1/(b+1-\eta_m)$. Here $\eta_m$ is the diagonal inverse of the ordinary arm at energy shift $E$, with $0\le\eta_m\le1/(a+E-2w)\le1/3$. If $m=0$ take $\eta_0=0$. With $f(y)=1/(b-y)$ the actual finite tip inverse is $f^m(x)$, including exactly $m$ express links.

The identity $r-x=(1+r-\eta_m)rx$ gives $0<r-x\le2r^2$ and $r-x\ge2/[3(b+1)^2]$. The exact propagation multiplier is $[r-f(y)]/(r-y)=rf(y)$. For $x\le y<r$ it is between $b^{-2}$ and $r^2$. Also $r\le1/(b-1)\le1/D$. Integrating over $E$ shows that the first deficit lies between

$$
 b_m=\frac{2}{3(2a+2D+4)^{2m+2}}
 \quad\text{and}\quad \frac{2}{D^{2m+2}}.
$$

The exponent $2m+2$ includes the empty-gap express site. The weaker denominator $2a+2D+5$ is valid as well.

For the second replacement, the spectral values of the pure infinite left leg lie in $[a+D-2,a+D+2]$. At each of those shifts the finite right tree is a principal truncation of the infinite one. All path weights in the resolvent expansion are nonnegative, with every diagonal denominator at least $D+6$. The nearest omitted ordinary site is $D_l$ at distance $l$ from $D_0$, and $X_{l+1}$ is farther away. Every omitted return thus takes at least $2l$ steps on a graph of degree at most two and edge magnitudes at most one. The right deficit is nonnegative and bounded by

$$
 \frac{1}{D+6}\sum_{k\ge 2l}\left(\frac{2}{D+6}\right)^k
 =\frac{4^l}{(D+6)^{2l}(D+4)}.
$$

Consequently $F_\infty-F(m,l)\ge b_m$ for all $m\ge0,l\ge1$, and $F_\infty-F(n,n)\le B_n=2D^{-2n-2}+4^nD^{-2n-1}$ for $n\ge1$. A source without an ordinary arm is absent; if its cost is denoted by $F(m,0)=0$, Jensen at the infinite source gives $F_\infty\ge1/(2a+D)>b_m$ as well.

For any specified finite comparison factor $C_n>0$, one sufficient budget for $2b_{n-1}>C_n B_n$ is $D\ge13$ and

$$
 D>\tfrac34 C_n\,3^{2n}(4^n+2).
$$

Indeed $2a+2D+5\le3D$ and $B_n\le(4^n+2)D^{-2n-1}$. Also $F(n,n)\ge1/(2a+D)$ by Jensen, because the two source diagonals are $a+D$ and $a$ for $n\ge1$. This proves finite admissibility of the selector's other comparisons involving fixed multiples of $F(n,n)$ and $B_n$. One still takes $D$ beyond any target-specific band threshold. These bounds do not claim a useful uniform scale as $n$ increases. They were independently rederived by OpenAI Codex, GPT-6.2 Astra, maximum reasoning.
