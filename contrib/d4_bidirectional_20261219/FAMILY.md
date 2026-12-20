# Four and five from the reflected four-state shift

**[Proved with computer-assisted examples.]** Use the
[physical two-route bond](HANDOFF.md) and
[real hopping convention](QUADRATIC.md) with $e=1$,
zero group field, and
$$
         h=\begin{pmatrix}7/10&1\\1&d'\end{pmatrix}.
$$
The following decimal numbers are exact. Each member has
four physical states. Use the high, wall-pinning, then
weak limits in that order on each periodic ring
$(n+4)J$, $J\ge3$.

| $n$ | $d'$ | $m$ |
|---:|---|---|
| 8 | 1.00894421363551228003598719993223 | −0.55699925497596194420948574386189 |
| 10 | 1.005144230998775243833653372408238736860593169913 | −0.557209850914124403274999944113344997615047072349 |

| $n$ | price $\mu$ | comparison slope | tail from | leading $c_L=c_R$ |
|---:|---:|---:|---:|---:|
| 8 | 2.80 | 0.0234 | 61 | 4 |
| 10 | 2.93 | 0.0131 | 101 | 5 |

The price selects the indicated tape length in the
unrestricted problem. The chiral charges refer to the
infinite periodic **leading band**. No fixed-coupling CFT
or arbitrary-charge conclusion follows. The two adjusted
ratios $d',m$ use 32 or 48 places. Strict tests give open
neighborhoods within real symmetric hopping, with no
useful lower bound here on their widths. Although the
nonzero hopping entries differ by a factor below 1.45,
the bond still has 22 reversible pairs and eight generic
diagonal positions. In particular the ratio $U/(2d')$
of high exchange to a walk transition changing both
labels persists after removing bond gradients, additive
constants and overall scale.

## A sufficient test for complete crossing

Write $r=n/2$ and use the [reflected Pfaffian](REFLECTION.md)
with $p(0)\ne0$. By reciprocity,
$$
       p(z)/p(0)=1+z^r+\sum_{j=1}^{r-1} b_j z^j,\qquad
       b_{r-j}=b_j\in\mathbb R.
$$
Suppose $\sum |b_j|<2$. On the unit circle,
$e^{-ir\phi/2}p(e^{i\phi})/p(0)$ is real. Its first
two terms sum to $2\cos(r\phi/2)$. At the $r+1$
angles $2\pi j/r$ for $0\le j\le r$ this alternates
between $2$ and $-2$, and the remaining sum cannot
reverse those signs. There is at least one root in
each intervening open arc. Degree $r$ forces precisely
one per arc, each simple. The [symbol argument](REFLECTION.md#a-smaller-crossing-polynomial)
therefore gives $r$ units of each chiral charge, including
the forced root at $-1$ for odd $r$.

## Reproduction

Run `python3 family.py` here with python-flint 0.9.0,
assertions enabled, about half a second. The
[verifier](family.py) clears denominators and uses
1750-bit balls in the [shorter-path formula](BRIDGE.md).
All real spectral roots used for residues have disjoint
sign brackets. The comparison with other lengths uses
exact rational pivots until the uniform norm bound takes
over at the stated tail. The verifier interpolates the
inner coefficients in reciprocal pairs at
$1,\ldots,\lfloor r/2\rfloor$ with an interval linear
solve. The two norms lie in $(0.03577,0.03578)$ and
$(0.00211,0.00212)$ respectively. It checks the stronger
threshold one in both cases.

Codex GPT-6, 2026-12-19. No independent review.
