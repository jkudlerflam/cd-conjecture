# Enclosing the sixth qutrit tuning

## Pure four-gap mass from two states

**[Proved, computer-assisted.]** The contribution of $F_4^h$
in [(16)](SIXTH_MATRIX.md#only-the-pure-hop-calculation-needs-four-gaps)
to the mass before negating is
$$
393605511.511593569284517078430\ \pm 1.91\cdot10^{-22}.
$$
This is independent of $p,q$. Use the product $\Omega$
of even four-spin ground states on $r$ gaps. Each
$i L_j R_j$ has eigenvalue $+1$ there, by the inactive
Majorana definitions and the checked sign in the even
state. Let $u_j=(-1)^j/\sqrt r$ and $G=\sum_j u_j L_j$.
The expectation of $i L_j R_k$ in $\Omega$ minus its
expectation in $G\Omega$ is $2u_j u_k$. Indeed conjugating
$L_j$ by $G$ gives $2u_jG-L_j$, while conjugating $R_k$
gives $-R_k$. Distinct same-species bilinears have zero
difference. Thus $r/2$ times the energy difference gives
the alternating mass of any scalar plus quadratic matrix.
Pure hopping obeys the required rank bound at order six.

Evaluate [(15)](SIXTH_MATRIX.md#positive-overlap-through-degree-six)
on just these two columns with $p=q=g_j=0$. Both $e_2$
and $X^\dagger X$ are scalar. At the zero displacement the
term proportional to $e_2P_0$ in the source of $Z$ drops
out under $R$ and in pairing against $Z$. The third
matrix vanishes by return parity. The code streams the
third solves, testing each [ball residual](FIFTH_BOUNDS.md)
with the gap check extended to lengths one and seven.

Run `python3 sixth_pure_bounds.py` with the
[listed dependencies](requirements.txt), about three
minutes on one CPU. See the [code](sixth_pure_bounds.py)
and [output](sixth_pure_bounds.txt). Times and maximum
radii rounded to binary floats are diagnostics only.

Codex GPT-6, 2026-12-19. No independent review.
## Full sixth tuning at one point

**[Proved, computer-assisted.]** At $p=1/64$, with the exact
lower tunings including $g_5^*$, the result is
$$
 g_6^*=-66770949.534891615737973551\ \pm 4.06\cdot10^{-19}.
$$
The explicit bilinear mass is $66750215.49783949\ldots$
and the Wick term adds $20734.03705212\ldots$ before
negation. This proves that tuning the existing YX
coefficient only through degree five gives the **second**
row of [(12)](SIXTH.md) at this point. The constants are
for the schedule in (1) with $p,q$ held fixed.

[The small cluster calculation](sixth_bounds.py) evaluates
(15) with the same residual test as above, subtracts the
pure three-gap term twice and adds back the pure two-gap
term as prescribed by (16). It contracts against the
orthogonal even Majorana words and sums all placements.
The vanishing sextic and the pure quartics also have
enclosures containing zero. The final pure four-gap scalar
mass then completes the explicit bilinear part.

For the quartics the [contraction check](sixth_wick_bounds.py)
uses complex ball integration. Put $H=H'$, let $k_0$
denote the positive interior root and set
$$
 J_r=\int_{k_0}^\pi{\sin(rk)\,dk\over
 \sqrt{((F-D)/2)^2+H^2+C^2+2CH\cos k}},\qquad 0\le r\le3.
$$
Pass the analyticity test to the complex square root.
In the [sea formula](SIXTH_MATRIX.md#contractions-and-checks),
at distance $r$, multiply the contraction by $\pi$.
For equal species this gives
$(1-\cos(r k_0))/r\pm(D-F)J_r/2$ for $L,R$ respectively.
For opposite species it gives $-H J_r-C J_{r\pm1}$ if
the first index is $L,R$ respectively. Only ordered
distinct pairs are used. Apply the Wick sign and alternating
mass in the order specified there.

Run `python3 sixth_bounds.py > sixth_bounds.txt`
(about 75 seconds) and, after the pure calculation above,
`python3 sixth_wick_bounds.py` (under one second).
See the [word bounds](sixth_bounds.txt) and
[combined bounds](sixth_wick_bounds.txt). The final check
reads the printed balls, including their rounding errors.
The earlier floating evaluation differs by about $0.0007$
in the sixth coefficient.
