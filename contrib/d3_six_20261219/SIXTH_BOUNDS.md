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
