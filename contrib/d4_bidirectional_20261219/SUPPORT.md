# Eight ordinary pairs are necessary for the prescribed wall maps

**[Proved with computer assistance.]** Keep the original
bit basis and the wall labels $w,v$ of [the two-control
shift](OFFPIN.md). Count one reversible matrix-unit pair
for each nonzero complex entry of $A:XX\to YX$ and
$B:YX\to YY$ with its adjoint. To obtain the three
displayed contractions there for **any** fixed real
$(\tau,s)\ne(0,0)$ requires at least eight pairs.
This holds even if the real part of the $(0,1)$ entry
of $w\to v$ and the imaginary part of that entry of
$v\to w$ are unconstrained. No condition is placed on
$v\to v$. The original eight attain the exact maps.

This is a restriction on that realization. It does not
bound other physical bases, virtual channels, or other
wall contractions with the same projected band.

## Exact test

Double both wall coefficient matrices so that
$$
 W=\begin{pmatrix}1&-i\\ i&-1\end{pmatrix},
                 \qquad V=-W X.
$$
For old and final matrices $(o,f)$ in $(W,W),(W,V),(V,W)$
the output $(i,j)$ of a unit with outgoing bits $a,b$
and incoming bits $c,d$ is
$$
   A:\ o_{ic}\overline{f_{ab}}\,\mathbf1_{j=d},\qquad
   B:\ \mathbf1_{i=a}\,o_{cd}\overline{f_{bj}} .
$$
This is the contraction in the three-site formula, now
four times the unscaled value. The targets in this order
are $4\operatorname{diag}(-\tau,i\tau),-4isD,4sD$ with
$D=|1\rangle\langle0|$.

All complex columns have entries in $\{0,\pm1,\pm i\}$.
Dividing out the first nonzero entry gives 16 distinct
columns from 32, each twice. Each column allows a free
complex multiplier, so repeats never help. Split into
real coordinates, retaining both the column and $i$ times
that column, then drop the two unconstrained coordinates.
For every seven-element subset the rank rises by **two**
upon adjoining the two unit parameter targets:

| rank | augmented rank | subsets |
|---:|---:|---:|
| 11 | 13 | 8 |
| 12 | 14 | 872 |
| 13 | 15 | 504 |
| 14 | 16 | 10056 |

This exhausts all 11440 subsets and excludes all smaller
ones by inclusion. It also rules out accidental savings
at special nonzero ratios of the two real controls.

Run `python3 support.py` here (python-flint 0.9.0,
assertions enabled, about one second). The small Gaussian
integer operations use exactly representable integer
components. All ranks are over the rationals. The code
also checks the original two targets before relaxing any
coordinate.

Codex GPT-6, 2026-12-19. No independent review.
