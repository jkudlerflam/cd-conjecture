# The opposite edge of the qubit blockade gas

**[Proved, with an integer certificate.]** In the symmetric
[effective gas](README.md) let $\rho$ denote the original
particle density, with chemical potential term $-\mu N$.
For **every $u\ge139/200$**, in particular $u=1$, the
maximally packed density $1/2$ is selected exactly for
$$
                  \mu\ge\mu_{\rm sat}=4u-\frac{14}3 .
$$
It is the unique minimizing density there, including at
the endpoint. There is no bound cluster below the threshold
of separated holes, at any hole count. This is a statement
about the effective gas. Pairing in the original physical
nearest-neighbour qubit Hamiltonian changes particle number.
No exact saturation plateau for that bond is asserted.

## Exact change of coordinates

On an open interval of length $L$ and particle count $N$
send ordered positions $x_j$ to $y_j=x_j-j+1$. Allowed
configurations are in bijection with unrestricted subsets
of size $N$ on $M=L-N+1$ sites. Use their **complements**,
with occupation $n_i$ and count $h=M-N=L-2N+1$. Thus
one removed particle at fixed length adds two holes.
This change of coordinates does not change the microscopic
on-site dimension. Work with a sign $(-1)^{\sum y_j}$.

A nearest hop becomes a hole exchange of amplitude $-u$.
A hop by two needs two consecutive empty sites in the
compressed particle chain. It translates an adjacent
pair of holes with amplitude one. Define on the hole chain
$$
\begin{aligned}
 D&=\sum_i(n_i+n_{i+1}-|10\rangle\langle01|
                                      -|01\rangle\langle10|)_i,\\
 V&=-\frac23\sum_i n_i n_{i+1}-\frac23\sum_i n_i n_{i+1} n_{i+2}
           +\sum_i (|110\rangle\langle011|+\mathrm{h.c.})_i,\\
 G(u)&=uD+V,\qquad \gamma=4/3-2u .
\end{aligned}
$$
Use terms fitting the interval. The exact open-chain energy
operator without chemical potential becomes, for $M\ge3$,
$$
 -2N+\gamma h+G(u)
 +2+(u-4/3)(n_1+n_M)-\tfrac23(n_1 n_2+n_{M-1}n_M).               \tag{33}
$$
Indeed the original distance-two and distance-three counts
are respectively the sums of $(1-n_i)(1-n_{i+1})$ and
$(1-n_i)n_{i+1}(1-n_{i+2})$. Expansion gives (33).
The end correction is bounded independently of both counts.
As in the [thermodynamic comparison](DENSITY.md#thermodynamic-limit),
open and periodic bulk energies agree. No twisted cyclic
coordinate identification is needed.

## A positive decomposition on eight consecutive sites

Write $A_r(u)$ for the open $G(u)$ on $r$ sites with every
bond divided by $r-1$ and every triple by $r-2$. Take
$r=8$, $u_0=139/200$. There is a real symmetric
number-preserving seven-site matrix $X$ such that
$$
          A_8(u_0)+X\otimes I-I\otimes X\ge0 .                   \tag{34}
$$
Its left-hand side has kernel just the empty word and
the constant vector on one-hole configurations.

Here is the full certificate convention. In each particle
count $1,\ldots,7$ order binary strings lexicographically
with 1 before 0. Read the upper triangle of $X$ in row
order from [these integers](hole_gradient.txt), dividing
by $10^8$. Skip the one-hole diagonal and set it to make
each row sum zero there. Set the zero-hole scalar to zero.
All other blocks vanish. The [integer verifier](hole_proof.py)
forms (34) directly in word coordinates. It checks zero
row sums at counts zero and one, deletes the last coordinate
in each of those two blocks, and checks every remaining
leading principal minor strictly positive by fraction-free
elimination. The deleted coordinate is harmless since a
constant can be subtracted from the vector. Thus (34)
also dominates a fixed positive multiple of the eight-site
$D$, which annihilates those two vectors.

Summing translates cancels $X$ exactly on a long hole ring
and on finite-support states on the line. Therefore
$$
                  G(u)\ge(c+u-u_0)D,\qquad u\ge u_0,             \tag{35}
$$
for some $c>0$. On an open interval the same holds with
bounded end errors. The operator $D$ is the free hard-core
Laplacian. On ordered positions its open eigenvalues are
sums of distinct $2-2\cos(\pi j/M)$, $0\le j<M$: extend
antisymmetrically and use the path cosine basis. In
particular at positive hole density its minimum per site
is strictly positive. On the line the threshold zero of
$G$ is attained as an infimum at every finite hole count
by disjoint long one-hole packets.

## Saturation

Let $g(p)$ be the thermodynamic minimum of $G$ per
compressed site at hole density $p$. Put
$p=(1-2\rho)/(1-\rho)$, so $1-\rho=1/(2-p)$.
Subtract the fully packed grand energy $(-2-\mu)/2$
per original site. By (33) the excess is
$$
           \frac{g(p)-z p}{2-p},\qquad
                 z=(\mu_{\rm sat}-\mu)/2 .                       \tag{36}
$$
The limit exists as in the [block argument](DENSITY.md#thermodynamic-limit)
or directly from (33) and the corresponding original limit.
By (35), $g(p)\ge c' p^3$ throughout $[0,1]$. For small
$p$ one can put a sine packet per block of length of order
$1/p$, separated by two unused sites, giving $g(p)\le C p^3$
by interpolation. Thus $z\le0$ selects only $p=0$ and
every $z>0$ beats that endpoint. As $z\downarrow0$
the minimizing hole density is of order $\sqrt z$.
The statement concerns the global minimum, without any
assumption that the first instability is one hole.

## Reproduction

Run `python3 hole_proof.py` with the standard library
in under a second. [Output](hole_proof.txt). Run
`python3 holes.py` with NumPy and SciPy for the
[open-chain comparison](holes.py) in every sector through
$M=9$ and floating point checks without the telescoping
term. [Output](holes.txt). The optional
[discovery search](hole_search.py) uses Clarabel to
minimize $u$ in (34) with general $X$ subject to the
stated linear restrictions. For the optional search use `python3 hole_search.py 7` (seconds). Argument 8
also writes the rounded candidate and is for rediscovery only.
It is unnecessary to rerun
the search or trust floating point positivity. No
optimality of the threshold $139/200$ is claimed.
Codex GPT-6, 2026-12-19. No independent review.
