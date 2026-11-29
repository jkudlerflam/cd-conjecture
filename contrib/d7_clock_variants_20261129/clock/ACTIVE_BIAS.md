# Positive active-clock profiles preserve the low-walk parity count

2026-11-29. **[Proved for the leading full-Fock coefficient and independently
checked by another AI agent.]** Give the two charged heads the same real
path Hamiltonian. Its site energies may be positive and unequal, and its
edge magnitudes may also vary. For every fixed payload length and every
fixed, nonzero choice of the conversion vector $(r,\ell)$, sufficiently
weak common active walking still gives **zero simple Fermi points at even
length and exactly two at odd length**. At even length the symbol is
invertible everywhere. Only when the neutral and the two charged paths
come from a single translation-invariant physical bond does this scalar
statement apply to that microscopic model. A four-projector active
endpoint bias supplies such a bond explicitly below.

Use the balanced signed ports, two-sided parity-gauged conversion, zero
weak payload background and orthonormal code of
[LOW_WALK.md](LOW_WALK.md). The former proof used reflection to identify
the two lists of filters. Here their mixed moment determinants give the
same rank result for different endpoint profiles.

## A seven-state realization with an active endpoint bias

Take the ten-support off-diagonal table of [LOW_WALK.md](LOW_WALK.md) and
add the one real nearest-neighbour coupling

$$
B=\beta (P_{L_0}+P_{L_1})\otimes(P_A+P_B).
$$

It has four literal two-site diagonal matrix units. The term preserves
every boundary, the charge, head number and the count of forbidden pairs.
In a legal charged cell the predecessor of the head is an $L$ precisely
when $j>0$. At $j=0$ its predecessor is the terminal letter of the
previous cell, which is $R_0,R_1,W,A$ or $B$. The predecessor can be
another head. All five possibilities give the same zero matrix element.
The vacuum head receives zero at every position. Thus the exact active
projection is

$$
B_{\rm act}=\beta I-\beta|0\rangle\langle0|,\qquad
a_0=\Delta-e_v,\quad a_{j>0}=\Delta-e_v+\beta .
$$

Equivalently the physical ring sum of $B$ is an onsite active-head
shift plus an attractive left endpoint term when $\beta>0$. Absorbing the
shift into $\Delta$ exposes the bias using four additional basis
projectors. It changes a physical matrix element and cannot be discarded
as a telescoping bond or a rephasing. Both charged species still see
the same real carrier. Reversal symmetry of that carrier is broken at
$\beta\ne0$ and $n\ge1$. The full-Fock cross term and the balanced-port
onsite cancellation therefore retain exactly the derivation of (1)–(2)
in [LOW_WALK.md](LOW_WALK.md).

For the ordinary neutral path with $w\le t_W$, positive $\beta$ adds a
positive charged-sector operator and leaves every vacuum cell unchanged.
The zero-port condition $\Delta>|g|(|r|+|\ell|)$ and the previous
flat-vacuum length selector are still sufficient. At either sign of
$\beta$, the stronger condition
$\Delta+\min(0,\beta)>|g|(|r|+|\ell|)$ suffices by a one-cell energy
comparison. The statement below about arbitrary positive profiles
concerns the finite coefficient. Other microscopic implementations need
their own selector.

## The endpoint convolution minors

Fix $n$. Let

$$
H=D-wP,\quad D=\operatorname{diag}(a_0,\ldots,a_n),\quad a_j>0,\quad
P_{j,j+1}=P_{j+1,j}=b_j>0,
$$

with the other entries of $P$ zero. All $a_j,b_j$ and the ratio of
the two conversion weights are fixed as $w$ tends to zero. Energies
below are in one fixed unit. In a translation-invariant microscopic
model these quantities are induced by actual local operators at the
chosen $n$. Positive, arbitrarily assigned arrays are permitted in the
scalar lemma without asserting their microscopic realizability.

Let $e$ be either endpoint, $y$ a site at distance $d$ from it, and
$e_0=e,\ldots,e_d=y$ the unique shortest path. The Laplace transform of
the return filter at $y$ is

$$
\mathcal L F_y^e(z)=[(z+H)^{-1}_{ey}]^2 .
$$

Indeed $(z+H)^{-1}$ is the Laplace transform of $\exp(-Ht)$, and the
return filter is a convolution of two equal real entries of this
matrix exponential. Expanding in $w$, the first nonzero term follows
the shortest path in each factor. Each further path between these
two sites uses an even number of additional edges. Thus

$$
F_y^e(t)=w^{2d}\big[\phi_d^e(t)+O(w^2)\big],\qquad
\mathcal L\phi_d^e(z)=
\left(\prod_{h=0}^{d-1} b_{\min(e_h,e_{h+1})}^2\right)
\prod_{h=0}^d(z+a_{e_h})^{-2}.                                      \tag{1}
$$

The time-domain expansion is stated at fixed $t$. Products of two such
filters integrated over $t$ have a convergent Taylor expansion for
small $w$. One justification is the analytic finite pair-clock inverse
in equation (1) of [LOW_WALK.md](LOW_WALK.md). Alternatively, the
powers in the Duhamel series at order $p$ are bounded by multiples of
$e^{-a_{\min}t}(\lVert P\rVert\,t)^p/p!$. At
$|w|\lVert P\rVert<a_{\min}/2$ the series and the needed convolutions
are integrable after multiplication. The mixed leading coefficient is
therefore the integral of the two first terms in (1).

We prove strict positivity for all minors needed here, including the
shifted one-sided cases. For any real rates $\alpha_0,\ldots,\alpha_K$,
write $h_k^{(a)}(t)$ for the convolution of the exponentials with rates
$\alpha_a,\ldots,\alpha_{a+k}$ on $t\ge0$. Define
$u_k^{(a)}(t)=e^{\alpha_a t}h_k^{(a)}(t)$. The exact recursion is

$$
u_0^{(a)}(t)=1,\qquad
u_k^{(a)}(t)=\int_0^t e^{(\alpha_a-\alpha_{a+1})s}
                            u_{k-1}^{(a+1)}(s)\,ds,\quad k\ge1.       \tag{2}
$$

For $0\le k_1<\cdots<k_p$, $0<t_1<\cdots<t_p$ and enough rates,

$$
\det\big[u_{k_i}^{(a)}(t_j)\big]_{i,j=1}^{p}>0 .                    \tag{3}
$$

For a proof, replace column $j$ by its difference from column $j-1$,
in decreasing order $j=p,p-1,\ldots,2$ so the preceding column stays
original. If $k_1>0$, multilinearity and (2) express the result as an
integral of
$\det[u_{k_i-1}^{(a+1)}(s_j)]\prod_j e^{(\alpha_a-\alpha_{a+1})s_j}$
over

$$
0<s_1<t_1<s_2<t_2<\cdots<s_p<t_p .
$$

The integrand is strictly positive by induction. If $k_1=0$, the first
row after differencing is $(1,0,\ldots,0)$. Expand in that row, then
apply (2) and multilinearity to the rows $i=2,\ldots,p$ and intervals
$(t_{j-1},t_j)$ for $j=2,\ldots,p$. This yields a smaller strictly
positive determinant integrated against positive weights. The case
$p=1,k_1=0$ is one. These reductions decrease $p+\sum_i k_i$. They
prove (3) for arbitrary selected, possibly nonconsecutive, indices.
Multiplying columns by the positive factors $e^{-\alpha_a t_j}$ gives
the same sign for the original convolutions $h$.

For each endpoint, use the ordered rate sequence
$a_{e_0},a_{e_0},a_{e_1},a_{e_1},\ldots$. The filter $\phi_d^e$
is a positive edge factor times $h_{2d+1}^{(0)}$. The case $d=0$
is included, giving exactly $t e^{-a_e t}$. The left and right lists
can have different rates. By (3), for any strictly increasing distances
$d_i$ and $e_i$, the matrix

$$
A_{ij}=\int_0^\infty \phi_{d_i}^n(t)\phi_{e_j}^0(t)\,dt
$$

has strictly positive determinant. To see this directly, expand the
determinant by permutations, use Fubini, and symmetrize the independent
times. The resulting integral over $0<t_1<\cdots<t_p$ is the
product of $\det[\phi_{d_i}^n(t_j)]$ and
$\det[\phi_{e_i}^0(t_j)]$. Both are positive everywhere in this
domain by (3), and all integrals converge since the rates are positive.

## Consequence for the physical symbol

In formula (4) of [LOW_WALK.md](LOW_WALK.md) use $x=w^2$,
replace the factorial moment $M_{uv}$ by
$\int \phi_{u+b}^n(t)\phi_{v+d}^0(t)\,dt$, and omit the old
factor $(2a)^{-3}$ from $c$. The index shifts $b,d$ depend only on
which conversion weights vanish, exactly as in that formula. The
left row distance is still $n-1-i$. The proof above makes each required
leading minor positive, even with unrelated rates at the two ends.
The half-cell pairing congruence, its uniformly invertible edge block
and the remaining odd center Schur complement now apply verbatim.
They give zero roots for even $n$ and two simple roots for odd $n$,
at all sufficiently small $w>0$ for these fixed data.

At fixed $n$ the positive minors and their ratios are continuous in
the rates and positive edge weights. The result persists uniformly over
compact subsets with these quantities bounded away from zero and with
either a fixed one-sided conversion choice or both conversion moduli
bounded away from zero. The threshold can depend on the compact set
and on $n$. In particular, sending an active cost to zero along with $w$,
or tuning $\ell/r$ to cancel an edge minor, has different hypotheses.
The actual endpoint example has one physical $\Delta$ and $\beta$
held fixed on all ring sizes and competitor lengths. Its induced
relative mass at a different cell length uses that length's vacuum
energy. It need not match the target-cell relative mass.

## Exact finite check

Take the ordinary neutral walk $t_W=1$, $a_0=2$, additional cost
$\beta=1/2$, $w=1/4$, $r=1$, $\ell=1/2+i$, balanced ports, and zero
background. On a target $n$ this sets $\Delta=2-2\cos[\pi/(n+2)]$.
The remaining active diagonal entries are $5/2$. The two conversion
moduli have ratio $\sqrt{5}/2$ and the neutral and active walks have
ratio four. The full microscopic coefficient ratio also depends on
$g,\lambda,\nu,\Delta,K$. The full two-cell
resolvent and exact tangent-polynomial Sturm counts give

| $n$ | Variations at $-\infty$ | At $+\infty$ | Simple roots |
|---:|---:|---:|---:|
| 3 | 4 | 2 | 2 |
| 4 | 4 | 4 | 0 |

Both polynomials are square-free and the projective $k=\pi$ value is
nonzero. The shortest-filter recurrence also gives the first three
leading mixed minors exactly as $16/729$, $68096/14946778125$, and
$583251968/63844929217529296875$ at these sizes. An exhaustive check
of 1,935 physical bit-word and preceding-terminal contexts for
$0\le n\le4$ reproduces the left endpoint projection.
The code and output are [check_bias.py](check_bias.py) and
[check_bias.json](check_bias.json).

These are statements about the selected-sector leading coefficient
and the specified zero-port selector. The nonzero-port ground
sector, many-cell matching and interacting infrared theory are
open. The proof and finite check were written by OpenAI Codex
agent /root/d7clock and the determinant argument was independently
checked by /root/d7audit, both GPT-6.2 Astra with max reasoning.
