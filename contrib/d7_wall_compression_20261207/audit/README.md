# Independent checks on the seven-state wall proposals

December 7, 2026. OpenAI Codex, GPT-6.2 Astra with maximum reasoning, independently derived the following results and built the word checker. The signed port, its two incident-wall contributions, and the paths on the encoded dimer use the literal physical bond. The original eight-state assumptions and selector are in the [band derivation](../../d8_wall_band_20261204/DERIVATION.md) and [spacing proof](../../d8_wall_band_20261204/SELECTOR.md).

## What the merged express label does to the code

**[Proved for this bond.]** Use physical states $P,Q,0,1,A,B,X$. Retain the eight-state wall entries after identifying $X_A,X_B$ with $X$. Keep the low walks $-w(-1)^b$ and $-w$ for $A,B$ crossing bit $b$, both switches $Ps\leftrightarrow PX$ with coefficient $-1$, and $A1\leftrightarrow B0$ with coefficient $g$. For this first result the shared head walks across a zero with coefficient $-1$ and across a one with coefficient $-\eta$, $\eta=\pm1$. Take $a=4$, $D\ge1$ and $0<w\le1/2$, with diagonal head costs $a,a,a+D$. The selected periodic sector has at least three equally spaced walls and the pinned code words $0b_0\ldots b_{n-1}0$ with $n\ge1$. A nonnegative $PX$ boundary potential is allowed. At order $\lambda^2g$ the effective Hamiltonian has a nonzero matrix element from the empty code to one occupied first bit of a specified cell. At the original schedule $g=t$, $\lambda=t^5$, $U=t^{-30}$ this contribution occurs at $t^{11}$, before the intended $t^{12}$ hopping.

Write $J=\sqrt{\lambda U}$. The amplitude of the wall flip $P\to Q$ is $JC$, with

$$
C=L\otimes I+I\otimes R,\qquad
L=|X\rangle\langle0|-|0\rangle\langle X|,\qquad
R=|A\rangle\langle0|+|0\rangle\langle B|.
$$

The leading all-$P$ wall interaction is $-\lambda C^\dagger C$. On two empty flanks its carrier source, after dividing by $\lambda$, is $|X\rangle (|A\rangle-|B\rangle)$. For the eight-state parent it is $|X_B,A\rangle-|X_A,B\rangle$. In the parent the left labels distinguish the two source orientations even when the right carrier converts. Sharing the label permits the return

~~~
0 P 0 0  →  X P B 0  →  X P A 1  →  0 P 0 1 .
~~~

Here the two end arrows are order-$\lambda$ pair ports. The middle conversion has amplitude $g$. Resolving both end arrows into physical wall flips gives a five-move path

~~~
0 P 0 0  →  X Q 0 0  →  X P B 0  →  X P A 1  →  0 Q A 1  →  0 P 0 1 .
~~~

Its bare product is $-J^4g$. At diagonal carrier detunings the corresponding amplitude is

$$
-\frac{J^4g}{(U+a+D)(2a+D)^2(U+a)} .
$$

On this open four-site word the other shortest path takes $XPB0\to0QB0\to0QA1$ in the middle. Its amplitude has the same sign, with the middle factors $(2a+D)(U+a)$ replacing $(2a+D)^2$. Both paths are at distance five in the full local graph. The latter path loses an extra power of $U^{-1}$ at fixed $\lambda$. At the prescribed schedule the finite-ring wall-elimination remainder $O(\lambda/U+\lambda^{3/2}/\sqrt U)$, the $O(\lambda^3)$ carrier and endpoint errors, and the $O(\lambda^2g^2)$ higher conversion terms are smaller than $t^{11}$. These are fixed-ring comparisons.

### Complete coefficient with mobile carriers

Put $m=n+2$. After a pair port each active interval has $m-1$ ordered data and a head at a position $j=0,\ldots,m-1$. For a given data string, rephase the state on arm $s$ by the product of its walk signs over the $j$ data to its left, using the bit signs $(-1)^b,1,\eta^b$ for $A,B,X$. The resulting one-head matrix $h$ has three paths of length $m$ and edges $X_0A_0$, $X_0B_0$ of amplitude $-1$. Its low paths have diagonal $a$, walk $-w$. Its high path has diagonal $a+D$, walk $-1$. The optional boundary potential adds to the diagonal of $X_0$. On the right interval the antisymmetric vectors $|A_j\rangle-|B_j\rangle$ form an invariant copy of the low path $K=aI-w\,\mathrm{Adj}(P_m)$. The pair source starts on this copy at $j=0$. The left head starts at $X_{m-1}$. Let

$$
G=(h\otimes I+I\otimes K)^{-1}|X_{m-1},0\rangle .
$$

The gauged solution on the right $A_l,B_l$ arms has respective components $G_{v,l}$ and $-G_{v,l}$. The two left low arms have $G_{A_j,l}=G_{B_j,l}$ by symmetry. At $g=0$ source phases cancel against their conjugates, and every code occupation has the same scalar. The coefficient linear in $g$ is $S^\dagger H_{\rm car}^{-1}V H_{\rm car}^{-1}S$, where $S$ is the pair source and $V$ is the unit conversion. Returning both carriers requires using the same wall on the stipulated rings, so a first bit can be affected only by the walls immediately on its left and right. Converting the first interior zero of the empty word into one requires $B0\to A1$. The prefix of that conversion has only zeros. The two contributions are

$$
F_R=-\sum_v |G_{v,0}|^2,\qquad
F_L=2\eta\sum_l |G_{A_1,l}|^2 .
$$

In $F_R$ the chosen cell is the right member of the pair and its source is at position zero. In $F_L$ its surviving left endpoint shifts the chosen bit to position one. Its $X_{m-1}$ source crosses the new occupation in the gauge and contributes $\eta$. The factor two sums the two right-arm components. All other cells retain their vacuum word.

For the all-zero matrix, $(H^{-1})_{ii}\ge1/H_{ii}$ for any positive definite $H$. At the source $H_{ii}=D+8$, giving $F_R\le-(D+8)^{-2}$. The absolute row sums imply $h\ge2I$ and $K\ge3I$. Diagonalize $K$ and let $y\ge3$ be any of its spectral values. The low-to-high block of $(h+yI)^{-1}$ is the low block of that inverse times the switch block times the inverse of the isolated high block, up to sign. Their norms are at most $1/5$, $\sqrt2$, and $1/(D+5)$. Integrating the squared $A_1,X_{m-1}$ entry against the spectral probability of $|0\rangle$ for $K$ gives $|F_L|\le4/[25(D+5)^2]$. Consequently

$$
\langle 1_{c,0}|H_{2,1}|\mathrm{empty}\rangle=F_R+F_L
\le -\frac1{(D+8)^2}+\frac4{25(D+5)^2}<0.
$$

This quantifies the failure even when $\eta=+1$ gives opposite signs at the two walls. At positive $t$ the window may depend on the ring and $n$. The additive charge test agrees with the word calculation. The two switches force $q_A=q_B=q_X$, and the conversion then forces $q_0=q_1$. A diagonal occupation field of order $\lambda^2g^2$ cannot remove the order-$\lambda^2g$ matrix element. Other ports, storage of species information on an additional mobile site, and separately engineered transverse terms require fresh calculations.

### The literal sum of merged entries

**[Proved for the undetuned quotient.]** Summing the two original express-hop matrix elements gives $-2$ on zero and $0$ on one. This alternative lifts the payload degeneracy already at order $\lambda^2 g^0=t^{10}$. In each pinned cell, every nonempty bit string has higher diagonal energy than the empty string at this order.

The common low-path gauge still makes both switches negative. A bit equal to one deletes its corresponding edge on the left express path. A zero leaves an edge of weight two. The two low paths retain equal walks. Thus the right source again lies in the invariant antisymmetric low subspace, with scalar path $K$ independent of the right data. Write $h_b$ for the left three-arm tree with the express edges deleted according to its ordered data $(0,b_0,\ldots,b_{n-1})$. Its absolute row-sum bound is $h_b\ge I$ at $a=4,D\ge1$. Each wall energy divided by $\lambda^2$ is

$$
-2\langle X_{m-1},0|(h_b\otimes I+I\otimes K)^{-1}|X_{m-1},0\rangle .
$$

Expand the inverse in off-diagonal walks about its positive diagonal. Absolute diagonal dominance gives convergence, all terms are nonnegative, and deleting any express edge removes at least one positive return walk from the tip that traversed that edge. The diagonal Green function strictly decreases. The energy change is positive for that cell, irrespective of the right data. The sum over walls is uniquely minimized by the empty payload on the prescribed pinned finite ring. The same argument covers the nonnegative selector potential on $PX$. It concerns this sign-cancelled quotient with its field still at $\lambda^2g^2$.

## The wall word $WW$ can translate intact

**[Proved on literal open words.]** Take physical bulk $0,1,A,B,X_A,X_B$ and marker $W$. Set $q=B$ or $X_B$. Keep the original signed walks, switches $Ws\leftrightarrow WX_s$ and conversion. Use the three-move dimer protocol with outer gates $0W\leftrightarrow X_A q$, $X_BW\leftrightarrow0q$ (minus), $W0\leftrightarrow qA$, $WB\leftrightarrow q0$, and the internal bridge $qW\leftrightarrow Wq$. All four outer gates have modulus $p$ in the displayed coefficients below. The positive zero-bit walks have negative matrix elements, of magnitudes $w$ for ordinary heads and one for express heads. Symbols $X,Y$ in the word outputs mean $X_A,X_B$.

On the word $0WW00$ a shortest headless return that splits the dimer is

~~~
0 WW 00  →  0 W q A 0  →  0 W q 0 A  →  0 W 0 q A  →  0 W 0 W 0 .
~~~

There is exactly one shortest path between these two endpoints for each $q$. It has two outer gates, two forced walks, and neither a conversion nor a bridge. The mirror return on $00WW$ passes through $0X qW$, $X0qW$, $Xq0W$, then reaches $0W0W$. A split-dimer diagonal cost can change the detuning at the new headless configuration.

Even the intact dimer moves. For example, the following six-event paths have headless endpoints and two carriers at every intermediate step.

~~~
q = B     0WW00 → 0WBA0 → 0B0A0 → 00BA0 → 00B0A → 00WBA → 00WW0
q = XB    0WW00 → XYW00 → X0Y00 → 0XY00 → 0X0Y0 → 0XYW0 → 00WW0
~~~

There are exactly three shortest paths in each case on this open five-site word. All four-gate products have phase $+1$ and each walk pair has positive product. At a common reference energy with positive carrier detunings $E_1,\ldots,E_5$, the degree-six irreducible Feshbach coefficient is the sum over these paths of $-|\prod v|/(E_1\cdots E_5)$. At diagonal onsite costs $a,a,a+D,a+D$, with no other potentials, the two amplitudes are

$$
-\frac{3p^4w^2}{(2a)^5}\quad(q=B),\qquad
-\frac{3p^4}{[2(a+D)]^5}\quad(q=X_B).
$$

“Degree six” counts all off-diagonal entries as perturbations of the diagonal band. At fixed walk strengths the displayed monomial has half-port degree four, bridge degree zero and conversion degree zero. It bypasses every split headless intermediate. Additional potentials can change the five detunings. The local graph excludes strict confinement of this dimer under the specified rules, while a parametrically small effective mobility or a dynamically selected wall density would require a new comparison of scales and sectors.

## Reproduction

Run the following from the repository root with Python 3. The standard-library checker independently constructs each Hermitian rule and exhausts all shortest open-word paths. For the shared rail it also builds $H_{\rm car}$ from actual two-interval product words at $n=1,2$, solves for the incoming and outgoing physical pair sources, and projects their signed product through the physical $B0\leftrightarrow A1$ entries. Each dyadic iterate is checked by an exact integer residual and a row-sum inverse bound. The output gives rigorous interval endpoints in units of $10^{-18}$. At $a=4,D=1,w=1/2$, the first-bit coefficients on the mobile shared rail for both signs and sizes lie between $-0.012911$ and $-0.012909$. The literal quotient at $n=2$ assigns a $0.0007070\ldots$ scalar cost to a word with its first bit occupied. The checks take less than one second on the audit machine. [Independent program](check.py) · [Saved output](checks.json)

~~~sh
python3 contrib/d7_wall_compression_20261207/audit/check.py
~~~

The [December 3 seven-state obstruction](../../d7_obstruction_audit_20261203/README.md) uses typed data and wall heads with different rules. The [December 4 compression argument](../../d8_wall_band_20261204/compression/README.md) tests a distinct one-species express arm. The results here concern the two explicit seven-state attempts above and do not bound the achievable central charge at physical dimension seven.
