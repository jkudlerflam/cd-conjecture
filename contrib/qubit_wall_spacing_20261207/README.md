# A qubit chain whose selected cell gains a gapless mode

**Result.** One physical qubit per site suffices for a change from primitive period three and $c=1$ to primitive period four and $c=2$, with a single coupling varied in a one-site translation-invariant Hamiltonian. An internal domain wall has two possible positions in a three-site cell and three in a four-site cell. The same exchange rule makes these positions the states of a fundamental $SU(2)$ or $SU(3)$ antiferromagnetic chain, respectively. The central charge is per pure vacuum. The longest microscopic term acts on **ten consecutive qubits** (endpoint separation nine). The strictly nearest-neighbour case of the $c$–$d$ conjecture remains open.

![Cell words and their movable wall positions alongside the crossing of the two energy densities](wall_spacing.png)

Two further qubit examples answer different versions of the question.

| Change in primitive period | Virasoro $c$ per vacuum | What changes | Longest term |
| --- | --- | --- | --- |
| 3 → 4 | 1 → 2 | The falling wall gains a third possible position. | 10 consecutive qubits |
| 3 → 6 | 1/2 → 1 | One critical Ising chain becomes two independent Ising chains. | 14 consecutive qubits |
| 1 → 7 | 1 → 2 | A translation-invariant hard-rod liquid gives way to a cell with two independently mobile occupations. | 16 consecutive qubits |

The Ising example doubles the residual period and its single-vacuum entropy slope. The seven-site example starts with unbroken one-site translation. All three examples have finite microscopic range and explicitly engineered cell-dependent interactions. [Ising period doubling and entropy plot](DOUBLING.md) · [Ordering from an unbroken liquid](FROM_UNBROKEN.md)

## The microscopic Hamiltonian

Write the two physical states as 0 and 1. Let $D_j=|01\rangle\langle01|_{j,j+1}$ mark a rising domain wall. Between a marker at $j$ and the next marker at $j+p$, the physical word on $[j,j+p)$ must be

$$
w_{p,u}=0\,1^u\,0^{p-1-u},\qquad 1\le u\le p-1 .
$$

The falling wall lies immediately after the last 1, including at the junction with the next cell if $u=p-1$. For $p=3$ the words are $010,011$. For $p=4$ they are $0100,0110,0111$. Cell origins and words are determined by reading the qubit string.

For $1\le u<v\le p-1$ define the **unnormalized** vector on $2p+2$ sites

$$
|A_{p,uv}\rangle=
\bigl(|w_{p,u}w_{p,v}\rangle-|w_{p,v}w_{p,u}\rangle\bigr)\otimes|01\rangle .
$$

For $J>0$ the full Hamiltonian on a periodic qubit ring is

$$
H(\lambda)=\lambda\sum_jD_j
-J\sum_j\sum_{p\in\{3,4\}}\sum_{1\le u<v\le p-1}
      |A_{p,uv}\rangle\langle A_{p,uv}|_j .
$$

The subscript $j$ places the leftmost qubit at $j$. Every term is translated by one physical site. There is one wall-counting term, one exchange vector at $p=3$, and three at $p=4$. These are counts of word operators in the displayed basis. Only $\lambda/J$ is varied. On a ring $\sum_jD_j=(L-\sum_j Z_jZ_{j+1})/4$, so the tuning is an ordinary uniform Ising exchange up to a constant.

## Why the central charge increases

**[Proved reduction]** An exchange interchanges two internal wall positions between consecutive equal-length cells and preserves every $D_j$. In a sector tiled by cells of length $p$, the Hilbert space for each cell has $q=p-1$ states. The sum over $u<v$ on a pair is exactly $J(P-I)$ after multiplication by $-J$, where $P$ swaps the two cell states. Thus a uniform tiling gives the fundamental antiferromagnetic permutation chain on $L/p$ sites plus the constant $\lambda L/p$.

**[Read, exact chain identification]** The infrared theory of this permutation chain is $SU(q)_1$ with Virasoro central charge $q-1$. At $p=4$ the three internal states have two independent relative densities and the $SU(3)_1$ liquid has two gapless bosonic modes. Translation cycles the $p$ possible origins of the same chain. Its action gives three or four distinct ordered vacua and leaves the central charge of each fixed. Equivalently, for an interval of physical length $\ell$ aligned with complete cells, the sector entropy has leading term $(q-1)\log(\ell/p)/3$. The change in the coefficient is observable within one selected translation sector. [Sutherland’s Bethe solution](https://doi.org/10.1103/PhysRevB.12.3795) · [Continuum identification and entropy, Nataf and Mila](https://arxiv.org/pdf/1802.05482#page=15)

## Why the ground state chooses the larger cell

Let $\epsilon_q$ be the bulk energy per **cell** due to the exchange $J(P-I)$ on the uniform logical chain. The exact values are

$$
\epsilon_2=-2J\log2,\qquad
\epsilon_3=-J\left(\log3+\frac{\pi}{3\sqrt3}\right).
$$

A uniform spacing $p=3,4$ therefore has energy per **physical site** $e_p=(\lambda+\epsilon_{p-1})/p$. The period-two Néel strings cost $\lambda/2$ per physical site. Both constant strings have zero energy. [Bethe energies](https://doi.org/10.1103/PhysRevB.12.3795)

**[Proved sector comparison]** A mixed spacing pattern splits into open runs of equal three- or four-site cells. All other cells have only their wall energy $\lambda$. Let $O_q(m)$ be the open exchange ground energy of a run of $m$ cells. Average its ground state over uniform $SU(q)$ rotations and tile the infinite logical chain with independent copies. Each endpoint then has single-cell density matrix $I/q$. The bond between two copies has mean energy $J(1/q-1)$, since the swap on $I/q\otimes I/q$ has expectation $1/q$. The variational principle gives

$$
O_q(m)\ \ge\ m\epsilon_q+s_q,\qquad s_q=J(1-1/q)>0 .
$$

An inactive cell of length $p\ge2$ has $\lambda/p\ge\min(0,\lambda/2)$. Summing over the open runs and inactive cells bounds any mixed pattern from below. All four bulk bounds are attained by homogeneous sectors. The exact thermodynamic ground energy density is consequently

$$
e(\lambda)=\min\left(0,\ \lambda/2,\ e_3,\ e_4\right).
$$

The three-site liquid has lowest density for $2\epsilon_2<\lambda<\lambda_*$, and the four-site liquid for $\lambda_*<\lambda<-\epsilon_3$, where $\lambda_*=3\epsilon_3-4\epsilon_2=0.435541214\ldots J$. Crossing this value changes the wall density from $1/3$ to $1/4$. It is a first-order change between two critical phases. Finite rings can cross at a different field.

## Finite rings and symmetry breaking

**[Proved using the exact bulk exchange energies]** For every $L\ge84$ divisible by 12, the ground states at $\lambda=0$ lie entirely in the three period-three sectors. At $\lambda=J$ they lie entirely in the four period-four sectors. On these lengths the selected $SU(q)$ chain has a one-dimensional singlet ground space per origin. Measuring $D_j$ identifies the origin locally. Translation cycles the origins, and $T^p$ fixes each state as a ray. Momentum eigenstates may be formed from their exactly degenerate linear combinations. The counts refer to homogeneous phases obtained from compatible rings. [Finite-chain singlet theorem, Corollary 2](https://arxiv.org/pdf/cond-mat/0403587#page=3)

To see the finite-size margin, the periodic exchange energy $R_q(m)$ satisfies

$$
m\epsilon_q+s_q-2J\ \le\ R_q(m)\ \le\ (m-1)\epsilon_q .
$$

The lower bound cuts one bond of minimum eigenvalue $-2J$ and uses the open-run estimate. For the upper bound, take $m$ consecutive cells of a translation-invariant infinite ground state and close the chain. Its first $m-1$ bonds each have expectation $\epsilon_q$, and the closing bond is negative semidefinite. Let $e_*$ be the winning density and let $\Delta e=|e_4-e_3|$. The following entries are corrections to $Le_*$ in units of $J$.

| Trial state or competing sector | At $\lambda=0$ | At $\lambda=J$ |
| --- | ---: | ---: |
| Winning uniform sector, upper bound $\lvert\epsilon_{p-1}\rvert/J$ | 1.38630 | 1.70322 |
| Mixed active spacings, lower bound $(12\Delta e+s_2+s_3)/J$ | 1.60220 | 1.73112 |
| At least one active run and one inactive cell, lower bound $(\lambda-2e_*+J/2)/J$ | 1.42419 | 1.85160 |
| Uniform losing spacing, lower bound $[84\Delta e+s_{\rm loser}-2J]/J$ | 1.71545 | 2.45121 |

For the second row, $3n_3+4n_4=L$ forces at least twelve physical sites of the losing type, and two open runs give both surface terms. In the third row each inactive cell costs at least $\lambda-2e_*$ above its share of the winning density. Entirely inactive sectors have nonnegative energy at both fields. The bounds leave a positive cost to changing the marker pattern, alongside gapless excitations *inside* it.

## Arbitrarily many modes if the microscopic range can grow

**[Proved sector selection, read continuum identification]** For any integer $p\ge3$, retain only spacing $p$ in the exchange Hamiltonian and set $\lambda=0$. The model now has just the common energy scale $J$. There are $p-1$ possible wall positions in a cell, and the fundamental $SU(p-1)_1$ chain in a single vacuum has Virasoro $c=p-2$. This extends the geometric mechanism to an unbounded sequence at physical $d=2$. The exchange uses $\binom{p-1}{2}$ word vectors in the displayed basis and spans $2p+2$ consecutive qubits. Both its support and its number of word vectors grow with $p$. [Continuum identification](https://arxiv.org/pdf/1802.05482#page=15)

To prove selection, take $p\mid L$ with $L\ge2p+2$, set $q=p-1$ and write $m=L/p$. In any mixed pattern with some active cells, the total length of the inactive cells is a positive multiple of $p$. Thus there are at most $m-1$ active cells, split into at least one open run. The maximally mixed product state gives $\epsilon_q\le-s_q<0$, so the open-run bound puts its energy at least $(m-1)\epsilon_q+s_q$. The uniform periodic energy is at most $(m-1)\epsilon_q$ by the trial-state bound above. Entirely inactive strings cost zero. This proves a positive lower bound on the cost of changing the pattern even as $L$ grows at fixed $p$. When $q\mid m$, each of the $p$ origins has one singlet ground state. For example, the sector enumeration at $p=5,L=20$ gives five ground states with energy $-8J$, and the nearest competing pattern is $4J$ higher. These models illustrate the role of the microscopic interaction range in the nearest-neighbour conjecture.

## The strictly nearest-neighbour constraint

**[Proved for these marker observables]** Every nearest-neighbour qubit Hamiltonian that commutes with *each* $D_j$ on a sufficiently long ring is diagonal in the physical bit basis. For a matrix element flipping both sites of a bond, an exterior 0 on its left makes the flip change the preceding $D$ projector. Only the central bond contributes to the matrix element, so it must vanish for all choices of the exterior spins. A single-site flip with neighbouring bits $a,c$ has amplitude $f(a)+g(c)$ from the two touching bonds. Conservation requires zero for $a=0$ and for $c=1$. Those three conditions also give $f(1)+g(0)=0$, exhausting the four surroundings. Other off-diagonal matrix elements have zero amplitude by locality.

This obstruction explains why the wall exchanges above require a longer microscopic interaction. It leaves open mechanisms with fluctuating walls or a different local order parameter. In the collaborators’ strictly nearest-neighbour qubit data, establishing additional gapless modes *because the cell enlarged* is still open. [Earlier qubit evidence](../translation_breaking_and_c_20261207/README.md)

## Checks and provenance

OpenAI Codex (GPT-6) constructed the wall exchange, derived the energy comparison, and independently assembled the twelve-site Hamiltonian from physical words and from decoded cell sectors. The two matrices agree on every entry over all 4,096 basis states. The 24-site check accounts for all $2^{24}$ basis states across 4,341 translation orbits of wall patterns. At $\lambda=0$ it finds three period-three ground states with energy $-11.302186818J$. At $\lambda=J$ it finds four period-four ground states with energy $-4.605551275J$. The next *wall pattern* lies $0.696635542J$ and $1.303364458J$ higher, respectively. At $L=12,\lambda=0$ the two uniform energies tie and all seven states occur. The central charges follow from the chain identification above.

With NumPy and SciPy, run the following from this directory (about one second on one thread). Rendering the figure uses ReportLab, pypdfium2 and Pillow. [Word and sector checks](check.py) · [Figure source](figure.py)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 check.py
python3 figure.py
~~~
