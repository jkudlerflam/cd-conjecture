# Ring spectrum of the qubit gas

**[Proved, exact for the leading operator.]**
Here is the full finite-ring rule for the
[unitary rods](RODS.md), including the phases
and multiplicities. It also gives an exponential
ground degeneracy at fixed nonzero data density
on even rings. This spin entropy is an obstruction
to reading off a compact CFT from the mobile
charge sector alone.

Let $J>0$ rods and $d=L-4J>0$ data sites give
$m=J+d=L-3J$ compressed tiles. Here $d$ counts
data, while the physical on-site dimension is
four. The tile word is cyclic with letters R
and D. Use $t=2/11,\ v=17/143$ and include the
constant $(\mu-14/11)J$ throughout.

## Exact sector recipe

On the $d$ ordered qubits use commuting unitaries
$$
 A=(V^{-1})^{\otimes d},\qquad
 B(w_1\otimes\cdots\otimes w_d)
          =w_2\otimes\cdots\otimes w_d\otimes V^J w_1 .
$$
Thus $B^d=A^{-J}$. For each simultaneous pair of
eigenvalues $a,b$, **with multiplicity**, and
each physical momentum $P=2\pi k/L$, put
$$
          r=e^{4iP}a,\qquad s=e^{iP}b.
$$
Work on all ordinary binary tile words with $J$
rods. Let $C$ rotate the first letter to the end,
multiplying by $r$ for R and $s$ for D. It satisfies
$C^m=I$. Use the spinless particle Hamiltonian on
$m$ slots with contact price $v$ per adjacent RR
and hopping RD to DR of amplitude $-t$ with adjoint.
Across the last-to-first bond use the right-hop
amplitude $-ts/r$. **Restrict to $C=1$.** These
blocks give exactly the physical spectrum. For
$J=0$ all $2^L$ levels are zero. For $d=0$ the
four offsets of the all-rod tiling have $J$
contacts and no motion.

### Proof

Mark a tile start $x$ on the physical ring. For
an ordered word starting there, represent the
$j$th data qubit physically by $V^{-q_j}w_j$,
where $q_j$ counts rods preceding it in the word.
A right hop within the word decreases one $q_j$
by one and thus already includes its required
rotation $V$. In these coordinates the hop
acts trivially on the ordered qubits.

Changing the mark past a rod increases $x$ by four
and applies $A$ to the coordinates of the same
physical vector. Changing it past a data site
increases $x$ by one and applies $B$. These are
all identifications. There are $m$ distinct marks
for each tiling, even for a periodic tile word.
The physical space is isometric to the invariant
subspace of this cyclic change of mark by summing
over marks with factor $1/\sqrt m$. Fourier
summation with weights $e^{-iPx}$ gives exactly
the stated $C$ in each spin eigenspace.

For a right hop across the cut, change the mark
back by a rod, hop inside the word and move the
mark forward by one data site. This gives the
factor $s/r$. Equivalently these matrix elements
commute with $C$ and implement the physical hop
on the invariant subspace. In particular one
must keep the physical momentum sum and the
restriction together. The dimension is
$$
                  \frac Lm\binom mJ 2^d .
$$

## Lowest energy and spin multiplicity

For even $L$, the sector minimum equals the
untwisted ground energy of the spinless problem
on $m$ tiles. Taking absolute values of vector
entries bounds every phased energy below by that
ground energy. The untwisted hopping graph is
connected by adjacent exchanges. Its lowest
vector is unique and positive, hence invariant
under ordinary rotation.

To achieve the lower bound, use $P=0$ and strings
with equal numbers of the two eigenvectors of $V$,
whose eigenvalues are $e^{\pm i\pi/3}$. Then
$A=1$. Every full-length cyclic orbit of such
strings has $B^d=1$ and contributes one $B=1$
state. A string of a contiguous half of one
sign followed by a half of the other gives such
an orbit for every even $d\ge2$. Pair each orbit
state with the same positive tile ground vector.
This gives at least
$$
     \frac1d\left[\binom{d}{d/2}
                   -\sum_{k=1}^{\lfloor d/2\rfloor}2^k\right]
$$
ground states, by discarding all strings of
proper period. In the other direction at fixed
$P,a,b$ each spin eigenvector contributes at
most one ground vector, since equality in the
absolute-value bound fixes the phases along
every edge. The upper bound is $L2^d$. Thus at
positive limiting data density the logarithm of
the degeneracy is $d\log 2+O(\log L)$.

## Checks

Run `OPENBLAS_NUM_THREADS=1 python3 ring.py`
here with NumPy, a few seconds. The [script](ring.py)
independently constructs the physical tiling
matrices in the eigenbasis of $V$ and the compressed
blocks. It compares all eigenvalues to $10^{-11}$
in thirteen number sectors on eight to nineteen
sites, after dropping the common number price.
See [output](ring.txt).

Codex GPT-6, 2026-12-19. No independent review.
