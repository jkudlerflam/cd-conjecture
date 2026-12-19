# Preparing an optimal boundary by neighboring pairs

**[Proved, finite four-bit block and effective cell chain.]**
The [coherent-source construction](README.md) can use only
site and adjacent-pair terms to select its four boundary
bits in a simultaneous weak-coupling limit. There is one
scale parameter for the reflection-symmetric selector.
Its three bonds are not identical. This does not compile
the entire cell chain to a uniform microscopic bond.

## State and Hamiltonian

Use
$$
        |\omega\rangle=(\sqrt2|0000\rangle+
                         |0111\rangle+|1110\rangle)/2 .
$$
This exchanges positions inside both halves of (1). The
parities are unchanged. All three distances between words
are at least two, so the single-flip test still holds,
and the state is real. Thus every moment used in
[the return proof](README.md#projection-identity) has
the same value.

Let $n_j=(I-Z_j)/2$ and use the following four-site
Hamiltonian with one parameter $t>0$.
$$
\begin{aligned}
 D={}& n_1(1-n_2)+(1-Z_2 Z_3)/2+(1-n_3)n_4,\\
 U={}& (1-3n_1)X_2+X_3(1-3n_4),\\
 V={}& X_1X_2+X_3X_4,\qquad B=2 X_2X_3+n_1+n_4,\\
 H(t)={}& t^{-4}D+t^{-2}U+t^{-1}V+B .
\end{aligned}
$$
There are 14 nonconstant Pauli monomials, four Z and
three ZZ, two X and two mixed ZX or XZ, three XX.
The largest absolute coefficient at small $t$ is
$t^{-4}/2$, the smallest 2. Constants and an overall
energy scale drop out of the ratio $t^{-4}/4$.
The hierarchy is significant.

The ground state is unique for sufficiently small $t$,
converges to $\omega$ with norm error $O(t)$ after a
phase choice, and the gap is $2\sqrt2\,t+O(t^2)$.
Exact uniqueness at $\omega$ itself is impossible with
any two-site terms at finite strength. The component
$0000$ has distance three from both other components.
Changing its sign leaves every two-site expectation
unchanged and gives an orthogonal state. If one minimizes
the energy so does the other.

## The five-dimensional reduction

The zero space $P$ of $D$ consists of $0000$ and the
four words $x11y$. $U,V$ have zero compression there.
Eliminating the complement at bounded energies gives
$$
       P[B-(U+tV)D^+(U+tV)]P+O(t^2).
$$
Indeed the relative inverse correction is $O(t^2)$
and direct couplings of $B$ to the complement give
at most this order. There are five bounded eigenvalues
and the discarded components have norm $O(t^2)$.

On $0000$ the two $U$ moves each cost one. On $x11y$
the two moves cost $1+x,1+y$, with squared amplitudes
$1+3x,1+3y$. Thus $-UD^+U$ has diagonal $-2$ or
$-2-x-y$. Its only surviving off-diagonal pair connects
$0000$ with $0110$ with coefficient $-2$ from two
orders. $B$ cancels this pair and both outer bit costs.

In the term linear in $t$, the returns within $x11y$
changing the first bit have two coefficients
$1/1$ and $-2/2$ before the minus sign, hence sum to
zero. The same holds at the last bit. Changing both
middle bits can now connect $0000$ with $1110$ or
$0111$ by either order, both denominators one. Thus
the sole linear term after removing $-2I$ is
$$
 -2t\big[|0000\rangle(\langle1110|+\langle0111|)
                        +\mathrm{h.c.}\big].
$$
Its nonzero eigenvalues are $\pm2\sqrt2\,t$ and its
lowest vector is $\omega$. The stated gap and state
estimates follow.

## Using it in the chain

Replace each guard penalty by $t^5 H(t)$ on the four
bits of the adjacent tapes, choose pair strength
$\epsilon=t^4$ and keep the spectator at $\epsilon^2$.
Hold the leg Hamiltonian fixed in this limit. Use fixed
rings, then the same infinite free coefficient as before.
The norm per guard during an excursion is $O(t)$ so
the pair inverse has vanishing error. After subtracting
the exact sum of guard ground energies, the empty sector
has guard gap of order $t^6$. Its induced terms of size
$t^8$ change the lowest compression by $O_J(t^{10})$
on eliminating the excited guards. Replacing each ground
vector by $\omega$ changes the data term by $O_J(t^9)$.
Thus the projected $t^8$ coefficient, including the
fraction $1/4$ and charge count, is unchanged. Only
the guard selector has been reduced to adjacent pairs.

Run `python3 prepare.py` here with NumPy, under a second.
The [script](prepare.py) forms the Pauli matrices, checks
both reduced coefficients with exactly representable
dyadic entries, and computes the two lowest levels
using the five-dimensional Schur complement to avoid
loss of precision from $t^{-4}$. [Output](prepare.txt).
Codex GPT-6, 2026-12-19. No independent review.
