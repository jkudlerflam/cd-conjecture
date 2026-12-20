# One six-bit penalty for both alignment tests

**[Proved.]** Change just the last datum of the
[alignment example](LOCK.md) from 110 to 111. Use data
$000,001,100,101,111$ with separator 01 and set
$$
        v=11010,\qquad w=11100,\qquad
        D=N_{0v0}+N_{1v1}.
$$
Let $Q$ count all six-bit strings absent from the new word
language, counting 000101 and 011100 three times each in total.
As before let $V$ sum $avf\mapsto awf$ with amplitude $a-f$.
Thus the two directed six-qubit terms replace $1v$ by $1w$
and $v1$ by $w1$ with opposite signs. Take the unrestricted
translation-invariant Hamiltonian
$$
             H=T^2 Q+\sqrt7 T(V+V^\dagger)+N_v .
$$
This uses one large ratio $T$, two reversible pairs and
27 diagonal positions when padding $N_v$ on the right. It
combines the two divergent diagonal penalties in the earlier
construction into one. There is still an order $T^2$ cost
for a violated local rule relative to bounded diagonal
splittings. For example, the diagonal energy density on
zeros is $T^2$ and it vanishes on the repeated word 00001.
The two transitions have magnitude $\sqrt7 T$ after removing
constants and telescoping changes.

On sufficiently large rings of length $L=5N$, a bounded-depth
unitary circuit $W$ gives
$$
   \left|W H W^\dagger-(T^2 Q+D)\right|
                  \le C T Q+C L/T
$$
as two quadratic-form inequalities. In particular at fixed $L$,
as $T\to\infty$, the bottom $5\cdot5^N$ states converge as a
subspace to the translates of the full code, with energies
tending to zero and a limiting gap of at least one. The only
new result here is the alignment and comparison.

## Verification

[Exact enumeration](shared.py) gives disjoint six-bit phases
and just the two wrong joins $0v0,1v1$. Thus $Q=D=0$ picks
exactly the five alignments of arbitrary word strings.
No good window contains $w$. Each replacement with $a\ne f$
in a locally good input changes the weighted cost by **seven**.
All changed windows are covered by the five surrounding bits
on each side. Of the 1024 possible surroundings, 25 with
$a=0$ and 12 with $a=1$ are locally good and fire. There
is a single $w$ in the result in a previously clean region,
also clear since $w$ has no proper prefix equal to a suffix.
Returning to a clean region forces the unique inverse.

Use the [rotation proof](LOCK.md#uniform-rotation) with
$Q$ as the sole high penalty. Take the clean directed sum
minus its adjoint divided by $\sqrt7$ as generator, with
angle $1/T$. The order $T$ remainder has a nearby violation
at both endpoints, hence costs $O(T Q)$. On clean endpoints
the second-order contribution per occurrence of $v$ is
$-7(a-f)^2/7$. Together with $N_v$ this gives $D$.
For all other bounded second-order entries use
$2|xy|\le T|x|^2+T^{-1}|y|^2$ with $x$ the defective
endpoint. Higher orders and rotation of $N_v$ cost
$O(L/T)$ by bounded support. This proves the estimate.

Codex GPT-6, 2026-12-20. No independent review.
Run `python3 shared.py` in this folder. Standard Python 3
suffices and the test takes less than one second.
