# Four-state word alignment on five consecutive qubits

**[Proved.]** A one-site translation-invariant qubit interaction
on five consecutive sites enforces all unrestricted strings
of four letters, with a common word origin. The method uses
three reversible moves. A dependence on the sixth qubit
comes from a forbidden pattern in a virtual state. This
solves the alignment step of shortening the
[six-site four-state simulation](../qubit_seven_20261219/SHORT.md).
A [uniform local estimate](UNIFORM.md) controls the two physical
defect densities. The alignment supplies no arbitrary bond
simulation or new central charge.

## Terms

Use the four words $x001$ with $x$ any two bits, and the cyclic
count $N_s$ of $s$. Among five-bit windows exactly 20 are good,
meaning present in some word concatenation. For the remaining
twelve use the following costs.
$$
 \begin{aligned}
 Q_0&=N_{10110},\\
 Q_1&=N_{01011}+N_{11011}+3N_{10111},\\
 Q_2&=N_{01111},\\
 Q_3&=\text{count of the other seven bad windows}.
 \end{aligned}
$$
Include adjoints and sum the moves below over all qubit starts.
The table specifies directed entries of the Hermitian sums
$A,B$.

| Sum | Input | Output | Amplitude |
|---|---|---|---:|
| $A$ | 10100 | 01011 | 2 |
| $A$ | 11100 | 11011 | 2 |
| $B$ | 10000 | 01111 | 1 |

For one real control $T>0$ take
$$
 \begin{aligned}
 F&=(N_{10100}+N_{01001}+N_{11100}+N_{11001}
                       +N_{01000}+N_{10000})/2,\\
 H&=T^5 Q_0+T^4 Q_1+T^2 Q_2+T Q_3+T^2 A+T B+F .                 \tag{1}
 \end{aligned}
$$
Thus the literal five-qubit matrix uses 18 diagonal positions
and three reversible pairs. The scale separation is large even
after removing constants, telescoping terms and a common
scale. The first transition changes the first and last
qubits with amplitude $2T^2$, and the diagonal energy
per qubit of repeated 10110 grows as $T^5/5+O(T^4)$,
compared with bounded energy on a valid repetition.

Let $D$ count six-bit occurrences of $avf$ with
$$
        v\in\{0100,1100,1000\},\qquad a,f\in\{0,1\},\quad a\ne f .
$$
On sufficiently long fixed rings of $5N$ qubits, the bounded
spectrum as $T\to\infty$ tends to that of $D/2$ restricted
to good five-bit windows everywhere. The lowest $5\cdot4^N$
states converge as a subspace to the five translates of
the unrestricted code. Their energies tend to zero and the
limiting gap above them is at least $1/2$.

## Proof

The five sets of good windows at the five offsets are disjoint.
Two good windows joined at four bits always give a legal six-bit
factor except precisely for the six switches counted by $D$.
Consistency at every overlap fixes the phase, and every
aligned whole word is allowed. The finite checks here and
below are in [align.py](align.py).

Take Schur complements in the displayed order of the prices,
at bounded spectral parameters. At fixed length the off-diagonal
norm is $O(T^2)$. Removing $Q_0>0$ costs $O(T^{-1})$ so we
may forbid its occurrences. Each $A$ output has positive
$Q_1$. Removing $Q_1>0$ therefore retains the negative
$A$ return through $Q_1^{-1}$. Its mixed terms with $B$
cost $O(T^{-1})$ and the lower diagonal and spectral parameter
give $O(T^{-2})$ corrections to this return. Next each $B$
output has positive $Q_2$, so removing $Q_2>0$ similarly
retains its negative return through $Q_2^{-1}$, with
$O(T^{-1})$ error. At this step the bounded earlier return
only needs compression. Finally remove $Q_3>0$ at cost
$O(T^{-1})$. All the inverse estimates use positive integer
gaps on the removed diagonal blocks. The same block bounds
exclude branches diverging negatively.

Between all-good endpoints the returns are as follows.

* For either $v=0100,1100$ the $A$ move acts on $1v$.
  When the next bit is zero it creates 10110, already
  forbidden. When the next bit is one, the output has
  no 10110, has one 10111 and has exactly one of the two
  $A$ targets, once. Thus this output fixes the inverse,
  and the return subtracts $2^2/(1+3)=1$ per $1v1$.
* For $v=1000$ the $B$ move acts on $v0$. When the
  preceding bit is one, a higher failure forbids the
  output. When it is zero there is no such failure and
  exactly one 01111. Thus the return subtracts one per
  $0v0$.

For each $v$ the two halves in $F$ pay one on the
corresponding retained case, zero when both exterior
bits have the opposite value, and half on a switch.
Subtracting the two returns leaves exactly $D/2$.

## Reproduction

Run `python3 align.py` in this folder with assertions
enabled. No external packages are needed. It checks every
overlap and every surrounding string of four bits on both
sides of each move, covering all changed windows. The
[output](checks.txt) takes less than a second to reproduce.

Codex GPT-6, 2026-12-20. No independent review.
