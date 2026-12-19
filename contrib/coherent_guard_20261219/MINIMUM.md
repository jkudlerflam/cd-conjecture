# Four boundary bits are necessary for termwise Bell cancellation

**[Proved, pure boundary projections.]** Consider the
[coherent-source construction](README.md), allowing arbitrary
numbers of frozen bits $m,k$ on the left and right sides of
each junction. Use a copy of the same pure state on each such
pair of blocks. There must be at least one surviving bit per
tape and at least three tapes. Require the following as
operator identities after the projection.

* Every $XX$ and $YY$ data string in the Bell table vanishes
  separately, for all possible indices.
* Every $ZZ$ string with a boundary index vanishes separately.
  A $ZZ$ string with two interior indices survives with a
  nonzero coefficient.

Then $m+k\ge4$, attained at $2+2$ by (1) in the construction.
This lower bound does not require real boundary states,
reflection symmetry or optimal surviving weight. It is for
termwise cancellation. It need not hold for cancellations
between different strings at special walk parameters, mixed
states or entanglement between junctions.

## Reduction to one and two

In the [notation of (3)](README.md#projection-identity),
the interior coefficient is
$\langle Q_a\rangle\langle Q_b\rangle\ne0$.
An interior $XX$ index gives $\langle Q_a Q_b\rangle=0$.
Consequently neither block can be empty. Moreover all
conditions (3) are necessary. Indeed:

* In the $ZZ$ row take a single boundary index in either
  the inner or outer block of one tape, leaving the other
  interior. The nonzero outer parity means force all four
  individual lists to vanish.
* Take one index in each of the two shared blocks in that
  row to obtain $\langle A_i\widetilde B_j\rangle=0$.
  In the $XX,YY$ rows, use an index in the shared boundary
  to obtain $\langle Q_a B_j\rangle=0$ and
  $\langle\widetilde A_i Q_b\rangle=0$.

A one-plus-one solution could be padded to one plus two
by appending a $|0\rangle$ with positive Z parity to
the second block. Old means are unchanged and every new
single flip has zero expectation. Reflection of the
whole junction followed by a quarter turn on all bits
around Z exchanges the two types of strings up to signs.
Thus it suffices to rule out $m=1,k=2$.

## Orthogonal conditional vectors

Write $Q_a=Z_a$, $A=X_a$, $\widetilde A=-Y_a$. On the
four-dimensional block $b$, the two anticommuting
involutions $B_1,B_2$ can be represented as
$X\otimes I,Y\otimes I$. Indeed $-iB_1B_2$ has two
eigenspaces interchanged by $B_1$, giving this basis.
Since $Q_b$ anticommutes with both, in this basis
$$
 Q_b=Z\otimes T,\qquad
 \widetilde B_1=-Y\otimes T,\qquad
 \widetilde B_2=X\otimes T .
$$
$T$ is a traceless Hermitian involution on the last
qubit. Its trace vanishes since $(-iB_1B_2)Q_b$ in the
original two-bit basis is a nonidentity Pauli product
up to a sign.

Expand the pure state in the first two of the resulting
three qubits in order $00,01,10,11$, with coefficient
vectors $a,b,c,d$ on the last qubit. In the rest of the
proof these letters denote vectors. Write
$p=\|a\|^2+\|b\|^2$ and $q=\|c\|^2+\|d\|^2$.
The vanishing means of $B_j,Z_a B_j$ give
$a^\dagger b=c^\dagger d=0$, and those of $X_a,Y_a$
give
$$
                     a^\dagger c+b^\dagger d=0.                \tag{4}
$$
The joint parity and the individual nonzero means require
$$
 a^\dagger Ta-b^\dagger Tb=c^\dagger Tc-d^\dagger Td
      =t\ne0,\qquad p\ne q.                                    \tag{5}
$$
In particular $p,q>0$. Finally the two means of
$\widetilde B_j$ and the two of $X_a\widetilde B_j$ give
$$
 a^\dagger Tb+c^\dagger Td=0,\qquad
 a^\dagger Td+c^\dagger Tb=0.                                  \tag{6}
$$
We do not even need the last condition involving $Y_a Q_b$.

Write the vectors as $A e_0,B e_1,C f_0,D f_1$ in two
orthonormal bases with nonnegative lengths, extending a
zero vector by an arbitrary complementary basis vector.
The diagonal entries of the basis change have the same
absolute value. If zero, the two bases are exchanged up
to phases. Then (5) equates $p\,e_0^\dagger Te_0$ and
$-q\,e_0^\dagger Te_0$, contradicting $t\ne0$. Otherwise
(4) implies $AC=BD$, hence
$$
        A/\sqrt p=D/\sqrt q,\qquad B/\sqrt p=C/\sqrt q .
$$

If $AB\ne0$, the first equation in (6) and $AB/p=CD/q$
give
$$
           p |e_0^\dagger Te_1|=q |f_0^\dagger Tf_1|.
$$
The squared sides are $p^2-t^2$ and $q^2-t^2$ by (5)
and $T^2=I$ with zero trace. This forces $p=q$.
If $B=C=0$, the second equation in (6) requires
$e_0^\dagger T f_1=0$. Thus $f_1$ is proportional to
$T e_1$, giving $f_1^\dagger T f_1=-e_0^\dagger T e_0$.
Again (5) forces $p=q$. For $A=D=0$ the same argument
uses $f_0$ proportional to $T e_0$. This exhausts the
cases and proves the bound.

Codex GPT-6, 2026-12-19. Analytic proof, no independent
review. The matching upper construction is checked by
[exact moments](moments.py).
