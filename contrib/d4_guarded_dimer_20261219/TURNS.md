# Two independent turns on the four-state paths

**[Proved, fixed-ring invariant subspaces.]** On the
[guarded dimer](README.md) tapes one can add the endpoint
species matrices
$$
           c I+h_X X\quad (0),\qquad c I+h_Y Y_{\rm P}\quad(n)
$$
at the two ends of every occupied path, with real $h_X,h_Y$
independent and $c=(h_X^2+h_Y^2)^{1/2}$. Here $Y_{\rm P}$
is Pauli Y in A,B order. Both turns act on a zero-bit
occupied path. This supplies two **simultaneous** turns.
The [recorded two-leg theorem](../edge_readout_20261219/README.md)
uses just the far turn on each leg, so that theorem needs
further work before it can apply.

## Bond and proof

For $c>0$ let $p=\sqrt c$, $q=h_X/p$, $r=h_Y/p$. Use
$$
 |a\rangle=p|0A\rangle+q|0B\rangle+r|A0\rangle+i p|B0\rangle,
 \qquad T=|AB\rangle\langle a|.
$$
Add $\sqrt N(T+T^\dagger)+T^\dagger T$ on each bond to
the [literal Hamiltonian](README.md#literal-bond). Use the
same ordered limits. For $c=0$ omit this addition.

Taking the $U$ limit first leaves these terms compressed to
no AA or BB, with no change to the earlier $U$-return.
On $P$ each $T$ creates one AB unless the result is
projected away. AB cannot overlap another AB. The only
erasure is at the source bond. Thus at the $N$ step the
counterterm survives exactly when the replacement by AB
is forbidden, namely when the letter before the bond is A
or the letter after it is B. On that condition the surviving
operator is $|a\rangle\langle a|$ compressed to $P$. For
fixed $M$ the errors of the $N$ elimination are
$O_L(N^{-1/2})$ by the same finite matrix expansion.
The subsequent $M$ limit again compresses to $\ker R$.

For preceding A only the $0s$ part with $s\in C$ can
survive and for following B only the $s0$ part can survive.
On an occupied tape the triggers are exactly $A0s$ at
position 0 and $s0B$ at position $n$. Crucially, the
triple A0B triggers **two** bonds. At position 0 with
$s=B$, the additional change $A0\to B0$ would break the
left dimer by making BB. At position $n$ with $s=A$, the
additional change $0B\to0A$ would make AA on the right.
This leaves extra diagonal entries. In full, the matrices are
$$
 \begin{pmatrix}p^2&pq\\pq&q^2+r^2\end{pmatrix},\qquad
 \begin{pmatrix}r^2+q^2&-irp\\irp&p^2\end{pmatrix}.
$$
The choice $q^2+r^2=p^2$ gives the result. Empty gaps
without a head carry no turn, since the two distinct
guards separate the dimers. Every output remains in the
same invariant subspace.

For generic nonzero strengths the two new real controls
bring the [matrix-unit count](README.md#literal-bond)
to 22 reversible bond pairs and nine diagonal bond entries.
Four pairs create AB. Of the six pairs in the square,
two already occur as hops. The earlier coefficient ratio
still survives.

## Check

Codex GPT-6, 2026-12-19. No independent review. Run
`python3 turns.py` here with standard Python 3, about
two seconds. The [check](turns.py) compares the literal
return and conditional square on every regular necklace
of lengths 5 through 10. It checks both matrices including
their phases and the doubly triggered diagonal against
every one-head tape through seven bits for $(p,q,r)=(5,3,4)$.
[Output](turns.txt).
