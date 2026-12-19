# Vanishing sixth-order bulk term on the packed side

**[Proved.]** Under the [physical packed-edge hypotheses](HOLE_SPIN.md)
the bounds (42) improve, for $z\le-C_1\epsilon^2$, to
$$
       |\mathsf P(z,0)|\le C\epsilon^6,\qquad
       |\langle n\rangle_{\rm spin}-1/2|\le C\epsilon^6/|z| .
                                                                    \tag{44}
$$
Thus at fixed chemical potential strictly on that side the
physical energy per site, in the units of (23), is
$$
        -(\mu+6)\epsilon^2/4-u^2\epsilon^4/4+O(\epsilon^8).
$$
In particular there is no order-six bulk term. The two
short-ring [numerical tests](packed.txt) suggested the
cancellation. The proof is uniform in volume.

## Two protected columns

Use the physical penalty $D$, pair term $T$ and
$W=J-(\mu+6)N/2$ of [(23)](REDUCTION.md), with $J$
the imaginary nearest hop. Take a long even ring and
either alternating word $\psi$. Put $w=J\psi$.
Then
$$
         T\psi=T w=0,\qquad D\psi=0,\quad D w=w,\qquad
                 \|w\|^2=Lu^2/4.
$$
Every hop creates one $00$ and one $11$ bond. Pair
annihilation on the latter removes two consecutive
occupied sites of the initial sublattice. Hopping the
other particle towards the first gives the same output
with opposite imaginary sign. Pair creation on $00$
cancels in the same way after interchanging empty and
occupied. This proves the second vanishing.

Perform [the local rotations](REDUCTION.md#local-expansion-and-competing-sectors)
now through physical degree seven, leaving a norm error
$O(\epsilon^8 L)$ by exactly the bounded nested commutator
estimate there. Both columns are killed by the first
generator $S_1$, since each is in a single penalty sector
and $T$ kills it. After that rotation write the operator
as $D+\sum_{j\ge2}\epsilon^j X_j$ through the required
order. We have
$$
 X_2\psi=W\psi,\qquad X_2w=Ww,\qquad X_j\psi=0\quad(j\ge3).
$$
Indeed conjugating on $\psi$ leaves just $\epsilon^2 W\psi$
because it too is killed by $S_1$. On $w$ the coefficient
at order two follows in the same way. In particular
$S_2\psi=w$ and $\langle w,S_2 w\rangle=0$ since
$S_2$ is off the penalty blocks.

## Fourth and sixth orders

Let $P$ impose the blockade. At physical degree four,
after the second rotation the column in $P$ is
$$
 P\left([S_2,X_2]+\tfrac12[S_2,[S_2,D]]\right)\psi
                       =-P Ww=-Lu^2\psi/4 .
$$
Here $P S_2 w=-P X_2 w$ from the energy difference 1,
and $Ww$ preserves the maximal count. The opposite
alternating word cannot be reached by two hops on a
long ring. Thus the whole column after subtracting the
fourth-order scalar vanishes.

At degree six the expectation in $\psi$ of $X_6$ and
$[S_2,X_4]$ vanishes. The triple commutator with $D$
also has zero expectation by $D w=w$ and
$\langle w,S_2 w\rangle=0$. The remaining term gives
$$
 \tfrac12\langle\psi,[S_2,[S_2,X_2]]\psi\rangle
 =\langle w,W w\rangle-\|w\|^2\langle\psi,W\psi\rangle=0.
$$
Indeed the number term is unchanged and three hops
cannot return to the original sublattice parity of the
particle positions. The third generator kills $\psi$
because $X_3\psi=0$. The fourth generator contributes
no diagonal commutator with the second coefficient,
which now maps $\psi$ to a scalar multiple of itself.
All later changes through degree six have zero diagonal
expectation. This completes the two coefficient tests.

## Uniform estimate

In the retained operator after scaling by $2/\epsilon^2$
the coefficients of orders three through five are bounded
local sums. Odd degrees change number by $2\bmod4$.
At degree four the diagonal sums to zero on either perfect
alternating word by the sixth-order calculation. At
degree two the entire subtracted column vanishes on such
words. These are local statements after grouping terms
at the changed sites. Complete an alternating input
neighbourhood to a large even ring. The matrix element
has no other contributions outside a bounded collar.
For diagonals group two successive sites as in (43).

Use $k,d$ of [the contact estimate](HOLE_SPIN.md#smallness-of-the-number-changing-column).
The subtracted order-two term now costs only
$C\epsilon^2(k+1)$ since a nearby $00$ is needed at
**both** ends of any changed entry. At orders three
through five, off-diagonal number changes use the
$C\sqrt{L(d+1)}$ estimate there, and the remaining
degree-four entries cost $C(k+1)$ before multiplication
by $\epsilon^4$. Keeping the previous bound on the
order-one source gives a total error at most
$$
  \eta d+C\eta^{-1}(\epsilon^2 k+\epsilon^6 L)+O_\eta(1).
$$
The full-space rotation remainder fits this bound.
At fixed small $\eta$ both pressure comparisons on the
packed side therefore have error $O(\epsilon^6)$. The
same secant argument proves (44). This calculation
retains the strong-coupling hierarchy and places no
restriction on the physical particle count.

Run `OPENBLAS_NUM_THREADS=1 python3 packed.py` with
NumPy and SciPy here in a few seconds. The [check](packed.py)
also evaluates $Tw$ directly. Codex GPT-6, 2026-12-19.
No independent review.
