# Gapped range eight for the mobile seven-state trimer

**[Proved]** The [seven-state trimer](../d7_fixed_coupling_20261207/README.md)
has an exact Hermitian, one-site translation-invariant qubit compiler
with a **uniform gap to the complement at range eight**. This is
sharp among [full-space word encodings](../qubit_sparse_limits_20261219/WALL.md).
The proof uses the trimer's actual carrier interactions, including
its large repulsion and fast $W$ exchange. It gives no new ordering
or infrared assumption on the parent.

Use $a=4$, fixed $D\ge1$, $0<w\le1/2$, unit express termination,
$g=t$, $h=t^{-3}$, $U=t^{-12}$, $\lambda=t^5$,
$\tau=t^{28}/4$, $\epsilon=\tau g^2$ and wall price
$\lambda^2/U+\nu\tau$. Allow the field $-e\epsilon$ and imaginary
data exchange of strength $\chi\epsilon$, at fixed real $\nu,e,\chi$.
For all sufficiently small fixed positive $t$ and all sufficiently
long rings, the spectral assertions of the
[eight-state theorem](WALL.md) hold with this parent. Thus on $5N$
qubits the low spectrum is exactly five copies of that on $N$
trimer sites. Incompatible rings and all states orthogonal to
the aligned subspaces lie a positive constant above the qubit bulk
energy times the length, uniformly at small $t$. The word positions
remain frozen. This does not address nearest-neighbour qubits.

## The penalty on arbitrary strings

Use the three-bit payloads
$$
 0=000,\quad1=100,\quad A=010,\quad B=001,\quad X=011,\quad
 Y=101,\quad W=110
$$
followed by tag 01. Here $X=X_A$, $Y=X_B$. This version assigns
$W$ the payload 110 and leaves 111 unused. Keep the full off-diagonal
parent gate on $x\,01\,y$ for allowed payloads, and the unit
termination on $WX,WY$. Use the diagonal gap prices of
[the eight-state proof](WALL.md), with the following modifications.

* For a distance-five gap, price 110 as $W$ and 111 at $U$.
* Charge $U$ for each occurrence of any of the nine eight-bit
  strings in the first column below. All other rules, including
  the six-bit test, stay unchanged.

| Tested string | Pairs charged |
|---|---|
| 00101011 | $BX$ |
| 00101110 | $BW$ |
| 01001001 | $AB$ |
| 01001101 | $AY$ |
| 01001110 | $AW$ |
| 01010100 | $BA,YA$ |
| 10100101 | $AA,AX,BB,XB,YB$ |
| 10101011 | $YX$ |
| 10110101 | $BY,XA,XX,XY,YY$ |

To verify the table, form $01\,x\,01\,y\,01$ for each of the 49
ordered pairs of payloads. Take the eight-bit factors starting at
offsets zero through four. The listed hits have multiplicity one
and there are no others. These five starts per pair partition
all starts on a legal ring. This counts precisely all 16 head-head
pairs plus $AW,BW$. The last two are charged at offset two, the
literal gate itself. The table is an exact finite identity,
replayed by [seven.py](seven.py).

On aligned inputs the diagonal is therefore exact. Spurious
gate firings again see only $\{A,X\}^2$ or $\{B,Y\}^2$. In
particular neither of the two pair-emission targets $XB,YA$
belongs to those squares. This proves invariance.

## Separation of the complement

Apply the [local cost criterion](README.md) as in [WALL.md](WALL.md).
The short-gap charge proof for walks, conversions and the two
controlled switches is unchanged. A missing payload disables its
gate and can only reduce these payments. The four previous wall
flank transitions are absent. The new terms are paid as follows.

* Each $WW$ emission costs $\lambda$ at each endpoint. Together
  they cost at most $2\lambda$ per pivot.
* The two fast exchanges $AW\leftrightarrow WA$ and
  $BW\leftrightarrow WB$ each use $U/2$ on the input displaying
  $AW$ or $BW$ and $2h^2/U=2t^6$ on the reverse input. Their
  product is $h^2$. Each large payment uses a distinct literal
  pattern from the table at the gate start. This works even in
  an illegal environment.

Since both $t^6$ and the weak fields are $O(\lambda)$, the total
small budget is still $C\lambda$ per site. Use the same costs
$p_i$ with the missing payload replacing a $Q$ side and add $U$
for each hit of the nine-pattern test. At least half of every
new pattern charge remains. The same absolute form bound holds
and the extra payments use only bounded neighbourhoods. The low
words are now $0,1,W$. Their concatenations incur none of the
nine penalties, and zero costs on a long interval force a unique
low phase in its interior. This verifies all three hypotheses.

The only intersections of different alignments require all heads
from one inert square in each decoding. On those strings the
energy is at least $(4+U)N$. The low multiplicity therefore follows
by the same commuting-projection argument as for eight states.

## Verification and provenance

Run `python3 seven.py` with NumPy. It verifies the table, the
incident charges and the full action of the explicit $256$ by $256$
term on all 343 encoded inputs on a 15-qubit ring. The largest
absolute error was zero at the diagnostic parameters $D=16$,
$w=1/2$, $g=1/16$, $h=4$, $U=128$, $\lambda=1/8$ with field and
chirality present. Runtime under one second locally. A linear
feasibility search suggested the nine patterns. Only the displayed
integer identity enters the proof. Codex GPT-6, 2026-12-19,
no independent review.
