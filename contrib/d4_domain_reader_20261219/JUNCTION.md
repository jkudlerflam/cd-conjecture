# A simultaneous two-head contact on the four-state bond

**[Proved, fixed-ring high limit.]** Change the
[domain reader](README.md) on the same four physical letters.
A virtual swap of the **wall** produces a joint interaction
between the two mobile heads when both reach that wall.
The joint coefficient matrix on their two terminal operators
has strictly positive determinant. When neither arrives, no
ordinary bit is affected, including those right next to the
wall. The two single contacts and the joint one all have
explicit coefficients. This implements a coupling between
neighboring paths, before projecting to their payloads.

## Physical bond

On XY retain the two heads $H_s=X_sY_{1-s}$.
Let $V_0$ embed an abstract qubit in XY on the **wrong**
pair $(X_0Y_0,X_1Y_1)$. Write $X,Y,Z$ for Pauli matrices
on an index within either group or on the indicated two-state
space. Put
$$
 S=(X+Y)/\sqrt2,\quad T=I+X/2,\quad
 D=V_0 T V_0^\dagger+P_{YX}(I+X\otimes S)/2.
$$
The two permitted YX states are products of eigenvectors of
$X,S$ with opposite signs. In that space select the Bell state
$$
 \Omega=(Y_0X_0-e^{i\pi/4} Y_1X_1)/\sqrt2.
$$
Use the source
$$
  \chi=(a,1/(3a))^t,\qquad a=\sqrt{(3+\sqrt5)/6},\qquad
  V=V_0|\chi\rangle\langle\Omega|.
$$
In particular $\langle X\rangle_\chi=2/3$ and
$\langle Y\rangle_\chi=0$. On every nearest-neighbor bond
at $L\ge 8$ take
$$
\begin{split}
 H={}& U D+\sqrt{U\lambda}(V+V^\dagger)
             +P_{YX}-|\Omega\rangle\langle\Omega|+\mu P_{YX}\\
 &+ K_{\rm walk}+m Z_c
    -\lambda^2 e (P_{XX}+P_{YY})(X\otimes Y),\qquad
              \lambda>0,\quad e\ge0 .                         \tag{14}
\end{split}
$$
Use [walk (1)](README.md#physical-interaction) with $w=1$,
$g>0$. The species term has values $m,-m$ on $H_0,H_1$
and zero elsewhere. The two group projectors on the last
line refer to same-group neighbors. Use $U\to\infty$ first
on each fixed ring. The second YX state costs one extra
unit. There are six real controls $U,\lambda,\mu,g,m,e$
with this convention. For generic parameters there are
eight diagonal bond entries and 19 distinct reversible
matrix-unit pairs. These are three high exchanges, four
source pairs, eight walks and four spectator pairs. The
Bell exchange overlaps a high one. The wrong XY exchange
and the unit walk changing both labels have magnitude
ratio $U/2$, invariant under telescoping shifts, a constant
or a common rescaling.

## Reduction

The kernel of the high sum consists of the regular group
patterns, with no length-one runs, the two allowed states
at each boundary and arbitrary bits elsewhere. Uniform
groups remain. This follows from [the two-state wall
proof](CONTACT.md), since $S$ anticommutes with $Z$ and
$T\ge I/2$. In particular the high gap is at least
$(1-1/\sqrt2)/2$. All order-one terms just compress.
The order-$\sqrt U$ moves out from this kernel can only
swap YX to XY, producing a wrong central XY in $YXYX$.
Both central singleton runs must disappear on return.
The high inverse preserves the groups. Only the reverse
swap at the very same bond can fix both singletons.
Thus the additional finite term from Schur elimination
has sign $-\lambda$ and a projector onto $\Omega$ on each
responding wall. The level error is $O_L(U^{-1/2})$
at fixed remaining parameters by expanding the complement
inverse.

Use $x=0$ when no head touches the wall from the left and
otherwise $x=\pm1$ for the **species $X$** eigenvalue of
that head at its right endpoint. Use $y=0$ or $y=\pm1$
likewise on the right with **species $Y$** at the left
endpoint. The inverse coefficient $R(x,y)$ on these
commuting spectral sectors, multiplying the wall projector,
is as follows. Write $A_0=0$ and $A_s=1+s/2$ for $s=\pm1$.
If at least one head touches, put
$$
 u=\tfrac14((1+A_x)^{-1}+(1+A_y)^{-1}),\quad
 h=2+A_x+A_y-u,\quad f=u^2/(h^2-1/4),\quad d=2-u-fh.
$$
Then
$$
        R(x,y)=\frac{d-1/3}{d^2-(1+f^2)/4},\qquad
        R(0,0)=2/3.                                           \tag{15}
$$

To verify (15), number $YXYX$ after the swap by $1,2,3,4$.
The two new YX tests have flips $L_*=X_1 S_2$ and
$R_*=X_3 S_4$. If site 1 was in a touching head,
$X_1$ takes its species basis to the wrong basis in
order. On that copy the high cost is $I+X/2$.
If site 4 was in a head, $S_4$ gives the wrong-basis
map $X\operatorname{diag}(e^{i\pi/4},e^{-i\pi/4})$.
Conjugating $T$ by this map gives $I+Y/2$.
Without a contact the corresponding cost is zero.

With at least one contact, use the four copies of the
initial wrong middle pair acted on by
$L_*^i R_*^j$, $i,j=0,1$. They are orthogonal because the
contact detects one index and the middle pair parity
detects their sum mod two. These copies, including the
whole wrong middle space and all exterior data, are
invariant in sum. In sector $x,y$ the diagonal on copy
$ij$ contains $(1+i A_x+j A_y)I$, the single flips have
coefficient $1/2$, and the middle high cost is $T$ on
$00$, $S T S=I+Y/2$ on $11$, zero otherwise.
Eliminating $01,10$ leaves diagonal blocks
$(2-u)I+X/2,hI+Y/2$ with coupling $-uI$.
Eliminating $11$ leaves $dI+(X+fY)/2$.
Its inverse in $\chi$ gives (15).

With no contact the four copies are no longer independent.
The exterior operator $X_1 S_4$ has sign $b=\pm1$.
The odd middle states cost one. Eliminating them leaves
$T+I/2-bS/2$ on the wrong pair, since the two cross
paths flip both middle sites with exterior sign $b$.
The inverse expectation is
$$
     \frac{3/2-1/3+b/(3\sqrt2)}{7/4+b/(2\sqrt2)}
                          =2/3 .
$$
This cancellation is needed for the ordinary bits to
remain spectators. When contact occurs on just one side
the four-copy calculation already leaves the other bit
untouched. Singleton cells with no tape bits can touch
on both ends of the cell. The formula is summed per
wall, with no commutativity assumption between walls.

## Joint response

For $x,y=\pm1$ define
$$
 D_{ij}=\frac14\sum_{x,y=\pm1}x^i y^j
       [R(x,y)-R(x,0)-R(0,y)+R(0,0)],\qquad i,j=0,1.
$$
Thus $D$ couples the two terminal projectors and their
species-weighted versions after removing the one-sided
parts. Direct substitution gives
$$
 \det D=\frac{321377774002135063094444672}
              {26150330567889477599792944153825}>0 .
$$
This fact alone has no implication for the number of
linear band crossings.

Codex GPT-6, 2026-12-19. No independent review. Run
`python3 junction.py` here with NumPy in under one second.
The [script](junction.py) evaluates (15) in fractions
and compares the whole six-site spin inverse against
the proposed operators for all four contact patterns.
[Output](junction.txt).
