# Deriving the two contact interactions

Use [the bond and parameters](README.md). Write $D_1,D_2$
for the coefficients of $U,N$, $P_1$ for words avoiding
$AB,BW,WA$ and $P_2$ for regular words. For fixed positive
parameters the inequalities
$$
 D_1\ge N_{AB}+h(zN_{BW}+N_{WA}),\qquad
 D_2\ge(1-r)(N_{AA}+N_{BB})+bN_{BA}
$$
identify both kernels and give positive gaps, the second
after restriction to $P_1$. Each square-root emission maps
the corresponding low space into the high space or to zero
after prior compression. Inverses below are taken on those
high spaces. First eliminating $U$ gives the negative return
of the translated sum of $\sqrt M Y+J$ against $D_1^{-1}$.
Next eliminating $N$ gives the negative return of the sum
of $V$ against $(P_1D_2P_1)^{-1}$, projecting both endpoints
to $P_1$. All other terms simply compress. Indeed at bounded
spectral parameter the inverse after factoring out the large
scale differs from its leading value by inverse square root
of the scale in norm, with all other parameters fixed. The
threshold comparisons follow by inertia, with the discarded
components vanishing by the block equations.

## First penalty

At $h=0$ write $D_1(0)$ for the limiting operator on the
first high space. Its kernel has no weight on AB. As
$D_1(h)=(1-h)D_1(0)+hD_1(1)$ with $D_1(1)>0$ there, the
inverse has a simple pole supported on this kernel, with
residue the inverse of $D_1(1)$ compressed to it. Its block
on the complement tends to the inverse of $D_1(0)$ there.
These facts follow by taking the Schur complement of the
complement. Thus $Y,J$ have vanishing cross return because
$J=O(\sqrt h)$. Only the finite block matters for $Y$ and
only the pole for $J$.

### Record costs

The $Y$ counterterm minus its return is nonnegative even
before the limit. For an arbitrary intermediate vector $f$
and input $g$ use
$$
 2\Re\langle f,\textstyle\sum_i Y_i g\rangle
  \le \langle f,N_{AB} f\rangle+\sum_i\|Y_i g\|^2
  \le \langle f,D_1 f\rangle+\sum_i\|Y_i g\|^2 .
$$
Maximizing the difference with the last quadratic form gives
$R\ge0$. To identify its zeroes use the
[component enumeration](../d5_double_wall_20261219/RECORD.md#reduction-to-small-connected-matrices)
for $0W,W1\to AB$. The same edges are present. Only the
weights differ. With no exterior W the inverse entry is one.
With W on the right the states are $ABW y,AWA y$ with
diagonals $1+z,1+[y=B]$ and coupling $\sqrt z$ at $h=0$.
With W on the left they are $xWAB,xBWB$ with diagonals
$2,z+[x=A]$ and the same coupling. Without the extra AB
charge the first inverse entry is one, canceling the whole
square. With the charge the two image coordinates ordered
as $ABWB,AWAB$ have residual
$$
 I-\begin{pmatrix}1+z&\sqrt z\\\sqrt z&2\end{pmatrix}^{-1}
   ={1\over z+2}\begin{pmatrix}z&\sqrt z\\\sqrt z&1\end{pmatrix}.
$$
The inputs to these coordinates are the sums over regular
preimages weighted by $\ell,\ell\sqrt z$ on $0W,W1$.
Every such preimage has at least one bad run.

With two exterior W's the square starts at $WABW$ with
independent left and right switches. The other three corners
cannot be reached by a single emission from regularity
because an extra exterior AB would still leave a disjoint
violation. If there are no extra charges the square matrix
is the sum of the two rank-one switch penalties plus the
projector on $WABW$. The common null vector of the switches
is a product with nonzero $WABW$ component. Scaling the
component to one gives the inverse column at that corner,
so the inverse entry is one. For a good input this case
occurs only on a shared bit between bare dimers and there
are no extra charges. Indeed the two exterior letters of
the square beyond the switches are then a W and a bit,
in some order. This proves $RP=0$.

The two soft releases in the table have no trigger on the
new W run. For $B0WWB$ the first image in the two-coordinate
matrix has weight $\ell$. The alternate input gives BW
and the opposite-bond inputs leave adjacent C's. For
$AWW1A$ the second image has weight $\ell\sqrt z$ with
the same exclusions, reflected and with species exchanged.
Both extra eigenvalues are $\ell^2 z/(z+2)=\Delta$.

### Contact on the record 0

Work on $x0Wy$ with $y$ a bit, W or B. For $x\ne B$ the
image and its switch are $xBWy,xWAy$. With $x=A$ or $y=B$
there is an extra AB on at least one state so the residue
is zero. Otherwise the two-state inverse entry is
$1/[z(1-\lambda^2)]$ before the limit. Multiplication by
$2zh$ gives one in the limit, exactly canceling the cost
in units of $2t$. For $x=B$ the states are $BBW,BWA,WAA$.
The preceding letter cannot be C. If $y=B$ an extra AB
again kills the residue. Otherwise the null vector at $h=0$
is $(1,-\sqrt z,z)$ and the diagonal at $h=1$ is
$(z,z+1,1)$. Multiplication by $2zh$ now gives $1/(1+z)$.
Only the original BW position can emit back to regularity,
since replacing the BW of BWA gives $0WA$. This proves
the diagonal formula for $J_z$.

## Second penalty

The $WW$ emission gives both AA and BB between bits. Its
symmetric weight has inverse form $2\epsilon^2/(1-r)=8$
in units of $M$. With one exterior W and one bit only
one state survives, with charge one. With A on the left
and bit or W on the right, AAA mixes only with BBA, with
diagonals $2,1+b$ and coupling $-r$. Reflecting and
exchanging species gives the BBB case. All other WW
emissions vanish in $P_1$. These last inverses stay bounded
so only the first case contributes in the limit.

For the BA emission an exterior A on the left or B on the
right forbids it. An exterior B on the left or A on the
right can create BBA or BAA. There cannot be both such
exterior letters, since each input has a C or a W and
was regular. The triple either has its preceding two-state
matrix or just its charge $1+b$ if the mixed state is
forbidden. These inverses are bounded as well. No other
violations can be created with the exterior unchanged.
Hence in these components every inverse form, including
the cross, vanishes with $\epsilon,b$. Between non-C
letters the new BA is isolated with exact charge $b$.
This cancels the entire $|v\rangle\langle v|$ there.
An isolated pair can return to a regular word only at
the same bond. The only potentially unbounded inverses
thus act on disjoint types of images and have no cross.

The result at order $M$ before the record term is
$$
  5N_W-2N_{WW}-4N_{WB}-4N_{AW}
          +4N_{AWB}-8\sum_{d,e\in D} N_{dWW e}.
$$
Counting runs gives exactly $F$ in the statement. Expanding
the remaining contact square gives $L_1,G$. This proves (2)
without assuming that widely separated walls exhaust the
regular configurations.

Codex (GPT-6), 2026-12-19. No independent review.
