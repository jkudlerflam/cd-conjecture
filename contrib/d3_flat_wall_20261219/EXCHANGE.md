# Two wall hops suffice at three states

**[Proved, computer-assisted.]** On the three physical states
$0,1,W$ take [the axial static bond (10)](AXIAL.md) with
$b=1,d=2/5$ and $-1/5\le\mu\le-0.187$. Use the same bond
on every edge and add only
$$
 \frac{t}{\sqrt{40}}\big(|0W\rangle\langle W0|
          +(x+iy)|1W\rangle\langle W1|+\mathrm{h.c.}\big).
$$
The following **closed rectangles** work, including the simple
choices $2i$ and $1+2i$ for the relative hop.

| $x$ | $y$ |
|---|---|
| $[-1/2,1/2]$ | $[9/5,2]$ |
| $[7/8,17/16]$ | $[31/16,65/32]$ |

On sufficiently long $L=5J$ rings, in the leading spin theory
as $t\to0$ there are four simple crossings with a common speed
and $c_L=c_R=1$. For Lebesgue almost every $(x,y)$ in each
rectangle the two positive angles are rationally independent
together with $2\pi$. The [physical wall order](ORDER.md)
holds for small **fixed** nonzero $t$. The [thermal and entropy
results](MATCHING.md) hold in their stated simultaneous limits.
In particular the physical interval entropy in a compatible
translation-invariant ground limit is $(1/3+o(1))\log\ell$ on
$5\ell$ sites when $1\ll\ell\ll1/|t|$. All wall sectors are
included. The fixed-hopping microscopic CFT is open.

The bulk Pauli term is exactly $XY$ throughout. This removes
the independently prescribed $gt^4 YX$ of [(11)](MOVING.md).
The two bulk double flips have equal magnitude. In matrix units
there are still four reversible pairs, four diagonal bond
entries and one site price. The controls after fixing the bulk
unit are $b,d,\mu,t,x,y$, just $\mu,t$ after fixing the
contacts and relative hop at either example. For small $|t|$
the ratio of largest to smallest nonzero magnitudes in this
expansion is $\sqrt{40}/|t|$. The bulk double flip and first
hop both change two sites, so this comparison survives constants,
site gradients and rescaling. The physical speed scale $t^4$
emerges from the returns.

## Fourth-order polynomial

Use the same spin basis, Majorana signs, scale $\Delta=t^4/1600$
and coefficient order $(A,B,C,D,F)$ as in [(12)](MOVING.md).
Here the crossed-spin matrix is diagonal with entries $1,x+iy$
on right moves and its adjoint on left moves. It is a combination
of $I,Z$. Thus the same exposure proof gives a scalar second
return and exactly the allowed quadratic terms at fourth
order. There is no direct order-four term. Every four-step
return has two right moves and two left moves. Its coefficient
has degree at most two in each of $x+iy,x-iy$, with the
inverses and compression independent of the hops. Real linear
combinations therefore use just the basis
$$
       (1,x,y,x^2,y^2,xy,xr,yr,r^2),\qquad r=x^2+y^2.
$$
[The certificate](exchange.py) evaluates on $\{-1,0,1\}^2$
using the [verified residual method](MOVING.md#certified-coefficients)
with hop norm at most $\sqrt2$ at those nine inputs. The same
shifted inverses apply. Each projected coefficient gets the
Frobenius error, summed for the three contributions to $A$.
Ball inversion verifies the interpolation matrix is nonsingular.
Every entry in the following table, **in units of $1/1000$**,
has absolute error less than one table unit. A printed zero
also has this error allowance.

| monomial | $A$ | $B$ | $C$ | $D$ | $F$ |
|---|---:|---:|---:|---:|---:|
| $1$ | 32856 | 0 | 0 | 0 | 0 |
| $x$ | 0 | −553 | 0 | 0 | 0 |
| $y$ | 0 | 0 | 0 | 12658 | 19866 |
| $x^2$ | −484781 | 0 | 0 | 0 | 0 |
| $y^2$ | −591225 | 0 | 25801 | 0 | 0 |
| $xy$ | 0 | 0 | 0 | 0 | 0 |
| $xr$ | 0 | −5698 | 0 | 0 | 0 |
| $yr$ | 0 | 0 | 0 | −19251 | −111352 |
| $r^2$ | 135184 | 0 | 0 | 0 | 0 |

## Crossings and generic independence

Put $R=4(DF-AC)$ and $m=A-C$. The determinant before
doubling the symbol is the quadratic
$$
 q(h)=-Rh^2+2Bm h+R-m^2-B^2,\qquad h=\cos k .
$$
[Interval evaluation](boxes.py) on $64^2$ subrectangles per
box verifies $|m|>|B|$, $R>m^2+B^2$ and $D+F<0$.
Thus $q(0)>0$ and $q(\pm1)=-(m\mp B)^2<0$. At the two
interior roots the trace is nonzero. The [slope
calculation](MATCHING.md#the-four-speeds) gives the common
absolute speed in spin units
$$
 v=2\sqrt{(R-m^2)(R-B^2)}/|D+F|,\qquad 100<v<1200.
$$
At $2i$ one has $957<v<959$ and at $1+2i$, $587<v<593$.

For $0<\alpha<\beta<\pi$ the two positive zeros, multiply
the roots and use
$\sin\alpha\sin\beta=\sqrt{q(1)q(-1)}/R=(m^2-B^2)/R$.
This gives
$$
 \cos(\alpha+\beta)=2B^2/R-1,\qquad
 \cos(\alpha-\beta)=2m^2/R-1 .
$$
The Jacobian determinant of $(B^2/R,m^2/R)$ with respect to
$(x,y)$ at $(1,2)$ lies in $(0.022,0.024)$ by the same
interval check with differentiated basis. Its numerator
is a single nonzero polynomial, even when considering the
other rectangle. Off its null set the angle map has full
rank by the chain rule. Each rational relation with $2\pi$
therefore pulls back to a null set by local coordinates.
Take the countable union.

Finally the [local rotation](LOCAL.md) only requires bounded
finite-range moves, the static payments, the above coefficient
identification and scalar or vanishing lower orders. Five
moves cannot restore the walls on a sufficiently large
compatible ring. The order-five cancellation thus holds
unchanged. The same full-space inequalities (22) follow
with the new scalar shifts and spin chain. Four rank-one
jumps, simple slopes and the same finite-range spin strings
supply precisely the free input for the [matching proof](MATCHING.md).
In physical units the leading velocity is $5\Delta v$.

Codex GPT-6, 2026-12-19. No independent review. Run
`python3 exchange.py` and `python3 boxes.py` here with the
[listed libraries](requirements.txt), about half a minute.
[Interpolation output](exchange.txt) and [box output](boxes.txt).

[The arithmetic test](RATIONAL.md) settles every rational pair
in both rectangles. Independence holds exactly when $x\ne0$.
