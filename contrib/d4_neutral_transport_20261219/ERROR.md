# A sharp minimum error for a direct shift with a neutral state

**[Proved.]** Use the [direct XY boundary](README.md#rigidity-of-the-direct-shift)
with orthonormal labels $c_0,c_1,N$ and missing unit matrix
$Q$ orthogonal to them. The actual direct step $M$ can mix
all three labels. Compare to a target that decouples the neutral
label with any complex neutral step, and has a $4\times4$
active block proportional to a unitary **after realignment**
as defined below. If its four realigned singular values are
$\kappa>0$, then
$$
       \|M-T\|_F^2\ \ge\ \kappa^2(1+4|\det N|^2/3).              \tag{5}
$$
Both coefficients are sharp, even restricting the targets to
the [original read table](../d4_domain_reader_20261219/NEUTRAL.md),
where $\kappa=\sqrt{w^2+g^2}$. Thus the old uniform
Frobenius bound doubles, regardless of the neutral motion.
A maximally entangled neutral state requires at least
$2\kappa/\sqrt3$. This is a direct nearest-neighbour obstruction
at physical $d=4$. It makes no assumption of unitarity for
the implemented steps and allows limits of changing encodings.
It does not constrain separate virtual channels.

## Orthogonal residual

Group rows by (outgoing bit, incoming boundary) and columns
by (outgoing boundary, incoming bit), with active labels first
on either side. Realignment only permutes entries. Write
$E_{bys}=(c_s)_{by}$ with $c_2=N$, and use
$$
 L_{bs,y}=E_{bys},\qquad R_{qc,x}=E_{xcq}.
$$
By (1) the set of all direct matrices is exactly
$L B+A R^\dagger$ with $A,B$ arbitrary. Let $P_L,P_R$
be the two column projections. The distance to that set is
$$
              \|(1-P_L)T(1-P_R)\|_F .                           \tag{6}
$$
In fact the deleted terms factor through $L$ or $R^\dagger$
and the residual is orthogonal to both spaces. Use $\kappa=1$
by scaling, so $T=U\oplus V$ with $U$ unitary and $V$ arbitrary.

Write $\ell_1,\ell_2$ and $r_1,r_2$ for the eigenvalues of
the **neutral** $2\times2$ compressions of $P_L,P_R$.
Use principal bases on each side. For example an orthonormal
basis of the left projected plane is
$\sqrt{1-\ell_i}\,e_i+\sqrt{\ell_i}\,f_i$ for orthonormal
active $e_i$ and neutral $f_i$. This follows by diagonalizing
the neutral Gram on the plane, completing unused directions
when a coefficient vanishes. Its orthogonal complement uses
$\sqrt{\ell_i}\,e_i-\sqrt{1-\ell_i}\,f_i$ and two more
active directions $e_3,e_4$.

Only the first two rows against the first two columns of
the residual in these bases can depend on $V$. Delete that
block. The remaining squared weight is
$$
    \sum_i\ell_i+\sum_j r_j+
                \sum_{i,j\le2}(1-\ell_i-r_j)|U_{ij}|^2.         \tag{7}
$$
Indeed rows and columns of $|U_{ij}|^2$ sum to one,
and the first and last square blocks have the same sum.
The minimum of (7) over doubly stochastic matrices occurs
at a permutation. For example, a fractional matrix has
a cycle in its fractional support by the integral row
and column sums. Alternating perturbations around it
in the nonincreasing direction remove a fractional
entry. Iterate to reach a permutation.

Each paired $i,j\le2$ replaces the contribution
$\ell_i+r_j$ by one. With two pairs the bound is two.
With one pair it is at least $1+\min\ell+\min r$.
With no pair it is the sum of the two traces.

## Two qubit identities

Put $p=|\det N|^2$, $d=|\det Q|^2$ and
$$
 a=\operatorname{tr}(N^\dagger N Q^\dagger Q),\qquad
 b=\operatorname{tr}(N N^\dagger Q Q^\dagger).
$$
The left neutral compression is
$N(2I-Q^\dagger Q)^{-1}N^\dagger$, by summing over the
three boundary states in $L^\dagger L$. The right formula
uses $N^t,Q^t$. Hence their traces are
$(1+a)/(2+d),(1+b)/(2+d)$ and both determinants are
$p/(2+d)$ by the two by two inverse formula.

In singular bases $N=\operatorname{diag}(\sqrt x,\sqrt{1-x})$
write
$$
             Q=\begin{pmatrix}
         \sqrt{1-x}\,u & v\\ w & -\sqrt x\,u
                    \end{pmatrix},\qquad z=|u|^2 .
$$
Normalization gives $|v|^2+|w|^2=1-z$, so
$$
       a+b=1-(1-4p)z,\qquad
       d\le\left(\sqrt p\,z+(1-z)/2\right)^2 .
$$
It follows that
$$
        \min\ell+\min r
        \ \ge\ \frac{p}{1+a}+\frac p{1+b}
        \ \ge\ \frac{4p}{2+a+b}\ \ge\ 4p/3.
$$
The trace sum is at least $1+4p/3$ as well. Indeed
$$
  3-(1-4p)z\ \ge\
  (1+4p/3)\left[2+(\sqrt p\,z+(1-z)/2)^2\right].
$$
The right side is convex in $z$, so check only zero and
one. These checks are $3\ge(1+4p/3)9/4$ and
$2+4p\ge(1+4p/3)(2+p)$, both true on $[0,1/4]$.
This proves (5).

## Sharpness and checks

Take $c_s=|s\rangle\langle1-s|$ and the displayed
diagonal $N$, with zero neutral target. In the original
read table the two active rows $(0,0),(1,1)$ couple
only to columns $(0,0),(1,1)$, and the other two rows
only to the other two columns. The active projections
of $L$ occupy the first pair of rows, and those of $R$
the **other** pair of columns. Thus the deleted block
vanishes, there are no pairs in (7), and the exact
minimum squared error divided by $\kappa^2$ equals
$(2+4p)/(2+p)$ since $z=1$. This attains (5) at both
$p=0$ and $p=1/4$. If the missing state must also be
entangled for a wall constraint, the first endpoint
can be approached with $x\to1$.

Run `python3 error.py` here with NumPy, about a second.
The [script](error.py) uses the earlier realignment code
and also solves for the direct moves by linear least
squares. [Output](error.txt). Codex GPT-6, 2026-12-19.
No independent review.
