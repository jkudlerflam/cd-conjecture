# A hierarchy of shifts of the paired five-state momenta

**[Proved, finite matrices at any even size.]** Use
[(19)–(23)](PROFILES.md), with $n=2m\ge2$. The two real
matrices to compare are the internal skew path in those
coordinates and the skew derivative of the intercell link.
For a list of real heat profiles let brackets denote
pairing by integration, so $[A,B]_{ij}=\langle A_i,B_j\rangle$.
Define
$$
 \begin{aligned}
  G_a&=[F^a,F^a],\qquad K_a=([D^a,F^a]-[F^a,D^a])/2,\\
  P_a&=\operatorname{diag}(a^{s_i}),\quad
  J_a=P_a W P_a,\qquad W=tR(t)J R(t)^t .
 \end{aligned}                                                   \tag{24}
$$
Here $J$ is the unit skew path of [(18)](INDEPENDENT.md),
$W$ is independent of $t$ and $G_a$ is positive definite.
For all sufficiently large real $a$ let $\lambda_j$,
$j=0,\ldots,m-1$, be the increasing positive generalized
eigenvalues of $iJ_a$ relative to $G_a$, and $v_j$ the
corresponding vectors of $G_a$-norm one. We prove simplicity,
and that the real functions
$$
                        b_j(a)=v_j^*i K_a v_j                 \tag{25}
$$
are linearly independent over $\mathbb Q$ on every tail.
The large $a$ regime only tests an algebraic identity. It
will permit a statement near the original carrier price.

## Ordered pairs of axes

Order the rows in pairs $(E_j,O_j)$. Their successive
weights are $0,3,4,5,\ldots,n,n+1$. The skew matrix $W$
has only even-to-odd and opposite entries, since the
original path is odd under reversal. Put $C_{jk}=W_{E_j,O_k}$.
Direct multiplication in (19) gives
$$
 B_{jk}=[k=j+1]-[k=j-1]-[k=j=m-1],\quad
 C_{0k}=B_{0k}/2,\qquad C_{jk}=(B_{jk}-B_{j-1,k})/4\quad(j>0).
$$
Every trailing principal block of $C$ is invertible.
For each $j$ solve for a real list $w$ with $w_{<j}=0$,
$w_j=1$ and $(Cw)_{>j}=0$. Then $(Bw)_i=c$ is constant
for $i\ge j$, using $w_{j-1}=0$ and
$w_m=-w_{m-1}$ as boundary conventions. Thus
$$
 w_{j+2r}=1+rc,\qquad w_{j+2r+1}=(r+1)c,\qquad
                  c=-1/(m-j) .                                \tag{26}
$$
Only indices less than $m$ are retained. Replacing the
initial one by zero gives only the zero solution, proving
invertibility of the tail after $j$. The full matrix is
invertible since additionally $(Cw)_0=0$ would impose
$c=0$ when starting at zero index. In particular all
trailing blocks of $W$ comprising whole pairs are invertible.
Moreover
$$
               H_j=\sum_{i\ge j}h_i w_i\ne0 .
$$
In each consecutive pair starting at $j+2r$ the first
coefficient in (26) is positive and at least the absolute
value of the second. All $h_i=2i+1-n$ are negative with
strictly decreasing magnitudes. Every such pair and any
last unpaired term give a negative contribution.

## The generalized eigenvectors

Write $G$ for the limit of $G_a$ given by (23), restricted
to the ordered weights. It is positive definite by independence
of the monomials times the common exponential. Set
$M_j=a^{e_j+o_j}$. Then
$$
                     \lambda_j/M_j\longrightarrow c_j>0.       \tag{27}
$$
To prove this, fix $j$, split the list into the lower pairs
$I=\{0,\ldots,j\}$ and the higher pairs $H$ and take
$\lambda=M_j z$ with real $z$ near a nonzero fixed number.
In $iJ_a-\lambda G_a$ divide the higher rows and columns
by their powers in $P_a$. The high block tends to $iW_{HH}$
since $M_j/a^{2e_{j+1}}\to0$ when $H$ is nonempty.
Eliminating the high block gives on the lower pairs
$$
 iP_{a,I} W^{\rm sc} P_{a,I} -\lambda (G_a)_{II}+o(M_j),
$$
where $W^{\rm sc}$ is the Schur complement of $W_{HH}$.
Indeed the two mixed errors from the off-block metric
are $O(M_j a^{o_j-e_{j+1}})$, the term with two metric
factors is $O(M_j^2 a^{-2e_{j+1}})$, and changing the
scaled inverse costs $O(M_j a^{2o_j-2e_{j+1}})$.
For an empty high block the formula is exact.

After division by $M_j$ only the last pair of the skew
part survives. Its entry $d_j$ is nonzero by the trailing
block tests. On the lower pairs eliminate the indices
strictly below $j$ in the limiting pencil. The resulting
two by two pencil is
$$
       i d_j\begin{pmatrix}0&1\\-1&0\end{pmatrix}-z\,G^{(j)},
$$
where $G^{(j)}$ is the Gram of $\phi_{e_j},\phi_{o_j}$
after orthogonal projection off all lower pairs.
Its roots are $\pm |d_j|/\sqrt{\det G^{(j)}}$.
The convergence on real compact intervals avoiding zero
and the simple sign changes give a root near each. The
scales are separated, so these exhaust all $2m$ eigenvalues,
proving simplicity and (27).

In the same limit the normalized eigenvector $v=v_j$
has vanishing high components by the scaled high equation.
Its limiting lower components are fixed up to common phase.
The combination of the limiting functions with those
components is orthogonal to the earlier pairs. Writing
$v_e,v_o$ for its two last components on $I$, one has
$$
       |\operatorname{Im}(\bar v_o v_e)|\ \longrightarrow\
                           1/(2\sqrt{\det G^{(j)}}).            \tag{28}
$$
This follows by testing the limiting two by two equation
on the normalized vector. The sign is fixed by $d_j$.
These conclusions apply by subsequences without any phase
convention.

We need two additional estimates with weights. The $E_i$
rows for $i>j$ give
$$
 \sum_k C_{ik}a^{o_k} v_{O_k}=O(M_j/a^{e_i})=o(a^{o_j}),
$$
as the normalized vectors are bounded. Dividing by $a^{o_j}$
and solving the tail system gives, including $i=j$,
$$
    a^{o_i}v_{O_i}=a^{o_j}(w_i v_o+o(1))\qquad (i\ge j).         \tag{29}
$$
The earlier weighted components are $o(a^{o_j})$ directly.
The $E_0$ equation then shows
$$
                         (G_a v)_{E_0}=O(a^{-e_j}).              \tag{30}
$$

## The shifts and the two coincident powers

By (24), up to a common sign $b_j$ is the imaginary part
of $v^*[D^a,F^a]v$. Insert (22) and (29). The even rows
cost at most $O(a)$. For $j=0$ the first term of the odd
rows, divided by $a^3$, gives
$2H_0\bar v_o (G_a v)_{E_0}+o(1)$. In its imaginary
part only the limiting $G_{00}v_e$ component matters.
For $j>0$ the entire first term of the odd rows is $O(a)$
by (30), since $o_j-e_j=1$. The next term divided by
$a^{o_j-2}$ gives
$$
           8H_j\bar v_o\left\langle\phi_2,
                                      \sum_i v_i F_i^a\right\rangle+o(1).
$$
The higher-order errors in (22) are bounded in this expression
by $O(a^{-2})$ using (29). In the limit the coefficient
of $v_e$ in the inner product is
$g_j=\langle\phi_2,(1-\Pi_{<j})\phi_{e_j}\rangle$,
where $\Pi_{<j}$ projects onto the lower pairs. Again
the $v_o$ term makes no imaginary contribution. We obtain
nonzero signed leading coefficients with magnitudes
$$
 \begin{split}
 \lim_{a\to\infty}|b_0|/a^3&=|H_0|G_{00}/\sqrt{\det G^{(0)}},\\
 \lim_{a\to\infty}|b_j|/a^{2j+1}
           &=4|H_j g_j|/\sqrt{\det G^{(j)}}\quad (j>0).          \tag{31}
 \end{split}
$$

For nonvanishing of $g_j$, its numerator after multiplying
by the lower Gram determinant is a minor with the same
lower indices on both sides and one added row 2 and column
$e_j$. All minors with distinct increasing indices on
each side are positive. To see this, integrate the product
of the two monomial determinants over increasing positive
times with the common positive weight in (23). Expanding
both determinants and permuting the time variables gives
the Gram minor. Each determinant with increasing exponents
and arguments is positive. It cannot vanish, since a
combination of $k$ powers has at most $k-1$ positive zeros
by dividing by its least power and applying Rolle's theorem
inductively. Its sign follows by taking widely separated
increasing arguments so that the identity term dominates.
Restoring any row permutation therefore gives $g_j\ne0$.

The only coincident powers in (31) are at $j=0,1$
when $m\ge2$. Their coefficient ratio is irrational.
Indeed all factors apart from the square roots are
nonzero rationals and
$$
  \det G^{(1)}=\det G_{\{0,3,4,5\}}/\det G^{(0)}.
$$
The four-index determinant here is not a rational square.
Put $x=2\ell-1=4n+3$ and use rising factorials $(x)_r$.
Removing equal rational row and column factors in (23)
and a common rational scalar to the fourth power, the
square class is the determinant of $((x)_{r+s})$ at the
four indices $0,3,4,5$. Direct expansion gives
$$
 240 x^3(x+1)^3(x+2)^3(x+3)^2(x+4)^2(x+5)^2(x+6)
                                             (5x^2+20x+21).    \tag{32}
$$
For even $n$, $x\equiv3\pmod8$. The powers of two from
240 and $(x+1)^3$ have even exponents. The last factor is
$5(x+2)^2+1\equiv6\pmod8$, so its exponent is odd.
All remaining exponents of two are even. This proves
irrationality. In any rational linear relation first
remove the higher distinct powers in decreasing order,
then use irrationality for the last two. For $m=1$ use
only the first line of (31). This proves (25)'s
independence assertion for every even length.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.

## Checks

Run `python3 slopes.py` with [the dependencies](requirements.txt),
about one second. The [script](slopes.py) expands (32)
exactly and tests (26) against the physical path through
64 bits. It also uses the full rational heat integrals
at $a=10^3,10^5$ and 150-decimal-digit diagonalization
to compare (27), (31) including their leading constants
at every even size through ten. This last test is numerical.
[Output](slopes.txt).
