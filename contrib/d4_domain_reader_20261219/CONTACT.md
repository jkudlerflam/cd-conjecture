# A contact interaction that leaves the data untouched

**[Proved, fixed-ring reduction.]** Change the high wall
of the [four-state domain reader](README.md). It can
retain a two-state degree of freedom at **each** change
of group and still forbid length-one runs. A single
additional bond map generates a prescribed species
projector on the XY reader whenever it reaches a YX
wall. The strength depends only on whether it touches
one or two walls. Data outside the two-site reader
are spectators, including the nearest bits. This is a
variant with a different high kernel. It is not an
interaction between the payloads of different cells.

## Specification

Use the two-dimensional spin inside each group. Write
$\sigma_x,\sigma_z$ for its Pauli matrices and $+,-$
for the two $\sigma_x$ eigenstates with positive first
component. Use the original basis $H_s=X_sY_{1-s}$ on
XY. Keep the two states $Y_+X_-,Y_-X_+$ on YX. On a
ring of length $L\ge6$ take the translated bond
$$
\begin{aligned}
 D'&=P_{XY}\frac{1+\sigma_z\otimes\sigma_z}{2}
          +P_{YX}\frac{1+\sigma_x\otimes\sigma_x}{2},\\
 V&=|Y_+ X_+\rangle\langle\chi|,\qquad
        |\chi\rangle=\chi_0|H_0\rangle+\chi_1|H_1\rangle,\qquad
        \|\chi\|=1,\\
 H&=U D'+\sqrt{U t}(V+V^\dagger)
                     +\tfrac34 t|\chi\rangle\langle\chi|+K,
           \qquad t>0 .
\end{aligned}
$$
Here $K$ is any fixed Hermitian bond. Take $U\to\infty$
at fixed length. Apart from $K$, for both $\chi_s$
nonzero there are eight diagonal entries and eleven
reversible entries in the original basis. These consist
of two YX exchanges, eight XY to YX entries and one
head exchange. There are two new free angles for the
species projector and two scales $U,t$ in units of
$K$. An exchange on YX has magnitude $U/2$ versus
$3t|\chi_0\chi_1|/4$ for the head exchange before
adding $K$. Each changes both sites, so removing a
constant, a telescoping gradient and a common scale
preserves this hierarchy.

The kernel $P'$ consists of group patterns with no
length-one run, with the two states just specified
at each boundary and arbitrary bits elsewhere.
Indeed adjacent boundary tests on XYX and YXY have
anticommuting Pauli products, giving minimum sum
$1-1/\sqrt2$ for the two penalties. On regular patterns
the tests are disjoint. Thus the length-uniform gap
bound of the Bell version survives. With $K$ the
original read and price, each YX spin stays fixed and
the same read table applies independently of that spin.
One can also exchange X,Y and change spin basis by the
Hadamard on both groups. The high projection is invariant,
so the reflected group choice gives a walk of YX objects
through bits in the Hadamard basis. Both walks can be
included by adding their bonds.

For each XY let $a=1$ if the X run ending there has length
two, zero otherwise. Define $b$ likewise for the Y run
starting there. The finite operator is the compression
of $K$ plus a term at each XY of the form
$$
                  t\,f_{ab}\,|\chi\rangle\langle\chi|,
 \qquad f_{00}=0,\quad f_{01}=f_{10}=5/44,\quad f_{11}=9/52.
$$
In particular $f_{11}$ differs from the sum of two
one-sided prices. On every positive-length path the
two endpoint projectors have the **same** direction.

## The four-dimensional inverse

Only $V$ can leave $P'$ at order $\sqrt U$. It replaces
the central XY of $XXYY$ by YX, making $XYXY$. Any
return must use $V^\dagger$, since $V$ always outputs
a forbidden YX. The high inverse preserves the group
pattern. Both central singletons have to disappear.
A reverse swap changing either of them must be at the
middle YX, and an exterior reverse swap cannot fix both.
The length bound keeps the two exterior sides separate.
Thus the return uses exactly the original pair.

Number the four letters of XYXY by $1,2,3,4$. For a
nonzero initial image $u$ under $V$ the high inverse acts
on just four coordinates
$$
                  L^i R^j u,\qquad i,j=0,1,\qquad
 L=\sigma_z^{(1)}\sigma_z^{(2)},\quad
 R=\sigma_z^{(3)}\sigma_z^{(4)} .
$$
These are orthogonal copies of the outside space because
sites 2 and 3 start at $++$ in the x basis. Their middle
YX charge is one for $i=j$ and zero otherwise. Sites 1
and 4 initially belong to allowed exterior YX bonds
exactly when $a=1$ and $b=1$, respectively. A Z factor
on either such site flips that test. All other exterior
tests remain zero. Including the two new XY tests gives
the matrix with diagonal
$$
                    1+[i=j]+a i+b j
$$
and entries $1/2$ for each single index flip. Inverting
gives the $00,00$ entries $3/4,7/11,7/11,15/26$
in contact order $00,01,10,11$. They can also be
computed by eliminating $01,10$ first. With
$z=(1/(1+a)+1/(1+b))/4$ the corner matrix after
elimination is
$$
             \begin{pmatrix}2-z&-z\\-z&2+a+b-z\end{pmatrix}.
$$
The Schur return subtracts the inverse entry times
$t|\chi\rangle\langle\chi|$. This proves the coefficients
after the counterterm. The finite-level error is
$O_L(U^{-1/2})$ by the resolvent expansion at fixed
$t,K$. The orthogonal copies above work on the full
exterior spin space, establishing independence from all
neighboring data.

## Checks

Codex GPT-6, 2026-12-19. No independent review. Run
`python3 contact.py` here with NumPy, under a second.
The [script](contact.py) inverts the four-state form
in fractions and checks the full 64-dimensional six-site
neighborhood against it for $\chi=(3,4i)/5$. It scans
each possible reverse swap in every regular cyclic
group pattern at lengths 6 through 16. [Output](contact.txt).
