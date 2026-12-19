# The derivative that distinguishes the two orientations

**[Proved, analytic transfer calculation.]** Use the
[interchanged five-state legs](TRANSFER.md) at even $n=2m$,
replacing the common scalar 4 by $a\ge4$. Fix $a$ while
expanding at $t=0$. The left path has scalar end additions
$(t,2t)$ in spatial order and its far turn at the left end.
The right path has $(0,t)$ and its far turn at the right end.
The flip hop and both turn strengths equal $t$ after
interchange. We work before restoring the staggered signs.
All large-$a$ calculations here are tests of rational
function identities at fixed $n$.

Write $l_j,r_j$ for the two real heat profiles at physical
edge $j+1$, $0\le j<n$, **divided by $2t^2$**, without
the species correlation. Fix the common sign by the
[positive numerator convention](BAND.md#restoring-the-missing-rank).
Their pairing matrix, times $4t^4$ and the correlation,
is $T$ of [(18)](INDEPENDENT.md). Let $x=s+a$ for the
Laplace variable $s$. For either list $f$ use the real
row change $R(t)$
$$
 A_j=(f_j+f_{\bar j})/2,\quad \bar j=n-1-j,\qquad
 E_0=A_0,\quad E_j=(A_j-A_{j-1})/2\ (1\le j<m),\qquad
 O_j=(f_j-f_{\bar j})/(2t)\quad(0\le j<m).                     \tag{19}
$$
This is invertible at $t>0$. Write $L,R'$ for the resulting
profile lists (the prime labels the right list, not a
derivative). Both are analytic at zero, with common
value $F$. Use $U_{-1}=0,U_0=1,U_{r+1}=xU_r-U_{r-1}$.
In Laplace coordinates the rows of $F$ are
$$
 F_{E_0}=\frac{U_{n+1}+2U_{n-1}}{U_{n+1}^3},\quad
 F_{E_j}=\frac{U_{n-1-2j}}{U_{n+1}^3}\ (j>0),\qquad
 F_{O_j}=\frac{U_{n-2-2j}}{U_{n+1}^3}.                         \tag{20}
$$
These are independent by degree. Define
$$
 \ell=2n+2,\quad e_0=0,\quad e_j=2j+2\ (j>0),\quad o_j=2j+3,
 \qquad h_j=2j+1-n .
$$
The leading powers of $1/x$ in (20) are $\ell+e_j,\ell+o_j$
respectively, all with coefficient one. The difference
$D=\partial_t(L-R')|_0$ has the following more asymmetric
expansion:
$$
 \begin{aligned}
 D_{E_j}&=O(x^{-\ell-e_j+1}),\\
 D_{O_j}&=2h_j F_{E_0}+8h_j x^{-\ell-2}
             +O(x^{-\ell-4})+O(x^{-\ell-o_j-1}).
 \end{aligned}                                                  \tag{21}
$$
Keeping the second term matters because the first is
orthogonal to several limiting eigenvectors.

## Scalar endpoint variations

Temporarily take scalar end additions $(b,c)$ independently
of $t$. The normalized profiles are even analytic functions
of $t$. In the terminal Clifford calculation, to select the
vector difference of the two turns one needs an odd number
of flip insertions and an odd number of turns. This follows
also by the [terminal recurrence](TRANSFER.md#terminal-numerators),
where the vector numerator is odd in the flip parameter
and the signed difference is odd in the turn. A uniform
positive path gap gives convergence in time $L^2$, by
expanding finite matrices with a small norm perturbation
and an exponential bound. Their transforms are rational
and the expansions may also be used at large complex $x$.

At degree zero in these two insertions after normalization,
use [the one-flip one-turn formula](BAND.md#restoring-the-missing-rank).
It is independent of the choice of far end and reads
$$
 \frac{P+2(U_j+bU_{j-1})(U_{n-1-j}+cU_{n-2-j})}{P^3},
 \qquad P=U_{n+1}+(b+c)U_n+bcU_{n-1}.
$$
On each $O_j$ the numerator after the row change is
$(c-b)U_{n-2-2j}/t$ by the Chebyshev recurrence.
For $E_j$ with $j>0$ it is
$(1+bc)U_{n-1-2j}+(b+c)(U_{n-2j}+U_{n-2-2j})/2$.
These identities result by subtracting consecutive products
using $U_{i+1}=xU_i-U_{i-1}$. For instance the coefficient of $b$ before
averaging with the reflected row is $U_{n-2j}$,
while the coefficient of $c$ is $U_{n-2-2j}$.
On $E_0$ the leading term is monic of
degree $n+1$ independent of $(b,c)$.

Now put $(b,c)=(t,2t),(0,t)$ respectively. Thus
$(c-b)/t=1$ on both sides and the common limit is (20).
On the odd rows one derivative costs an extra inverse
power of $x$ through $P$. On even rows the derivative
can increase the numerator degree by one. This proves
the even-row estimate and accounts for the last error in (21).
The higher insertions start at $t^2$ before (19), so only
their quadratic term at **zero** scalar endpoint additions
can enter the remaining odd-row derivative.

## Counting the first two lengths

At zero scalar endpoint additions let $C_j$ be the
coefficient of $t^2$ in the normalized left profile.
The right list at that order is the reversed list, by
the [recurrence](TRANSFER.md#terminal-numerators).
Hence the remaining derivative on $O_j$ is
$C_j-C_{\bar j}$, since the two contributions cancel
the factor two in the denominator of (19).

In the part linear in the far turn, differentiate the
inverse with respect to the far diagonal. The product
of the two corner blocks, up to the turn sign, results.
Write $g$ for the flip strength and $E_i^*=I-g\Gamma_i$
for the matrix of a step after reversing the hopping sign
(the star here is just a label). Starting at the far end,
the shortest corner has ordered product
$E_n^*\cdots E_1^*$ times $x^{-n-1}$. At two extra steps,
one of the edges is crossed three consecutive times.
There is precisely one such walk per edge. Therefore
through relative order $y=x^{-2}$ the two-corner product
is obtained by replacing each step in the shortest product
and its reverse by
$$
       E_i^*+y(E_i^*)^3=uI-v\Gamma_i,\qquad
       u=1+(1+3g^2)y,\quad v=g+(3g+g^3)y .
$$
This uses the same edge order on the two sides in reverse.
The far-turn operator commutes with all $\Gamma_i$ in
this representation. After normalization, the vector
coefficient at $j+1$, omitting $x^{-\ell}$, is
$$
     \frac{uv}{g}(u^2+v^2)^j(u^2-v^2)^{n-1-j}+O(y^2).
$$
Indeed each inner sandwich multiplies the scalar by
$u^2+v^2$, the selected sandwich produces the vector,
and each outer one multiplies it by $u^2-v^2$.
The common turn and vector signs cancel. At $y=0$ the
coefficient of $g^2$ is $h_j$. The logarithmic derivative
in $y$ there is
$$
 4(1+g^2)+2j\frac{1+6g^2+g^4}{1+g^2}
         +2(n-1-j)(1+g^2).
$$
Its constant is $\ell$, and the difference of its $g^2$
coefficients at $j,\bar j$ is $8h_j$.

The other possible quadratic contribution after normalization
has three turns and one flip. At its shortest length, two steps
longer than the first path, all three turns occur consecutively
at the far end. The flip may occur on either crossing of
each edge. Its coefficient is therefore independent of $j$
and drops out. All remaining lengths add at least four
steps, since the number of ordinary edge traversals on a
closed path is even. Setting $g=t$ gives
$$
  C_j-C_{\bar j}
    =x^{-\ell}\big[2h_j+(2\ell h_j+8h_j)x^{-2}+O(x^{-4})\big].
$$
Since $F_{E_0}=x^{-\ell}(1+\ell x^{-2}+O(x^{-4}))$,
this proves (21).

## Rescaled Gram matrices

Give $E_j,O_j$ the weights $e_j,o_j$ and write $s_i$
for either weight. In a Laplace profile of row $i$ replace
$x$ by $a(1+z)$ and multiply by $a^{\ell+s_i}$. Denote
the resulting lists by $F^a,D^a$. Along the imaginary axis
of $z$, equivalently in heat $L^2$ after inverse transform,
put $\phi_k=(1+z)^{-\ell-k}$. Then
$$
 \begin{aligned}
 F_i^a&=\phi_{s_i}+O(a^{-2}),\qquad D^a_{E_j}=O(a),\\
 D^a_{O_j}
   &=a^{o_j}\{2h_j F^a_{E_0}+8h_j a^{-2}\phi_2+O(a^{-4})\}.
 \end{aligned}                                                  \tag{22}
$$
Indeed all large-$x$ remainders are expansions of fixed
rational functions and $|1+z|\ge1$. Their inverse power
bounds are square-integrable on this line. The scalar
pairing is the ordinary time integral by Plancherel.
The limiting Gram entries are
$$
   G_{rs}=\langle\phi_r,\phi_s\rangle
    =\frac{(2\ell+r+s-2)!}
       {2^{2\ell+r+s-1}(\ell+r-1)!(\ell+s-1)!}                 \tag{23}
$$
by the elementary heat functions
$e^{-u}u^{\ell+r-1}/(\ell+r-1)!$.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.

Run `python3 profiles.py` with python-flint, a few
seconds here. The [script](profiles.py) works directly
with the signed recurrence truncated beyond degree four
in the small parameter over the rational polynomial ring.
It checks (20) and both parts of (21).
[Output](profiles.txt).
