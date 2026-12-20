# Carrying the pair and triple bound through dyadic splits

**[Proved.]** Use the [moment hypotheses and notation](INTERIOR.md)
and $W$ of [the far-gradient estimate](RESERVE.md). In particular
$A=B^{1/3}$, $K=\lceil\log B\rceil$, $J_1=\lfloor1/\lambda\rfloor$
and $X_s=N_s/s$ on $sJ_1$ sites. Put $Q(x)=C_3x^3+2b\beta x^2$.
Fix a sufficiently large $D$, allowed to depend on the parameter
bounds. Set $Q_0=Q$ on $[0,D]$ and $Q_0(x)=x^2+|w|x$ for $x>D$.
For all dyadic integers $1\le S\le c_0 A$ and some sufficiently
small fixed $c_0>0$,
$$
  Bm/\lambda^3+\beta d/\lambda^2
           \ge \mathbb E Q_0(X_S)+\kappa W/2-C/S .              \tag{DS1}
$$
This includes negative $\beta$, even at coexistence.

## The function to refine

For integer $n\ge0$ define $f(0)=f(1)=0$ by forward second
differences
$$
       \nabla^2 f(j)=6 C_3\min(j,K)+4b\beta .
$$
It agrees with $C_3(n)_3+2b\beta(n)_2$ through $K+2$ and
is everywhere at most this polynomial. Its cubic part is
bounded above by $3 C_3 K n^2$, so on $n>C_0K$ with $C_0$
sufficiently large it is covered by the high-count cost
$c_*n^3$, even after the reduction of that coefficient in
[the reserved estimate](RESERVE.md). In this comparison
keep the signed pair part $2b\beta(n)_2$ on both sides.
Thus [the two estimates (FU1)](UNIT_BOX.md) give
$$
 Bm/\lambda^3+\beta d/\lambda^2
                  \ge \mathbb E f(N_1)+\kappa W-O(1/A).
$$
Use $f_s(n)=s\,\mathbb E f({\rm Bin}(n,1/s))$ so $f_1=f$.
Adding two independent Bernoulli trials gives
$$
 \nabla^2 f_s(j)=s^{-1}\big[6 C_3\mathbb E
             \min({\rm Bin}(j,1/s),K)+4b\beta\big].             \tag{DS2}
$$

## One split including the nonconvex region

Split $2sJ_1$ sites in half. At total count $n$ and left count
$j$ put
$$
 g(j)=f_s(j)+f_s(n-j),\qquad T(j)=g(j)-f_{2s}(n),\qquad
 X=n/(2s),\qquad V=X(1+\min(X,K)).
$$
Under $j\sim{\rm Bin}(n,1/2)$ the mean of $T$ is zero by
binomial thinning. Its second moment is at most $C V^2$.
Indeed by symmetry and (DS2) the difference from a central
value is bounded by
$C s^{-1}(1+\min(X,K))((j-n/2)^2+1)$.
For odd $n$ the two central values coincide, and for even
$n$ the central first difference is bounded by half the
second difference bound. Use the centered binomial fourth
moment $O(n^2)$ for $n\ge1$. At zero the result is immediate.

There is a fixed $M_0$ such that for $X>M_0$ one has
$T(j)\ge-C V$ for **every** $j$. Indeed $g$ is then convex,
since in $\nabla^2 g(j)$ one of $j,n-j-2$ is at least
$n/2-1$. For a binomial of mean $y$,
$$
    \mathbb E\min(Z,K)\ \ge\
    \mathbb E\frac{Z}{1+Z/K}\ \ge\ \frac{y}{1+(y+1)/K}
$$
by Cauchy-Schwarz and the second moment. For $K$ sufficiently
large this offsets both negative terms in (DS2) uniformly
at those means. The central value of $g$ therefore gives
a lower bound, within $CV$ of the average. For $X\le M_0$
we only need the crude pointwise lower bound $-C s$ from
the same second difference calculation.

In the bosonic embedding let $P$ project the parent onto
its constant-mode Fock space, and write a purification as
$P\psi+(1-P)\psi$. The first term contributes zero to the
expectation of $T$ by the conditional binomial identity.
Since
$$
     \|T P\psi\|^2\le C\mathbb E V^2\le C
$$
by (IM2), the cross term costs $O(\sqrt{\delta_s})$,
where $\delta_s=\|(1-P)\psi\|^2\le C(s^3/B+s\lambda)$
by [the mode estimate](GROWING.md). On the error vector
at high counts the negative contribution is at most
$C\sqrt{\delta_s}$ by Cauchy-Schwarz using $V$ and the
same moment bound. Here $P$ commutes with total count,
so every sector weight of either vector is at most the
original weight. At bounded $X$ use (RF1) to control the
error vector's weight before multiplying by $Cs$. Thus
$$
 \frac{\mathbb E f_s(N_s)}{s}
 \ge \frac{\mathbb E f_{2s}(N_{2s})}{2s}
  - C\left(\frac{\sqrt{\delta_s}}s+
                   s\lambda+\frac{s^3}{B}(W+1/A)\right).        \tag{DS3}
$$
This argument uses the actual quantum state. It assumes no
independence between the two halves.

Summing over dyadic $s<S$ costs at most
$$
  C\left(\sqrt{S/B}+\sqrt\lambda+S\lambda+
                  \frac{S^3}{B}(W+1/A)\right).
$$
Choose $c_0$ small enough that the $W$ cost is at most
$\kappa W/2$, since $A^3=B$. All other costs are $O(1/A)$.

## Evaluation at the last scale

For $x=n/S\le D$ and $Z\sim{\rm Bin}(n,1/S)$,
$\mathbb E f(Z)$ equals
$$
     C_3(n)_3/S^3+2b\beta(n)_2/S^2 +O_D(1/A)
                 =Q(x)+O_D(1/S).
$$
Indeed the lost cubic tail above $K$ is bounded by
$C\,\mathbb E[Z^3;Z>K]\le C_D e_{\rm nat}^{-K}$ using
the binomial exponential moment at exponent two.
For $x>D$, the cubic part of $f(j)$ for $j\ge8$ is at
least $c j^2\min(j,K)$ by summing its second differences
over an interior quarter. With probability at least
$1-4/x$ one has $Z\ge x/2$ by the variance bound.
The signed pair part has expectation bounded below by
$-2b|\beta|x^2$. Hence $\mathbb E f(Z)\ge x^2+|w|x$
for large enough $D,K$. This proves (DS1).

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
