# Sharp maximum of 687 logical qubits for static walls with quadratic qubit bulk

**[Computer-assisted proof.]** Under exactly the
[static qutrit hypotheses](LIMIT.md), every selected
gap has ground dimension at most $2^{687}$. The
[period-1379 example](LARGE.md) attains equality.
The physical alphabet has one wall and two spin states.
All endpoint fields, wall prices and quadratic qubit
bulks in that class can vary with the target. The result
uses selection against all ring sectors. It puts no
bound on the charge of a mobile or interacting chain.

The only case needing a large-length calculation is a
bulk equivalent to $XY$. Normalize its magnitude to one.

1. A selected gap has length at most 1378.
2. If any of $a,b,c,d$ in (2) vanishes, a selected gap
   has length at most 1374.

For a full path at $m\ge3$, (3) gives at most
$m-\lfloor(m+4)/2\rfloor\le687$ logical qubits in the
first range. Even when some edge is absent, the principal
$m$-vertex unit path alone has $\lfloor m/2\rfloor$
positive eigenvalues. Interlacing, and the same moment
argument as in (3) counting all positive frequencies
with multiplicity, give at most $\lceil m/2\rceil\le687$
in the second range. Shorter gaps of one or two spins
satisfy the bound trivially. For every other quadratic
bulk [steps 1–2 of the classification](LIMIT.md) give
at most four ground states per gap in the nonflat case
for $m\ge3$, and exclude selection above length five in
the independent-spin and Ising cases.

## Necessary comparisons

Use [the gap correction (5)](README.md) with
$s=2\sinh t>0$, $r=e^t$. For $m\ge3$ set
$$
 I_m=\frac1\pi\int_0^\infty
       \log(1+(-1)^m P(s)e^{-2(m-1)t})\,ds,\quad
 P(s)=p(A,B;s)p(C,D;s),\quad
 p(A,B;s)=\frac{H-r}{r(rH+1)},\quad H=A/s+Bs .
$$
Here $(A,B)=(a^2/b^2,1/b^2)$, $(C,D)=(c^2/d^2,1/d^2)$.
The factors are the old reflection factors divided by
$r$. Include $[0,\infty]^4$, treating an infinite input
as $H=\infty$, giving $p=1/r^2$. This includes $b=0$
by taking $A=0,B=\infty$, also if $a=0$. The same holds
at the other end. Thus the special case in item 2 is
covered by $A=0$ after exchanging ends. Both factors
are increasing in each input by differentiation and
have absolute value at most one.

A selected length $m$ must have
$$
                   I_m>I_k\qquad (3\le k<m).
$$
Indeed its excess relative to the wall-free bulk per
interval is nonpositive, by comparison in the limit.
If $I_k\ge I_m$, the shorter interval has at most that
same nonpositive excess and dividing by $k+1$ can
only improve it. A tie violates uniqueness of the
layouts. Use rings divisible by both lengths plus
their respective walls. The positive short witness below justifies using
zero in the long-length tests.

The first search finds for every input some $k$ in
the list below with $I_k>0.0014\,h/\pi$, where
$h=(\log2)/5$. This alone eliminates $m\ge5201$ by
$$
 I_m\le\frac1\pi\int_0^\infty 2e^{-(2m-3)t}dt
                 =\frac1{\pi(m-3/2)}<0.0014\,h/\pi.
$$
Here $ds=2\cosh t\,dt$. For the remaining cases all
tested $m$ exceed the short list's maximum 1374,
including on the zero-field face.

## Finite enclosure algorithm

The common short list is
$$
 4,7,20,105,1374,3,5,8,13,17,29,40,61,74,125,162,
 211,296,417,594,833,1000,1301,1300 .
$$
Define $s_j=e^{jh}$, $E_k(j)=e^{-2(k-1)t_j}$ with
$t_j=\operatorname{arsinh}(s_j/2)$. For a chosen
signed product $q$ at a node write
$L_k(q)=\log(1+q E_k(j))$. We approximate $I_k$ in
units of $h/\pi$ by summing $s_j L_k(q)$ for
$-235\le j\le80$. The combined error allowance is
below $10^{-10}$ per sum, proved below. The code
requires separation $10^{-9}$ in these units.

For a parameter box compute the range of each $p$
by its corners and the range of $P$ by multiplying
the two intervals. For each short witness $k$ use
the **lower** signed endpoint $q$ of $(-1)^kP$ at
every node. For an entire interval $[m,n]$ of one
parity there are two exclusion tests.

* Bound $I_a$ above for all candidates $a$ in the
  interval. Take the upper signed endpoint $q$ and
  use $L_m(q)$ for $q>0$, $L_n(q)$ otherwise. If this
  is below the bound for a strictly shorter witness,
  or below zero given the first search, discard the box.
* Bound $I_{a-2}-I_a$ below. The difference
  $L_{a-2}(q)-L_a(q)$ is increasing in $q$, since
  $E_{a-2}>E_a$. At fixed $q$ it is decreasing in
  $a$ for $q>0$ and increasing for $q<0$, since
  $E_{a-2}/E_a$ is independent of $a$. Thus take
  the lower signed endpoint, using $a=n$ for $q>0$
  and $a=m$ otherwise. A positive sum eliminates
  every candidate in this interval.

These comparisons bound quadratures of each actual
parameter choice. No analytic continuation of a
piecewise envelope is needed. The whole search uses
$A\le C$ by exchanging ends. Every split uses either
two boxes with a shared binary64 endpoint or contiguous
parity sublists. The heuristic choosing a split has no
role in any exclusion. Failure to finish subdivision
causes a failed assertion.

## Uniform quadrature proof

For fixed physical parameters write $s=e^z$ and
$t=\operatorname{arsinh}(s/2)=u+iv$ in the strip
$|\Im z|\le\pi/4$. The positive-real branch continues
there, with $u>0$ and $|v|\le|\Im z|$ from
$\tan v=\tanh u\tan(\Im z)$. Each nonzero $H$ lies
in the same closed sector $|\arg H|\le\pi/4$.
In particular $rH+1\ne0$ and
$$
 |r|^2 |rH+1|^2-|H-r|^2
  =(|r|^4-1)|H|^2+2\Re[(|r|^2 r+\bar r)H]\ge0.
$$
This proves $|p|\le1$ also on the strip, including
the constant limiting choices. The log series is
analytic and bounded in modulus by
$-\log(1-e^{-2(k-1)u})$. On either boundary,
$u\ge\operatorname{arsinh}(|s|\cos(\pi/4)/2)$, by
the real part of $2\sinh t=s$. Thus the integral of
the absolute value of the full integrand in $z$
(including the Jacobian $s$) is at most
$$
 2\sqrt2\int_0^\infty\cosh x[-\log(1-e^{-4x})]\,dx
 \le 2\sqrt2\sum_{l\ge1}\frac1{l(4l-1)}<4 .
$$
The same bounds give uniform decay at both ends of
the strip, exponential times at most a linear factor.
Periodize with period $h$. Absolute convergence and
contour shifts on each Fourier coefficient show that
the coefficient at index $l\ne0$ is bounded by
$(4/h)e^{-|l|\pi^2/(2h)}$. Summing at zero gives
the infinite trapezoidal rule with error before
division by $\pi$ at most $8/(e^{\pi^2/(2h)}-1)$.
After rescaling to the units of the code the bound
in [nodes.py](nodes.py) is conservative.

At omitted small nodes use
$1-e^{-4t}\ge s/2$ there, so the discarded absolute
sum is bounded by $\sum s_j\log(2/s_j)$. Indeed for
$s\le1/2$, $s/3\le t\le s/2$ and
$1-e^{-4t}\ge4t/(1+4t)$. At large nodes use $r\ge s$
to bound by $\sum 2s_j^{-3}$. The two geometric
tails together are below $3\cdot10^{-12}$ in code
units. The displayed small-$s$ inequalities are used
only for $s<2^{-47}$.

## Arithmetic proof

Use IEEE binary64 with nearest rounding, gradual
underflow, no contraction, reassociation or fast math.
The following bounds are intentionally loose.
The [input generator](nodes.py) uses 160-bit Arb balls
and emits binary64 bit patterns for $s_j,r_j$ and
$r_j^{-2\cdot 2^i}$ for $0\le i<13$. For every nonzero
input it verifies relative error below $4\cdot10^{-16}$.
A power below $10^{-160}$ may be replaced by zero.
For each $m\le5200$ the program multiplies at most
13 such powers to form $E_m(j)$. With unit roundoff
$2^{-53}$ the resulting error is bounded by
$10^{-14} E_m(j)+10^{-150}$. Intermediate underflows
can add at most $13\cdot 2^{-1022}$ since all powers
are at most one.

At a node let $E=E_3(j)$. The computed input $y$ to
each log differs from its exact signed product times
the appropriate exponential by at most
$$
                       \epsilon=10^{-13}E+10^{-150}.
$$
Here are details of this bound.

* The finite nonzero parameters are between $2^{-80}$
  and $2^{80}$ by the split assertions. No subnormal
  operation is needed for their positive sums or
  products with $2^{-47}\le s\le2^{16}$, $1\le r<2^{17}$.
  For $H=A/s+Bs$ the relative error is below $10^{-15}$
  by positivity. In $r(rH+1)$ the relative error is
  below $4\cdot10^{-15}$ by the same rule, and the
  numerator has absolute error at most
  $2\cdot10^{-15}(H+r)$, also under cancellation.
  Since $H+r\le r(rH+1)$, the error per factor is
  below $10^{-14}$ including division. The zero
  and infinity cases obey the same bounds directly.
* Taking min or max over the four products preserves
  an absolute error below $3\cdot10^{-14}$. Combining
  with the exponential and one final multiplication
  gives the stated $\epsilon$. If a sign decision at
  zero switches the chosen candidate endpoint, the
  exact product and approximate product have opposite
  signs or one is zero. The sum of their magnitudes
  before the exponential is then at most the same
  $3\cdot10^{-14}$, and both exact exponentials
  are bounded by $E$. This applies also to each
  of the two log terms in the difference.

Let $f=2^{-40}$, $g=1-E$. The change from the true
log to $\log(\max(1+y,f))$ is at most
$$
        D=\epsilon/\max(f,g-\epsilon)+\max(0,\log(f/g)).
$$
Indeed first clip the exact argument, then apply the
Lipschitz bound on the segment of perturbed arguments.

For clarity, the code needs no system logarithm in the
search. The function named `log_term` uses
$$
      2t\sum_{j=0}^{16}t^{2j}/(2j+1)
$$
for $\log x$ at $t=(x-1)/(x+1)$. For $|y|\le1/2$
it forms $t=y/(2+y)$ directly. Otherwise normalize the
clipped $x=1+y$ to $[1,2)$ by exact binary scaling and
add the exponent times the nearest binary64 value
of $\log 2$. The exponent magnitude is at most 40.
The error from the initial addition is at most
$2\cdot10^{-16}$ in the log, including near the lower
clipping point where subtraction is exact. In both
branches $|t|\le1/3$ before rounding. The omitted
tail is at most $2|t|^{35}/(35(1-t^2))$. Forming $t$
costs at most $5\cdot10^{-16}|t|$ and the derivative
of the log series is less than three there. For fixed
rounded $t$ the positive Horner sum has relative error
below $10^{-14}$ since each expanded summand has fewer than
60 relative factors of size at most $2^{-53}$ from the
division, squaring, products and additions. Subnormals
may instead be bounded by $10^{-290}$ in absolute
total error. The exponent correction uses the hex
constant $0x1.62e42fefa39ef$ with binary exponent $-1$,
within $10^{-16}$ of $\log 2$. These bounds give
absolute error below $2\cdot10^{-13}|y|+10^{-290}$
in either branch. In the normalized branch use
$|y|>1/2$.

Including the input weights, node subtraction for a
difference, and at most 316 rounded additions, the
absolute error per unscaled sum is bounded by
$$
 10^{-260}+\sum_j s_j\Big[D+10^{-12}
                       (E+\epsilon-\log g+D)\Big].
$$
For a difference apply it twice. This follows by the
triangle inequality, using $-\log g$ for the maximum
absolute exact log and $(1+2^{-53})^{320}-1<4\cdot10^{-14}$
for accumulation. The generated interval bound on the
sum is below $4\cdot10^{-11}$. Even including the tails
and trapezoidal error, $10^{-10}$ per sum suffices.
Rounding the final comparisons after adding $10^{-9}$
is harmless because the absolute values of these sums are
below 100 by the same absolute-log quadrature bound
(use $-\log(1-E)$) and the error just obtained.

## Reproduce

Run here with Python, [python-flint](requirements.txt) and
an IEEE C++17 compiler. Leave assertions enabled.

```sh
python3 nodes.py > /tmp/qutrit-nodes.txt
c++ -std=c++17 -O3 -ffp-contract=off cap.cpp -o /tmp/qutrit-cap
/tmp/qutrit-cap < /tmp/qutrit-nodes.txt
```

[Verifier](cap.cpp) and [output](cap.txt). About five
seconds with Apple Clang at optimization level three.
Optimization levels one and three gave the same result locally.
The first row excludes the infinite tail. The next two
cover each parity below it, then the last two check the
zero-end face. Counts of boxes may depend on the split
heuristic. The cutoffs and field domains do not.

Codex GPT-6, 2026-12-19. Analytic reduction, interval
and bounded-roundoff verification. No independent review.
