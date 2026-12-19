# The tilted thresholds separate at arbitrarily weak hopping

**[Proved, with exact series arithmetic.]** Use the complex
first hop $a+ib$ of [the tilted gas](TILT.md), $a,b\ge0$.
This time keep the real part **fixed** while varying $b$.
For $v>0$ small set
$$
  a=4v(1+v^2)\sqrt{\frac{1+3v^2}{1+2v^2}},\qquad
  S_0=\sqrt{1-a^2/16},\quad T_0=-E_2(a,0),\quad
  b_*=\frac{T_0-4-a^2/2}{4S_0}.
$$
The reference tilt $b_*=2v^4-5v^6+27v^8/4+O(v^{10})$
uses just the symmetric binding and the first-order splitting
of the atomic valleys.

* There is a unique global dimer unbinding threshold in $b$,
  $$ b_2=b_*+3v^{12}+O(v^{14}). $$
  In particular $E_2=2E_1$ for every $b\ge b_2$.
* For each fixed $0<\alpha<81/8$ and all sufficiently small $v$,
  throughout $b_2\le b\le b_*+\alpha v^8$ there is a bound
  trimer with
  $$
         3E_1-E_3\ge (81/2-4\alpha)v^8-O(v^{10}).
  $$

Thus the [preemption](TILT.md) survives down to arbitrarily
small $a$, and the shift of the true dimer crossing from
$b_*$ is of strictly smaller order than the certified
trimer window. The upper endpoint for the trimer is a
sufficient test and need not be the actual threshold.

## Locating the pair crossing

For $a,b$ small the atom minimum has $\cos k=-t$,
$\sin k=-\sqrt{1-t^2}$ with $t$ the analytic solution of
$$
       4(t-a/4)+bt/\sqrt{1-t^2}=0.
$$
This minimizes the strictly convex function of $t$ obtained
by choosing the favourable sine. Thus the parametrization
in [the pair test](TILT.md) holds with $h=b/\sqrt{1-t^2}$.
Use $T=-2E_1$, $q^2=1-s^2$, $B=2-4s^2$ and $D,F,Q$ there.

For $v,b\to0$ only $s\to0$ can obstruct the free-pair
inequality. In fact as $q\to0$, with $x=D-2$ one has
$$
   T-4+8q^2(1-q^2)=x(1-B^2/(2D))+F .
$$
Consequently $x\asymp T-4+q^2$ there and
$Q=(x+4q^2)^2/D=o(F)$. On compact subsets of
$0<s<1$, $FQ$ stays bounded away from zero while
the first hop tends to zero. Near $s=0$, $Q>F$ and
the necessary and sufficient test is nonnegativity of
$$
   J(s)=G(T,s^2)-4(a\sqrt{1-s^2}+bs)^2,\qquad G=FQ .
$$
All quantities here are analytic near the origin of
$(v,b,s)$. At $(T,s^2)=(4,0)$,
$G_T=8$ and $G_{s^2}=64$ by implicit differentiation.
Thus $J$ is strictly convex near zero with a unique local
minimum at $s_0\ge0$ since $J'(0)=-8ab$. This minimum
is analytic in $v,b$ by the implicit function theorem.
Its derivative in $b$ at the origin is 32, so the local
crossing is unique and the safe side has larger $b$.
At $b=0$ the [symmetric pair](README.md) binds.

For completeness this gives the only crossing even allowing
large $b$ when $v$ is small. At $a=0$, $b>0$ the relative
form at the atomic threshold is the $a=b=0$ form plus a
nonnegative nearest-neighbour kinetic energy, after removing
the energy shift of $-2b$ per atom. The former is nonnegative
by the square completion with $D=2$ and zero first hop.
The latter has no square-summable zero vector in any pair
fibre. For example, after a phase change it is a compression
of the free nearest-neighbour Laplacian on the two particles,
whose fibre symbol has at most isolated zeros. Thus the
test (32) is strict wherever $Q>F$ since equality there
gives a square-summable zero mode. Where $Q\le F$ equality
would require $q=t=0$, but then $Q=(D-2)^2/D<F$.
This gives strictness uniformly on compact positive $b$
intervals. Finally $F\sim T$ and $Q=O(\sqrt T)$ uniformly
as $b\to\infty$. The criterion applies at $a=0,b>0$
by its same proof since $T>4$.

## The cancellation through degree ten

At $b=b_*$ the stationarity equations give
$$
    t=a/4-v^5/2+O(v^7),\qquad s_0=v^5/2+O(v^7).
$$
For the second equality use $s_0=8ab/(128+O(v^2))$.
Both errors affect the minimum test only at $O(v^{14})$
by stationarity. Inserting the displayed approximations in
$$
 T=4+a^2/2-8(t-a/4)^2+4b\sqrt{1-t^2}
$$
and in $J$ gives $J(s_0)=-96v^{12}+O(v^{14})$ by
[exact rational series](split.py). The script solves the
implicit equation for $D$ by Newton iteration from
$D=2+4v^2$, which is exact for $T=T_0,\ s=0$ and already
agrees through first order at the shifted arguments.
The three iterations double the order of accuracy each time.
Since the minimum derivative in $b$ is $32+O(v^2)$ by
analyticity and evenness under $(v,s)\mapsto(-v,-s)$,
this proves the claimed expansion of $b_2$.

## A variational comparison at the actual threshold

Use the **complex conjugate** of the symmetric
[seven-wave trial](WEAK.md), with the same $v$. At $b=0$
its energy is
$$
 E_1(a,0)-T_0-(81/2)v^8+O(v^{10}).
$$
At fixed $v$ the expectation is affine in $b$. The slope
is $-2S_0+(9/2)v^6+O(v^8)$. To check this, evaluate
on the original wave with conjugated hopping. In the
notation of the [sign check](WEAK.md), the three forward
factors $if$ get hopping $a+ib$ and the three backward
ones get $a-ib$. Replace the form multiplier by
$2S_0+\sum_{\rm back} f-\sum_{\rm forward} f$.
The [exact check](split.py) finds first powers 132 and
126 in the cleared numerator and norm with coefficient
ratio $-9/2$ in $w=iv$. This gives the stated real slope.

For $b=b_*+O(v^8)$ the atomic energy is
$E_1(a,0)-2bS_0+O(v^{10})$ since $t-a/4=O(v^5)$.
Subtracting the trial energy from $3E_1(a,b)$ gives
$$
         (81/2)v^8-4S_0(b-b_*)+O(v^{10}).
$$
The errors are uniform over the indicated tilt interval.
Since the pair is already unbound, this proves strict
separation from every three-particle breakup.

Run `python3 split.py` with [python-flint](requirements.txt).
[Output](split.txt), under one second. Codex GPT-6, 2026-12-19.
No independent review.
