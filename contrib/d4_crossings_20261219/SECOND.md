# Letting the second wall state participate

**[Proved, fixed-length leading coefficient.]** In
[the four-state interaction](../d4_domain_reader_20261219/JUNCTION.md#physical-bond)
the second allowed wall label can change the transfer
without spoiling its exact quadratic form. Write
$$
  \Omega'=(Y_0X_1-e^{-i\pi/4}Y_1X_0)/\sqrt2 .
$$
Keep the selected $\Omega$, replace
$P_{YX}-|\Omega\rangle\langle\Omega|$ by $g$ times that
operator, and in the source take
$$
      V=V_0|\chi\rangle(\langle\Omega|+r\langle\Omega'|),
                 \qquad g>0,\quad r\in\mathbb R .
$$
Here the source bra is unnormalized. Everything else
can remain as in any of the [asymmetric examples](README.md).
This opens two independent real controls $g,r$ and
generically adds four reversible matrix-unit pairs to
the original 19. It leaves the eight diagonal positions
unchanged, with any optional group field counted separately.
It retains the high hierarchy and still uses four physical
letters.

Assume the same strict spacing at an even $n$, the one-path
ground and Clifford hypotheses of the [payload
calculation](README.md#exact-model-and-payload) and
$L=(n+4)J$, $J\ge3$. Use the same fixed-ring high limit
and then weak limit. In [coefficient (17)](../d4_domain_reader_20261219/PAYLOAD.md#the-first-nonconstant-coefficient)
the only nonscalar change is to use
$$
       B_{g,r}=\int_0^\infty
          (1+r^2 e^{-g\tau}) f_n(\tau) f_0(\tau)^t\,d\tau .       \tag{12}
$$
In particular this gives a continuous positive weight
in the time integral. The individual matrix entries
and the Bloch determinant need not increase with it.

## Derivation

The two displayed wall vectors are orthonormal and both
have eigenvalue $-1$ under $X\otimes S$ of the high
test. The high inverse sees exactly the same wrong
middle pair and exterior data as before. Thus the
[return formula](../d4_domain_reader_20261219/JUNCTION.md#reduction)
replaces the wall projector by
$|\Omega+r\Omega'\rangle\langle\Omega+r\Omega'|$.
At order one the path energies do not change and the
unselected wall costs $g$. The first-order ground
compression still uses the original wall expectation one.

At second order, intermediate states with no excited
wall give the original formula. An excited wall has
to be created and removed at the same junction by
the two insertions, giving a factor $r^2$. With no
excited paths the contribution is scalar. With one
excited path the two operators on that path are the
same real linear combination of terminal operators
after compressing the other path. In the two by two
matrix of contractions for each excited energy, the
diagonal is scalar and the off-diagonal antisymmetric.
The latter cancels even with the shifted denominator.
With two excited paths the same determinant contraction
as before applies, and their positive excitation gaps
$x,y$ now give a denominator $x+y+g$. Adding both wall
channels yields $1/(x+y)+r^2/(x+y+g)$, proving (12).
The directly projected spectator term is unaffected.
There is no assertion here about arbitrary counts from
this extra weight.

## A quadratic touching with the same spacing on both sides

**[Computer-assisted proof.]** Use the original four-bit
[hopping table](README.md) and price, $g=1$ and
$0\le r\le1/10$. There is exactly one transition in
the leading free crossing count in this interval, at
$$
                  r_* = 0.08170082203559246911401780
                            \ \pm 3\,10^{-27}.
$$
Below it the free charges are two, above it they are
one. At the transition each of $k=\pi/2,3\pi/2$ has
one quadratically vanishing eigenvalue in addition to
the remaining linear crossings at other momenta. The
full critical dispersion there is not relativistic.

For the proof use the [speed notation](EQUAL.md#equality-equation)
at $B_{g,r}$ with $w=r^2$. The entries are affine in $w$,
so $q_0,q_2,q_4,d_3$ have degree at most four. The
[verifier](second.py) reconstructs them at five integers
and checks the two independent implementations of the
transfer overlap there. On $0\le w\le1/100$ it checks
$$
 q_0>0,\quad q_2<0,\quad q_2^2>4q_0 q_4,\quad
 \partial_w q_4<0,\quad d_3\ne0 .
$$
Also $q_4$ has opposite signs at the endpoints, positive
first. Thus the polynomial in the squared tangent has
two positive simple roots before this transition and
one after. At equality it is linear with one positive
root. At $\cos k=0$ the relevant pencil, up to a nonzero
smooth factor, is $S+i z K$ with $z=-\cot k$.
Its determinant is $q_4+q_2 z^2+q_0 z^4$ and the
adjugate trace at zero is $d_3$. This gives a simple
kernel and nonzero quadratic coefficient $q_2/d_3$.
The derivative in $w$ is nonzero as well. Each merger
takes place without changing any tape length.
The beta path stays gapped throughout.

Run `python3 second.py` with
[python-flint](requirements.txt) in under one second.
[Output](second.txt). The interval test uses 800 bits
and 130 bisections on $w$. Codex GPT-6, 2026-12-19.
No independent review.

The [physical thermal crossover](MERGER.md)
resolves the $u^{3/2}$ term at the touching and
the $u^2$ contribution of the other simple zeros,
where $u=T/\lambda^2$.

At fixed high axes a [single weak source phase](FIXED_AXES.md)
adds a rank-one term to (12), including to the original
19-pair interaction at $r=0$. This variant uses the
earlier spectator splitting.
