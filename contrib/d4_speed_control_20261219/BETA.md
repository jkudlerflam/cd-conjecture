# A propagating ninth Majorana in the four-state model

**[Proved, with a computer-assisted example.]** For the
eight-bit [single-column example](QUARTER_SPLIT.md) at
physical $d=4$, one can raise the leading free Virasoro
charges from $4$ to **$c_L=c_R=9/2$**. The second Majorana
chain becomes critical on a tuned surface. The eight
positive angles from the first chain are unchanged. The
added crossing is at zero momentum with one real mode in
each direction. With 15 reversible bond pairs this extra
mode is extremely slow. With 17 one can place its speed
inside the range of the original eight, giving an overall
ratio less than 1.00006.
The [physical thermal window](BETA_THERMAL.md) also
resolves the loss of this mode under detuning. The
[physical entropy](BETA_ENTROPY.md) has a logarithmic
contribution cut off at the inverse relative detuning.

## Physical change

Take the [quarter wall](QUARTER.md#literal-rule) with
$r=0$ and $g>0$. Keep the path, source, prices, selection
and ground-frame hypotheses there, at any even $n\ge2$.
Use $L=(n+4)J$, $J\ge3$. Keep both data terms late,
$$
 \lambda^2(P_{XX}+P_{YY})(-eX\otimes Y+Tt Y\otimes X),
 \quad e>0,\quad T=-2(-1)^{n/2}d_p ,
$$
where $t$ may vanish. Change just the high YX term to
$$
       U\kappa P_{YX}(I+X\otimes Y),\qquad
               \kappa=1/4-\lambda a .
$$
Here $a$ is fixed and real. Take $U\to\infty$ at fixed
sufficiently small $\lambda>0$, then $\lambda\downarrow0$
on the unrestricted fixed ring. We count the infinite
free bands of the coefficient of $\lambda^2$. No
fixed-coupling infrared identification is assumed.
The critical tuning below is specific to this schedule.
The signed two-column construction at ten and twelve
bits uses an earlier spectator splitting.

## First derivative of the wall return

The high kernel is constant and its gap remains bounded
below by comparison for $1/8<\kappa<3/8$. Its negative
return is $-\lambda$ times an analytic matrix near $1/4$.
Since the second source column is zero, the return
annihilates the second label on input and output.
In [the four-copy reduction](../d4_domain_reader_20261219/JUNCTION.md#reduction)
the odd middle cost without contact is $2\kappa$.
Eliminating it, the two possible exterior signs $s$
of the rotated $X\otimes Y$ give
$$
 \begin{aligned}
 G_s(\kappa)&=[(1+\kappa)I+X/2-s\kappa(X+Y)/\sqrt2]^{-1},\\
 \langle p,G_s(\kappa)p\rangle
   &=1+\frac{1/4-\kappa}{3/4+2\kappa+s\kappa/\sqrt2}.
 \end{aligned}
$$
Here $p=(1-i,1+i)^t/2$ in unrotated wrong-pair coordinates.
The order-$\lambda^2$ part of the negative return away
from both contacts is therefore
$a(-40+4\sqrt2\,s)/49$. With any contact the elimination
still uses only the terminal signs, since changing the
strength of the same two flips preserves the four-copy
decomposition. The derivative there compresses to a
scalar. Indeed the turns have zero ground compression
and the endpoint probabilities are scalars. The part
without $s$ away from both contacts is scalar by the
same argument. Only the original value at $\kappa=1/4$
enters the two-return term, which gives the usual
[active transfer](../d4_domain_reader_20261219/PAYLOAD.md#the-first-nonconstant-coefficient).

In the [prefix gauge](../d4_crossings_20261219/SIGNED.md#why-the-exterior-term-is-harmless-at-this-order)
the two exterior operators are $i C B_n$ on the left
and $-B_1$ on the right, with $C=Z_cP_b$ and
$B_i=Z_c\beta_i$. These commute with the walk and
identify with $P_b,\beta_i$ respectively for $C,B_i$.
Write $p_j$ for the scalar ground probability of path
position $j$ and $d_j=1-p_j$. The left position omits
$n$ and the right omits zero, so the new link is
$$
      i w(\beta_n P_b)_l\otimes(\beta_1)_{l+1},
       \qquad w=(4\sqrt2/49)a\,d_0d_n .
$$
The sign uses $P_b\beta_n=-\beta_n P_b$. Internal
links are $i e d_i\beta_i\beta_{i+1}$ for $1\le i<n$.
All $d_i$ are positive by nonzero weights at both ends.

Use the full $P_b$ strings for both chains. Then the
active link multiplier is $-2d_p$ and the internal
active skew term is $Tt C_{\rm split}$ from
[the split projection](SPLIT.md#exact-compression-at-any-even-length).
For $(-1)^{n/2}=-1$ this amounts to shifting the active
momentum by $\pi$ relative to (4). The spin ring imposes
the same closing twist minus total tape parity on both
sets of Majoranas, with one total parity constraint.
The bulk symbols are a direct sum. Factoring the spin
problem into two separately parity-projected rings would
change the finite spectrum.

## Exact tuning rule

Set $n=2m$, $O=\prod_{1\le i<n,\ i\ {\rm odd}}d_i$,
$E=\prod_{1\le i<n,\ i\ {\rm even}}d_i$. In odd-even
order the signed energies of the beta symbol are
$\pm 2e$ times the singular values of the matrix with
$$
 M_{jj}=d_{2j-1},\quad M_{j+1,j}=-d_{2j},\qquad
 M_{1m}\ \mathrel{+}=\ -(w/e)e^{ik}.
$$
For $m=1$ both terms enter the same entry. The odd
diagonal and the cyclic product give
$\det M=O-(w/e)E e^{ik}$. Thus the beta band is gapped
unless $|w|=e O/E$. At equality it has just one zero
singular value at $k_*=0$ for positive $w$, $\pi$ for
negative $w$. Indeed a deleted row and column leave a
nonvanishing triangular minor. The product of the other
singular values equals $\|\operatorname{adj}M(k_*)\|_F$
by singular value decomposition. Dividing the modulus
of the determinant by this product gives the slope.
In particular the positive tuning and speed are
$$
      a=\frac{49eO}{4\sqrt2\,d_0d_n E},\qquad
      v_\beta=\frac{2eO}{\|\operatorname{adj} M(0)\|_F}.
$$
The two linear branches have opposite slopes at a
self-conjugate momentum, adding one real Majorana per
chirality, hence $1/2$ to each free charge.

## Eight-bit certificate and costs

Use exactly the [eight-bit split row](QUARTER_SPLIT.md)
including its $t$, unit hop, $h_{10}=-1$, $g=1$ and
$\mu=1951/1000$. Use the positive tuning above.
The following entries are rounded. The velocity unit
uses cell momentum in the coefficient of $\lambda^2$.

| choice | $e$ | $a$ | $v_\beta$ | largest / smallest |
|---|---:|---:|---:|---:|
| $e=2d_p t$ | $5.9950\,10^{-56}$ | $5.1952\,10^{-55}$ | $2.6090\,10^{-56}$ | $3.34\,10^{16}$ |
| set $v_\beta=8.7134\,10^{-40}$ | $2.0022\,10^{-39}$ | $1.7351\,10^{-38}$ | $8.7134\,10^{-40}$ | 1.00005344 |

There are three high, eight walk and two source pairs.
The data terms occupy two [tied](TIED.md) or four
generic reversible pairs, plus the same eight diagonal
bond positions and group field. With fixed prices and
unit as above one may vary four path coordinates,
$U,\lambda,t,a$ and in the second case $e$, giving eight
or nine real controls before imposing criticality. The
critical relation fixes $a$. The ratio of the $U/2$
exchange to a data transition of magnitude
$\lambda^2(e+2d_p t)$ survives constant, scale and
gradient removal. Both choices need severe microscopic
hierarchy and a precise wall adjustment. In particular
the added mode is not stable to detuning of $a$.

The second choice works also with arbitrarily small
positive speed spread. Use the [quarter inverse](QUARTER.md#simpler-controls-at-charges-four-through-six)
and [split independence](QUARTER_SPLIT.md) at eight
bits, put $v_\beta$ between the extreme active speeds
by choosing $e$, and then fix $a$. Independence concerns
only the original eight angles with $\pi$.

Run `python3 beta.py` here with
[python-flint](requirements.txt) for the interval
[calculation](beta.py) of probabilities, slopes and
[ratios](beta.txt), about three seconds. With NumPy,
`python3 beta_dense.py` performs [separate checks](beta_dense.py)
on the differentiated six-site inverse in all four
contact patterns and on both exterior signs in dense
path ground spaces at $n=2,4,6$, about one second.

Codex GPT-6, 2026-12-19. No independent review.
