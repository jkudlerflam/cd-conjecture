# A reflected charge-two example with a single source column

**[Computer-assisted proof, leading band.]** In the
[fixed-axis bond](FIXED_AXES.md) use the following walk
and controls in the displayed energy units,
$$
       h=\begin{pmatrix}-5&2\\2&-5\end{pmatrix},\qquad
       m=-2,\quad F=0,\quad \mu=8,\quad e=1,\quad g=1,\quad r=0 .
$$
Here $g$ is the wall gap. With the exterior coefficient
specified below this one-site invariant four-state
nearest-neighbour interaction gives $c_L=c_R=2$ with
a double zero at each of $0,\pi$ and four simple zeros.
This attains the [one-link bound](../d4_domain_reader_20261219/ONE_LINK.md)
without using the second source or sending the read
to zero. It is a single member, with no fixed-coupling
CFT claim.

Use all sectors, $L=8J$, $J\ge3$, the high limit then
the weak limit at fixed size and the infinite chain of
the first active coefficient. Tying the hop entries
and setting $m=-h_{01}$ leaves one free walk ratio.
With the wall gap and spectator fixed, the family can
be parametrized by this ratio, price, phase slope and
two scales after fixing energy units. There are 19
reversible pairs and eight diagonal bond positions
generically. The high exchange relative to the ordinary
hop is $U/10$ even after shifts and gradients. The
phase slope must be tuned exactly and is very small.
The [original four-bit example](README.md) avoids
this tuning with an asymmetric walk.

## Exact tuning and verification

Let $B$ be the ordinary transfer in the specified
units and $X=u_4u_0^t$ the [exterior matrix](TILT.md).
With $p(A)=\operatorname{Pf}(A-A^t)$ set
$$
       \tau=-\frac{p(B)}{p(B+X)-p(B)}
                \simeq -3.0174423612111\,10^{-7}.
$$
Use this exact value in the source slope of
[the fixed-axis rule](FIXED_AXES.md#physical-changes),
about $2.641\,10^{-11}$. The Pfaffian is affine in
the change since the skew part of $X$ has rank at
most two. Its initial value and slope are both nonzero.

At slope $7/15$ the four-bit path energy below
$-11.75633$ selects four bits strictly with price 8.
The [rational pivot inequalities](README.md#terminal-polynomials)
exclude competitors below length 18 and the row bound
suffices thereafter. Uniform groups have density zero.
On this path the transfer and both exterior vectors
are enclosed by the [frame and direct Clifford methods](FIXED_EIGHT.md#checks).

Write $B+\tau X=S+A$ with symmetric and skew parts.
For $x=\tan k$ evaluate
$$
             \det(i A+x S-y I).
$$
At $y=0$ this is even in $x$, with zero constant
term by the exact tuning. The coefficients of $x^2$
and $x^4$ are strictly positive and strictly negative
respectively. This gives a simple zero at
$k/\pi\simeq0.17349842$, its negative and both
half-period partners. At the origin $iA$ has nullity
two by the nonzero quadratic coefficient and skew
symmetry. The degree-two homogeneous part of the
determinant thus gives the two slopes by setting
$y=v x$. Both are nonzero with opposite signs.
Counting all the linear modes gives the stated
leading free Virasoro charges.

Run `python3 mirror_four.py` in this folder with
[python-flint](requirements.txt) and NumPy in under
a second. The [verifier](mirror_four.py) uses 768-bit
balls, interpolates the characteristic coefficients
at five integers and checks agreement of both methods.
In the [spin speed convention](MATCHING.md#certified-velocities)
the [output](mirror_four.txt) gives three absolute
speeds near $2.10\,10^{-15},3.63\,10^{-15}$ and
$5.17\,10^{-13}$.

Codex GPT-6, 2026-12-19. No independent review.
