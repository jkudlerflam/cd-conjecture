# A simultaneous sequence with vanishing sea offsets

**[Proved]** Use [the joint spectral limit](PHYSICAL.md). Denote the
crossings by $k_1,\dots,k_{2F}$ and the absolute velocities in code units
by $u_i=|v_i|$. Choose even $J\to\infty$ such that
$J k_i/(2\pi)$ approaches an even integer for every $i$.
Such a sequence exists by simultaneous recurrence on a finite torus:
apply the pigeonhole principle to positive integer multiples of
$(k_i/(2\pi))_i$, taking differences and then doubling them. If the
differences stay bounded one obtains an exact period and can use its
multiples. Choose any $t=t(J)$ with $t\downarrow0$ and $Jt^2\to0$.
The large-length threshold for the wall theorem can be taken independent
of sufficiently small $t$ at fixed controls.

Let $e(t)$ be the true infinite physical energy per $b$ sites at that
coupling. Then on the full ring, $L=bJ$,

$$
 \frac J{\tau}\big(E_{\rm phys}(bJ,t)-Je(t)\big)
       \longrightarrow -\frac{\pi}{12}\sum_i u_i .              \tag{1}
$$

For general joint sequences the right side is a lower bound on the
liminf. The arithmetic choice matters for attaining it.

## Grid and parity

For $\nu=0,1/2$ use $k=2\pi(m+\nu)/J$ and put
$B_2(x)=x^2-x+1/6$. The function
$g(k)=\sum_a\min(e_a(k),0)$ has derivative jump $-u_i$ at $k_i$.
Twice integrating by parts, the Fourier coefficient at $s\ne0$ is

$$
 \widehat g(s)=\sum_i\frac{u_i e^{-is k_i}}{2\pi s^2}
                     +O(|s|^{-3}).
$$

The remainder follows from bounded variation of the regular second
derivative. Summing the grid and using the Fourier series of $B_2$
gives the unprojected sea energy

$$
 J(E_{J,\nu}-Je_\infty)
   =\pi\sum_i u_i B_2(\{\nu-J k_i/(2\pi)\})+O(J^{-1}).
$$

Every summand is minimized at fractional part $1/2$. Imposing number
parity only raises the energy. On the chosen sequence the antiperiodic
sea attains all minima in the limit and has even particle count.
Indeed the occupied rank is constant between successive crossings.
In grid units the two endpoints of each such arc are within $o(1)$
of even integers, so the number of half-integer grid points on it is
even. Lift the last arc through $2\pi$ using even $J$. This proves (1)
by min–max in PHYSICAL. In strictly physical units the velocities are
$b\tau u_i$ since $k$ is cell momentum.

## Entire trace on this sequence

For $a>0$, put $U=\sum_i u_i$. The full trace (6) of PHYSICAL, centered
at $Je(t)$ and divided by $b$, tends to

$$
 \begin{aligned}
 &\frac{e^{a\pi U/12}}{2}
 \left[
 \prod_{i=1}^{2F}\prod_{m\ge0}
       (1+e^{-2\pi a u_i(m+1/2)})^2+
 \prod_{i=1}^{2F}\prod_{m\ge0}
       (1-e^{-2\pi a u_i(m+1/2)})^2
 \right]\\
 &\qquad+
 2^{2F-1}e^{-a\pi U/6}
 \prod_{i=1}^{2F}\prod_{m\ge1}(1+e^{-2\pi a u_i m})^2 .
 \end{aligned}
$$

The first line is the even excitation projection of the even
antiperiodic sea. Each crossing supplies a particle and a hole ladder.
In the periodic twist one mode at each crossing has scaled cost
$o(1)$, regardless of its position above or below zero. Either
physical parity retains half of the $2^{2F}$ choices in the limit,
and the remaining particle and hole ladders start at integer one.
The periodic sea energy has offset $\pi U/6$. Convergence of the
products follows by first keeping bounded scaled energy, using
linearity at each crossing, then using the uniform counting estimate
of PHYSICAL for the exponential tails. This yields both parity
contributions including their zero modes. No equality of the different
velocities is assumed. These are joint limits, with a Hamiltonian
that varies along the sequence.
