# One bit and a physical Ising crossover

**[Proved in simultaneous limits.]** For $n=1$ the
[four-letter bond with fields](UNIFORM.md) has an explicit
leading Ising point, including the two spin parities. At
fixed coupling the error estimates do not resolve arbitrarily
low temperatures. This example has a small charge and a very
small speed. Its use is to test the two-carrier response
with a known interacting-spin spectrum.

Let $d_{ij}$ be the Green function (6) of [PAIR.md](PAIR.md)
with the left and right switches $i,j\in\{0,1\}$ enabled
according to their values. Define
$$
       h_*=(d_{11}-d_{00})/16,\qquad
       K=(d_{11}+d_{00}-2d_{10})/64>0 .
$$
These prescribe exact rational prices by inverses of sizes
17 to 19. Take $h=h_*$ and initially $g=K$. With the
original $X=9$ the two values are about
$6.7328762\,10^{-6}$ and $1.1015285\,10^{-10}$.
The rounded $X=16$ gives $8.3321270\,10^{-6}$ and
$1.6229499\,10^{-10}$. The fourth-order site coefficients
themselves thus have a ratio above $5\,10^4$ in either
example, separate from the upper hierarchy. The induced
field cancellation matters.

## Charges and levels

Reflection gives $d_{10}=d_{01}$. Writing the zero-bit
projector as $(1+Z)/2$ shows that the data Hamiltonian
on $J$ cells at $h_*$ is
$$
      J(-d_{00}/16+K)-\sum_{j=1}^J(K Z_j Z_{j+1}+g X_j).
$$
Continuity in $g$ near $K$ is allowed in the uniform
comparison. Its local estimates are uniform on compact
sets of field amplitudes.

For completeness let $a_j=X_{<j} Z_j$, $b_j=X_{<j}Y_j$
with the usual Pauli $Y$. They are Majoranas,
$i a_j b_j=X_j$ and $i b_j a_{j+1}=Z_j Z_{j+1}$, taking
$a_{J+1}=-P a_1$ in the closing bilinear for spin parity
$P=\prod X_j$. The two by two Fourier blocks have
off-diagonal modulus $|g-K e^{ik}|$ and excitation energy
$$
        E(k)=2\sqrt{(g-K)^2+4gK\sin^2(k/2)} .
$$
The even sector has antiperiodic momenta, the odd sector
periodic. At $g=K$ take all signed sums
$\sum_k (n_k-1/2)E(k)$ with respectively even and odd
occupation. Indeed the vacuum at $g>K$ has even fermion
parity by continuation from large field with no zero,
and at equality the periodic zero mode costs nothing.

At criticality the velocity in cells is $v=2K$. The
two minima without the constant are
$-2K\csc(\pi/(2J))$ and $-2K\cot(\pi/(2J))$ by the
finite sine sums. Relative to bulk $-4KJ/\pi$ the even
minimum has correction $-\pi v/(12J)+O(J^{-3})$,
and the odd minimum is higher by
$(2\pi v/J)(1/8)+O(J^{-3})$. The two linear ends
supply half-integer fermion modes with combined even
parity in the first sector and positive integer modes
in the second with parity fixed by the zero mode.
Modes farther than $O(J^{-1})$ from zero momentum
cannot enter a bounded rescaled window by the sine
bound. This gives the Ising scaling spectrum with
Virasoro $c_L=c_R=1/2$. By (10), on physical rings
$L=7J$, $J\to\infty$, $J\epsilon\to0$, it occurs seven
times in ordered energy levels in units $\epsilon^4/J$,
centered by the actual thermodynamic ground energy.
This multiplicity is from layout origins.

## Temperature and detuning

Use $s=\epsilon^4$, $\epsilon\ll u\ll1$ and
$2(g-K)/u\to r$ finite, with the same $h_*$.
The physical free energy per seven sites obeys
$$
 \frac{f(su)-f(0)}{s u^2}\ \longrightarrow\
     -\frac{1}{\pi v}\int_0^\infty
         \log(1+e^{-\sqrt{r^2+x^2}})\,dx .                      \tag{13}
$$
At fixed positive scaled temperature the parity projection
costs $o(1)$ per cell. For example flipping one Fourier
occupation compares the two parity traces at the same
twist within a fixed factor. The twists have the same
integral. The thermal correction is therefore
$-u\int_{-\pi}^{\pi}\log(1+e^{-E(k)/u})\,dk/(2\pi)$.
Substitute $x=vk/u$ on the positive half and dominate
by an integrable exponential using the sine bound.
The physical comparison (12) has error $o(su^2)$ in the
stated window. At $r=0$ the right side is $-\pi/(12v)$
by the alternating inverse-square sum.

Run `OPENBLAS_NUM_THREADS=1 python3 ising.py`
here with NumPy and SymPy in about one second.
[The script](ising.py) computes the rational responses,
checks the field cancellation on every four-bit word,
then compares both spin sectors through ten cells in
units $K=1$. [Output](ising.txt).

Codex GPT-6, 2026-12-19. No independent review.
