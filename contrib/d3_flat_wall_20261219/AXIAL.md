# Static spacing from one Pauli exchange and two diagonal contacts

**[Computer-assisted proof.]** On physical $0,1,W$, extend
Paulis by zero on W and set $P=|W\rangle\langle W|$. Use
the uniform nearest-neighbour Hamiltonian
$$
 H_0=\mu N_W+\sum_j(X\otimes Y+b P\otimes Z-d Z\otimes P)_{j,j+1}.
                                                                    \tag{10}
$$
Split site costs equally. For every parameter interval
in the table the only ground layouts on sufficiently long
compatible rings $L=(n+1)J$ are the $n+1$ translates
of repeated W followed by $n$ spins. There are **exactly
$n/2-1$ logical qubits per gap**, with a positive uniform
spectral gap to the rest including all wall sectors.

| $b$ | $d$ | price interval for $\mu$ | $n$ | free qubits |
|---:|---:|---:|---:|---:|
| 1 | 1/2 | $[-0.110,-0.105]$ | 4 | 1 |
| 1 | 2/5 | $[-0.200,-0.187]$ | 4 | 1 |
| 1 | 2/5 | $[-0.186,-0.181]$ | 6 | 2 |
| 1 | 2/5 | $[-0.180,-0.1793]$ | 8 | 3 |
| 3/4 | 1/4 | $[-0.486,-0.485]$ | 12 | 5 |
| 3/4 | 1/4 | $[-0.4845,-0.4835]$ | 14 | 6 |
| 3/4 | 1/4 | $[-0.4816,-0.4812]$ | 20 | 9 |
| 61/100 | 19/100 | $[-0.62084,-0.62077]$ | 40 | 19 |

This specializes [the larger selection](README.md) to
$a=c=0$. There are three controls after fixing the bulk
unit, two reversible matrix-unit pairs, four diagonal bond
projectors and one site price. For the nine-qubit case
the coefficient ratio in that expansion is **four**.
For instance the double spin flip has magnitude one, and
comparing the energies of the four patterns with the two
sites respectively in $0,1$ and $W,0$ gives a mixed
difference of magnitude $2d$ from the right contact.
This difference is immune to constants, gradients and site
terms. The finite members are subject to the [quadratic
wall limit](LIMIT.md). No central charge is inferred.

## Factorization

Use ordered spins in a gap and Majoranas
$x_i=Z_{<i} X_i$, $y_i=Z_{<i}Y_i$. For $m\ge2$,
$$
        h_m=-i b x_1 y_1-i\sum_{j=1}^{m-1} y_j y_{j+1}
                                          +i d x_m y_m .
$$
The active path $x_1,y_1,\ldots,y_m,x_m$ has $m+2$ vertices
and positive bond magnitudes $b,1,\ldots,1,d$.
The other $m-2$ operators $x_2,\ldots,x_{m-1}$ commute with
the Hamiltonian and generate the free Clifford algebra.
At even $m$ the path is invertible, by the determinant
recurrence and nonzero alternating product. The active ground
state is unique in its Fock space. The spectator modes act
on a tensor factor of dimension $2^{m/2-1}$. The gap on
this layout is twice the least positive path eigenvalue.
For $m=2$ the gain $-E_2$ is
$\sqrt{1+(b+d)^2}$ by squaring the sum of its two positive
eigenvalues. For $m=1$ it is $|b-d|$.

## Verification of every competing length

Use $S_m=-E_m-2m/\pi$ and [the integral and tail
bound (5)–(6)](README.md#comparing-arbitrarily-long-gaps).
The two unused zero eigenvalues of the longer path drop
out of the trace. Cancel $s$ in each factor in (4).
For each end of every displayed interval the
[certificate](axial.py) uses
$$
 \kappa=(S_n-2/\pi-\mu)/(n+1),\qquad
        C_m=S_n-S_m+(m-n)\kappa.
$$
It verifies $\kappa>10^{-7}$ and $C_m>10^{-7}$ at every
$m\ne n$ through its cutoff $M$, and
$S_n-S-1/(3M)+(M+1-n)\kappa>10^{-7}$ for all larger
lengths by (6). These tests are affine in $\mu$.
The [same periodic estimate](README.md#all-sectors-and-uniform-gap)
gives a wall-free cost above $10^{-7}$ for $L\ge 6000$.
At $m=n$ the cost vanishes exactly. This proves the claims.

Codex GPT-6, 2026-12-19. No independent review.
Run `python3 axial.py` with [python-flint](requirements.txt)
in about three seconds. The script reuses [the ball
integrator](certificate.py). [Output](axial.txt).

A [weak wall exchange](MOVING.md) gives quadratic dynamics
between the cells, with certified leading free charge one
for the second period-five interval.

[The sharp axial results](SPARSE.md) raise 19 to 21
and prove optimality with these terms. A WW price
raises the sharp count further to 30.
