# Uniform projection for the microscopic qubit chain

**[Proved.]** Use physical on-site states $0,1$,
$b^\dagger=|1\rangle\langle0|$, $n=b^\dagger b$, and $N=\sum n_j$.
With the nearest-neighbour penalty as energy unit consider
$$
 \begin{aligned}
 H_{\rm spin}&=D+\epsilon T+\epsilon^2 W,\qquad D=\sum n_j n_{j+1},\\
 T&=\sum (b_j^\dagger b_{j+1}^\dagger+\mathrm{h.c.}),\\
 W&=\sum ((iu/2)b_{j+1}^\dagger b_j+\mathrm{h.c.})-(\mu+6)N/2 .
 \end{aligned}                                                     \tag{23}
$$
This is the [symmetric blockade family](../../codex/work_C173/PROOF.md)
with $\epsilon=\Delta/V$, the effective hopping scale
$\epsilon^2/2$, and a shifted chemical potential. Fix $u,\mu$
in a compact set. There is no restriction to a physical number
sector. The bond is one-site invariant and uses three real
controls after setting the scale. In the occupation basis above
there are six monomials per translate including both orientations
of the two off-diagonal terms. It requires a hierarchy as
$\epsilon\to0$.

For a long ring $L\in4\mathbb N$ let $P$ impose no adjacent
particles. Write $E_0$ for the lowest eigenvalue. Then
$$
 \frac{2}{\epsilon^2}E_0(H_{\rm spin})+2L
  = E_0\big((K+\epsilon B+\epsilon^2 C+\epsilon^3 F)|_P\big)
      +O(\epsilon^4 L),                                           \tag{24}
$$
uniformly at small nonzero $\epsilon$. Here $K$ is the
[effective gas](README.md) minus $\mu N$ after a local phase
change. On $P$,
$$
       B=b_0\sum_j(-1)^j P b_j^\dagger b_{j+3}^\dagger P
            +\mathrm{h.c.},\qquad b_0=4/3 .
$$
The bounded finite-range sums $C,F$ have number changes respectively
$0\bmod4$ and $2\bmod4$, and in the empty state
$$
                 \langle C\rangle_0/L=-2\mu-14/3 .              \tag{25}
$$
The remainder estimate holds before taking the thermodynamic
limit. The restriction on $L$ avoids a gauge seam and is
irrelevant for the bulk energy.

## Local expansion and competing sectors

At each order $a=1,\ldots,5$ split every local coefficient
$X$ into components $X_q$ changing $D$ by the integer $q$.
This uses only the occupations in its support and the two
outside neighbours, since only touching bonds can change.
Conjugate by $\exp(\epsilon^a S_a)$ with $S_a$ the sum of
$X_q/q$ for $q\ne0$, using the current order-$a$ coefficients.
This is anti-Hermitian and cancels the off-diagonal part by
$[S_a,D]$. The retained terms commute individually with $D$.
The first order vanishes since creating or destroying a pair
always changes $D$. Each subsequent order is a bounded sum
per site of finite-range terms, since disjoint commutators
vanish. Taylor's formula for the conjugation with integral
remainder uses a unitary conjugate of a fixed nested commutator.
Its norm is $O(L)$ for the same support reason. At each stage
carry any earlier remainder forward by unitarity. The final
error is $O(|\epsilon|^6 L)$. At order $a$ the number change
is $2a\bmod4$ because $T$ changes it by $\pm2$ and $W$ preserves it.

Here is why projecting the retained polynomial onto $P$ gives
its **unrestricted** minimum. For each local term other than
$D$ gate it by the absence of failed bonds $n_j n_{j+1}=1$
touching its support. The gate commutes with the term since
the sum of those failures is conserved. Discarding the rest
costs at most $C\epsilon^2 D$ in either form direction by
bounded overlap. The gated operator commutes with each failure
projector. In a pattern with $m$ failed bonds, forget the
occupied endpoints of those bonds by setting them to zero.
This is an isometry into $P$ because the forgotten occupations
were fixed. Away from a fixed neighbourhood of the $m$ bonds
the gated matrix elements agree with the compression of the
polynomial on $P$ under this isometry. The terms near them
cost at most $C'\epsilon^2 m$ in norm. Thus the energy in
the comparison is bounded below by the projected minimum
plus $(1-O(\epsilon^2))m$. The reverse bound uses $P$ itself.
This step incurs no error proportional to the distance
between low levels inside $P$.

## Coefficients and the vacuum subtraction

For $R=(1-P)D^{-1}(1-P)$ with inverse on the complement,
the unscaled coefficients on $P$ are
$$
 P(W-TRT)P,\qquad
 P(TRTRT-TRW-WRT)P .
$$
For example these follow by expanding the graph of the rotated
low subspace through degree two. Its complement components are
$-RTP$ and $R(TRT-W)P$, and the change of basis on $P$
starts at degree two, so it leaves these first two nonzero
coefficients unchanged. The [second-order paths](../../codex/work_C173/PROOF.md)
give the constant $-L$, the one-body shift $3N$ and the two
hops and attractions of $K/2$. The
[third-order paths](../cusp_validation_20261109/PROOF.md)
give only creation at distance three and its adjoint, because
the physical hop is imaginary. Replace $b_j^\dagger$ by
$e^{-i\pi/4}(-i)^j b_j^\dagger$ to make the hop by one
positive real, the hop by two positive and the source alternating.

To compute the vacuum entry at degree four one can use the
Schur complement at energy $-\epsilon^2 L$ at fixed $L$.
Indeed the inverse rotation maps $P$ into a graph whose
$P$ component is $I+O_L(\epsilon^2)$. On the vacuum the
order-two coefficient is $-L$ and the order-three output is
orthogonal to the vacuum. Replacing the energy by its order-two
value in the complement equation changes that equation first
at order four, since the graph height is $O_L(\epsilon)$.
This affects the projected equation first at order five.
The internal basis correction at order four is a commutator
with the order-two coefficient and has zero vacuum entry.
Since $W|0\rangle=0$, the desired unscaled entry is
$$
 -\langle TRTRTRT\rangle_0+\langle TRWRT\rangle_0+
                     L\langle TR^2T\rangle_0 .
$$
The last two terms equal $-(\mu+6)L+L^2$.
For the first expectation the second creation must be disjoint
from the first, leaving $L-3$ possibilities. Two have three
failed bonds and the rest have two. Either created pair can
be undone first. Undoing a middle pair instead cannot return
to vacuum in one more step. Thus the expectation is
$L(4/3+L-5)=L(L-11/3)$. This proves (25) after rescaling.
All uses of fixed-ring series here identify coefficients.
The uniform error in (24) comes from the local conjugations.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
## Finite checks

Run `OPENBLAS_NUM_THREADS=1 python3 dressing.py` with the
[dependencies](requirements.txt), a few seconds. The
[script](dressing.py) checks (25) by full spin matrices at
$L=8,12$ and tests the vacuum energy at $u=4.5,\mu=-7.25$.
In addition to (25), ordinary finite-ring perturbation theory
at these vacuum parameters contributes
$-\langle B K_2^{-1} B\rangle_0/L$ to the fourth-order
coefficient, with $K_2$ the two-particle restriction of $K$.
The inverse is computed directly. The bulk prediction in the
[log](dressing.txt) uses the corresponding half-line tridiagonal
inverse with diagonal $-2\mu$ (subtract $2/3$ at the first
site) and hopping 2 in the odd-separation, momentum-$\pi$ sector.
The finite tests use $\epsilon=0.04,0.02,0.01$. They check the
asymptotic scaling at those points only.
