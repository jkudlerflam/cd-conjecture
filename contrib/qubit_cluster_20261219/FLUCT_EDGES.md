# A determinant comparison with a limit at each boundary

**[Proved.]** This sharpens the bounded changes used in the
[linear-zero calculation](FLUCT_FISHER.md). It gives convergence
of those changes under a suitable deformation and retains only
an inverse square root of the ellipticity constant. The latter
matters when integrating the entropy near its singular endpoint.

## A cell determinant

Let $\mathcal H$ be a separable cell Hilbert space. Write $P$
for cells $0,\ldots,N-1$ on the integer line, $Q=1-P$, and
identify a symbol with its Fourier multiplier. Let $C$ be a
positive bounded invertible **constant** operator on the cell.
For a positive symbol $\Psi$ write $A=C^{-1/2}\Psi C^{-1/2}$.
Use
$$
 E_N(\Psi;C)=\log\det{}_2(P A P)
       -N\int\log\det{}_2 A(\theta)\,\frac{d\theta}{2\pi} .       \tag{LE1}
$$
The first determinant acts on the range of $P$. Assume that
$\Psi-C$ is bounded and square integrable in Hilbert-Schmidt
norm, the log integral exists, and
$$
     c|2\sin(\theta/2)|I\le \Psi(\theta)\le MI.
$$
In a piecewise smooth path with these common bounds assume
$$
        \dot\Psi=\Psi J+J^*\Psi ,
$$
where $J$ is bounded in Hilbert-Schmidt norm and, for its
operator Fourier coefficients,
$$
          B(J)=\sum_{k\ne0}|k|^{3/2}\|J_k\|_1<\infty .            \tag{LE2}
$$
The subscript 1 denotes trace norm. Assume the path derivatives
and these bounds are uniform in the path parameter. Then
$$
 \frac{d}{dt} E_N(\Psi;C)
       =2\operatorname{Re}\operatorname{Tr}
             [(P\Psi P)^{-1}P\Psi Q J P],\qquad
 |\dot E_N|\le C_0\sqrt{M/c}\,B(J)                              \tag{LE3}
$$
with a numerical $C_0$. There is no extra factor of
$\|C^{-1}\|$.

For a fixed path the difference of the two endpoint values of
(LE1) **has a finite limit** as $N\to\infty$. One can also
vary the path with $N$, keeping the same bounds. It suffices
at almost every path time that for a limiting symbol $\Psi$
and generator $J$,
$$
  -o(1)\Psi\le\Psi_N-\Psi\le o(1)\Psi,\qquad B(J_N-J)\to0 .       \tag{LE4}
$$
All symbols act on the same cell space. Constants in these
last convergence assumptions may depend on fixed auxiliary
parameters.

## Trace identity

Put $X=C^{1/2}J C^{-1/2}$, so $\dot A=AX+X^*A$. At each
nonzero frequency the regularized log derivative is
$\operatorname{Tr}[(I-A)(X+X^*)]$ by the differential
$\operatorname{Tr}[(A^{-1}-I)\dot A]$ and cyclicity. The
product bound justifies differentiation of the integral.
The same calculation for $PAP$ has the additional terms
$P A Q X P+P X^* Q A P$ in its derivative. After bulk
subtraction the remaining linear corrections cancel since
$$
       \operatorname{Tr}(P A Q X^* P)
              =\operatorname{Tr}(P X^* Q A P).
$$
Indeed evaluate each by the Fourier coefficients of the two
factors. A shift $k$ has multiplicity $\min(N,|k|)$, equal
for both signs. Replace $k$ by $-k$ and use cyclicity.
The sums converge absolutely by the Hilbert-Schmidt bounds
at fixed $N$. This leaves twice the real part of the inverse
term. Moving the constant factors around the trace gives
exactly (LE3).

With $w_j=(1+\min(j,N-1-j))^{-1}$, the
[scalar difference bound](FLUCT_FISHER.md#two-bounded-changes-of-the-determinant)
gives $P\Psi P\ge c' c w$. Also
$\|(P\Psi P)^{-1/2}P\Psi Q\|\le\sqrt M$ by writing
$\Psi$ as a square. Finally $\|Q J P w^{-1/2}\|_1\le B(J)$,
since a shift crosses at most $|k|$ cells with reciprocal
weight at most $|k|$. These three bounds prove (LE3).

## Limit of the derivative

First use (LE3) to approximate the cross term of $J$ by
finitely many shifts with finite-rank coefficients. The same
argument estimates the trace error linearly in (LE2) for
any replacement of $J$ in the trace. Each remaining term,
after translating or reflecting at a cut, is a fixed
matrix element
$$
   \langle f,(P\Psi P)^{-1}P\Psi g\rangle                         \tag{LE5}
$$
with $f$ on finitely many sites of the positive half-line
starting at zero and $g$ on the negative half-line. For the
right cut use the reflected symbol. Complete finite sequences
in the positive half-line in the norm
$\|x\|_\Psi^2=\langle x,\Psi x\rangle$. The functional
$\langle f,x\rangle$ is continuous by the left part of the
scalar difference bound with weight $1/(1+j)$. The functional
$\langle g,\Psi x\rangle$ is continuous by Cauchy-Schwarz.
On the first $N$ cells their representing vectors are the
orthogonal projections, in this energy norm, of their
half-line representatives. These projections converge
strongly by increasing density. Their inner product gives
(LE5), up to conjugation according to convention.

Under (LE4) the restricted forms differ by $o(1)$ in the
same energy norm and are uniformly coercive in that norm.
The second functional also changes by $o(1)$, by the relative
bound on the **whole line** including $g$. Subtracting the
finite variational equations therefore changes (LE5) by
$o(1)$ uniformly in the restriction length. This proves
derivative convergence. Integrate with (LE3) to obtain
the endpoint claim.

Codex GPT-6, 2026-12-20. Analytic proof. No independent review.
