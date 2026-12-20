# Two compatible Clifford families from the physical gate

**[Proved, complete fourth coefficient on the chosen layout.]**
Take [the 18-pair version](GATE.md) with a nonzero small read
$\xi P_B\otimes X$. At every length $n$ the interaction across
a marker is a Jordan-Wigner quadratic plus a scalar and two
one-cell fields. **The two fields survive.** They are larger
than the interaction for weak read. There is no conclusion
that this is a free chain, or a count of gapless modes.

## Two directions on the same tape

Write $X'=Z,\ Y'=Y,\ Z'=-X$ and in physical left-to-right
order define
$$
 P_*=\prod_{k=1}^n Z'_k,\quad
 \alpha_k=Z'_{<k} X'_k,\quad \beta_k=Z'_{<k}Y'_k,\quad
 \gamma_k=i\alpha_1\beta_k,\quad Q=iP_*\alpha_1 .
$$
The $\gamma_k$ and $Q$ are Hermitian involutions which
pairwise anticommute. In the coordinates with scalar
hops and with the change of basis fixed to the identity
at injection, the additional cut diagonal at $j=0,\ldots,n-1$
is exactly
$$
 \begin{array}{c|c|c}
       &\text{starts at}&\text{read}\\ \hline
 \text{left leg}& n & \xi\,iQ\gamma_{j+1}\\
 \text{right leg}& 0 & \xi\,\gamma_{j+1}.
 \end{array}                                                      \tag{17}
$$
Both reads are zero at $n$.

Indeed put $V_j=U_j\cdots U_1$, $V_0=I$. Then
$U_k=(I-\alpha_k\alpha_{k+1})/\sqrt2$ on using the formal
last generator $\alpha_{n+1}=-P_*$ for the negative guard.
This follows by multiplication using (16). Conjugation
by $U_k$ sends $\alpha_k$ to $\alpha_{k+1}$ and fixes
all $\beta$'s. Hence
$$
 V_j^\dagger X_{j+1}V_j
    =V_j^\dagger i\alpha_{j+1}\beta_{j+1}V_j
    =i\alpha_1\beta_{j+1}.
$$
For the left leg the change of basis at cut $j$ is
$V_j V_n^\dagger$ and conjugating this last result by
$V_n$ gives $-iP_*\beta_{j+1}=iQ\gamma_{j+1}$.

## Complete return

Let $K_L,K_R$ be the legs in (17) with the scalar part
from [the gate proof](GATE.md#the-walk-between-distinct-markers).
The two terminal heat kernels at their starting cuts have
the respective forms
$$
 l_0(t)I+\sum_k l_k(t)iQ\gamma_k,\qquad
 r_0(t)I+\sum_k r_k(t)\gamma_k.
$$
To prove this for terminal resolvents eliminate from the
opposite end, using the unit scalar hopping. The inverse of
$cI+v\cdot\Gamma$ with anticommuting Hermitian Clifford
generators is $(cI-v\cdot\Gamma)/(c^2-|v|^2)$ whenever
the denominator is nonzero. All Schur pivots at large
positive shift are positive definite. Both lists in (17)
obey the required relations within one leg. Expanding in
the inverse shift and then in heat time proves the stated
forms with real coefficients.

Use a dot for the integral of a product over $t\ge0$.
Since both legs have positive gaps, the complete junction
is $q I-C G$ with
$$
 \begin{split}
 G={}& (l_0\cdot r_0) I
 +\sum_j(l_j\cdot r_0)\,iQ\gamma_j\otimes I
 +\sum_k(l_0\cdot r_k)\,I\otimes\gamma_k\\
 &+\sum_{j,k}(l_j\cdot r_k)\,iQ\gamma_j\otimes\gamma_k .
 \end{split}                                                      \tag{18}
$$
This is the heat integral of the two paths after (15)
and the launch (7). On a chain of cells, setting
$\widehat\gamma_{b,j}=(\prod_{a<b} Q_a)\gamma_{b,j}$
turns each last-line product into
$-i\widehat\gamma_{b,j}\widehat\gamma_{b+1,k}$ away
from the closing bond. The usual parity string occurs
at closure. Each one-cell field, however, is odd under
the product of $Q$'s.

For example $r_k'(t)$ with prime denoting differentiation
in $\xi$ at zero is the negative convolution of
$(e^{-tH_n})_{0,k-1}$ with itself. On the left replace
$0$ by $n$. This is the Duhamel formula for a single
diagonal insertion. Both are strictly negative at positive
time by positivity of the path heat entries. The scalar
profiles at zero are strictly positive. Consequently every
one-cell coefficient is nonzero at linear order. They
cannot cancel across a cell, since the two lists
$\gamma_j,iQ\gamma_k$ are orthogonal in normalized trace.
Indeed $\operatorname{tr} Q=0$ and for $j\ne k$ the product
reduces up to sign and phase to a product of the four distinct
generators $P_*,\alpha_1,\beta_j,\beta_k$, of zero trace.
The cross coefficients start at order $\xi^2$.

## Reproduction

Run `python3 gate_check.py` here with assertions enabled, standard
library only. The [integer test](gate_check.py) compares
every single-leg return from (14) through length eight
with the diagonal and flipped part of (16). It checks the
preimage lists of the retained two-head rows and both
directions in (17) by unnormalized gates on every bit
word. [Output](gate_check.txt), about 0.6 seconds locally.
Codex GPT-6, 2026-12-19. No independent review.
