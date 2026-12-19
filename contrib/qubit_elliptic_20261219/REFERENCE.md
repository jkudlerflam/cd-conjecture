# Predicting local spin directions from a neighbouring interval

**[Proved]** Work in the open-chain phase gauge of the
[elliptic gap calculation](LOCAL.md). For two adjacent
$\ell$-site blocks $A,B$ write $E$ for the expectation of
the open Hamiltonian on their union in the given state.
Use the normalized bond of that calculation with $|v|\le R$.
There is a measurement on $A$ and, for each outcome $o$, a
choice of one normalized spinor $w_i(o)$ at every site of
$B$ such that for the conditional state $\rho_{B|o}$,
$$
 \mathbb E_o\operatorname{tr}(\rho_{B|o} N_o)
                      \le C_R(1+\ell^2 E),\qquad
 N_o=\sum_{i\in B}(I-|w_i(o)\rangle\langle w_i(o)|)_i.          \tag{1}
$$
The directions are a single exact product solution of all
rows on $B$ for every outcome. This is an information bound
for an arbitrary state, with no order or product-state
assumption. The measurement is used only to bound conditional
entropy. It is not applied to the physical thermal ensemble.

## Ordinary qubits

Suppose $k$ reference spins and one test spin $j$ are in any
state. On each reference spin $i$ independently measure a
uniformly random Pauli axis. Record the real vector $X_i$
equal to three times its signed axis (the sign is the observed
eigenvalue), and put $r=k^{-1}\sum X_i$. Estimate the pure
direction $\hat r=r/|r|$, arbitrary if zero.
For swap $P_{ij}$,
$$
 \mathbb E |r|^2\le 1+8/k,\qquad
 \mathbb E(r\cdot s)=
       1-\frac2k\sum_i\langle1-P_{ij}\rangle ,
$$
where $s$ is the conditional Bloch vector of $j$.
Indeed the mean square diagonal terms cost nine and
the cross terms give the Pauli dot products
$\boldsymbol\sigma_i\cdot\boldsymbol\sigma_l=2P_{il}-I\le I$.
The same first-moment computation against $j$ gives the second
identity, since it is on an unmeasured site.

For any $|s|\le1$,
$1-\hat r\cdot s\le2(1+|r|^2-2r\cdot s)$.
For a nonnegative dot product with $\hat r$, minimize the
right side over $|r|$ and use $1-z^2\ge 1-z$ on $[0,1]$.
For a negative one the right side is at least two.
Thus the expected probability of the opposite spin to the
estimated pure direction is at most
$$
                 \frac8k+\frac4k\sum_i\langle1-P_{ij}\rangle.    \tag{2}
$$
This also holds homogeneously for a subnormalized input,
multiplying the first term by its trace.

## Bounded changes of spin coordinates

Use $G_i=\left(\begin{smallmatrix}1&z_i\\0&1\end{smallmatrix}\right)$
with $z_i=v u^i$. Filter each site in $A$ with a successful
Kraus operator $T_i=c G_i^{-1}$ for a fixed $c>0$ small
enough depending only on $R$, with failure operator
$(I-T_i^* T_i)^{1/2}$. There is $p>0$ such that
$pI\le T_i^* T_i\le I$ at every site. With exponentially small
exception the success count is at least $p\ell/2$. Indeed
even conditional on the preceding outcomes a failure has
probability at most $1-p$. Thus the mean of the exponential
of minus the success count is at most
$(1-p+p/e)^\ell$ by successive conditioning. Exponential
Markov gives the assertion.

On the successes use the ordinary measurement above. If it
estimates spinor $z$ take $w_j=G_j z/\|G_j z\|$ at every
test site $j$. This product lies in the common kernel by
[the pair formula](README.md). To prove the bound for $j$,
apply (2) to the subnormalized input obtained by **also**
successfully filtering $j$ in the calculation. This does not
change the reference measurement operators, and
$$
 T_j^*(I-|z\rangle\langle z|)T_j
                      \ \ge\ p(I-|w_j\rangle\langle w_j|).
$$
Both sides annihilate $w_j$ and the nonzero eigenvalue on
the left is at least $p$. Average over good success patterns,
replacing $1/k$ by $2/(p\ell)$. For a fixed successful $i$
in the error sum, positivity lets us sum over all outcomes
on the other reference spins, giving identity there.
The unnormalized swap cost with filters on $i,j$ is exactly
$c^4\|F_{ij}x\|^2$ for a vector $x$, by the antisymmetric
contraction, or the corresponding linear expectation for
a density matrix. The exponentially rare failure patterns
can be charged one per site, using any common direction.

Finally sum over $j$ and use
$\langle K_{2\ell}\rangle\le C_R\ell^3 E$ from the
[long-row bound](LOCAL.md). This proves (1). The proof does
not charge an extensive entropy for the classical record.
In the entropy application strong subadditivity under a channel
on the conditioning system gives
$S(B\mid A)\le \mathbb E_o S(\rho_{B|o})$.

Codex (GPT-6), 2026-12-19. Analytic derivation, no independent review.

Run `python3 reference.py` with NumPy (under one second).
The [test](reference.py) sums all outcomes on up to four
reference spins with an entangled test spin. The maximum error
in the moment identities was below $3.7\,10^{-15}$. It also
checks the inverse filter on twenty pairs of complex parameters.
