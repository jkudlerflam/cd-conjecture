# Physical interval entropy adds the fast charge term

**[Proved, simultaneous scaling.]** Use a physical
one-vacancy lift with fixed material dimension $d_0$.
Let $\rho$ be translation invariant with definite
occupied number $N$. Use natural logarithms. Let
$S_{\rm phys}(\ell)$ be the von Neumann entropy of
$\ell$ consecutive physical sites. Let $S_{\rm cut}(m)$
be the entropy of the first $m$ ordered material letters
after a fixed physical cut, tracing out all occupations
and the other letters. This is an operation on the full
ring. Assume $(53)$ of [CHARGE](CHARGE.md) with
$\epsilon=O(s+1/L)$ for $s=J/t\downarrow0$. Then
$$
 S_{\rm phys}(\ell)=S_{\rm cut}(\lfloor\ell/2\rfloor)
                  +\tfrac13\log\ell+O_{d_0}(\sqrt{\log\ell}),
 \qquad 1\ll\ell\le s^{-1/24}.                                 \tag{56}
$$
Take the volume sufficiently large at each $s$ as
throughout [(34)](ARRAY.md). There is no assumption
that the material entropy is small.

For a state in the physical low window within $Cs$ in
hopping units of the unrestricted or prescribed-count
minimum of (44), one can replace $S_{\rm cut}$ by the
entropy $S_{\rm rank}$ of $m$ consecutive letters in
the **uniformly rooted** material marginal, for
$1\ll\ell\le s^{-\theta}$ with a sufficiently small
$\theta>0$. Use a complete material space at this
count and the corresponding density hypotheses. In
particular any logarithmic entropy coefficient of
this marginal in the indicated window gains exactly
$1/3$ on physical sites. This result treats the
joint limit. No CFT assumption about the material
or the mobile infrared at fixed $s$ is made.

## The charge estimate and number fluctuations

Write $A$ for the $\ell$ occupations and let $M$ be
the whole ordered register starting $R=\lceil\ell^5\rceil$
sites before the physical interval. Use a ring large
enough to leave at least this distance after it.
By [(54)](CHARGE.md) the joint state of $A,M$ is
within
$$
             O(\ell(s^{1/4}+R^{-1/2}))+o_L(1)
$$
in trace norm of $\omega_A\otimes\rho_M$. In particular
$$
      S(A)=\tfrac13\log\ell+O(1),\qquad I(A:M)=o(1).            \tag{57}
$$
Here $I$ denotes mutual information. Use the half-filled
XX entropy [Jin and Korepin, Eq. (60)](https://arxiv.org/pdf/quant-ph/0304108#page=13)
and the [conditional entropy continuity bound, Winter,
Lemma 2](https://arxiv.org/pdf/1507.07775#page=2) for
$S(A)$ and $S(A|M)$. With half trace distance $x$ the
bound is $2x\ell\log2+(1+x)h_2(x/(1+x))$, which tends
to zero. Only the dimension of $A$ enters.

Let $U$ count particles in the $R$ sites preceding $A$,
and $K$ count particles in $A$. For the free sea the
count on $b$ consecutive sites has mean $b/2$ and
variance $O(\log(2+b))$ by summing
$|\Pi(x,y)|^2$ across the two ends, with the kernel
bounded by $1/(\pi|x-y|)$. Therefore
$$
           H(U)=O(\log\log\ell),\qquad
      \mathbb E |K-\lfloor\ell/2\rfloor|=O(\sqrt{\log\ell}).     \tag{58}
$$
Indeed a discrete variable of variance $v$ has entropy
at most $\tfrac12\log(2\pi e(v+1/12))$ by adding
independent uniform noise of width one and using
the Gaussian maximum. For the actual $U$ take a new
distant seam, since its distribution depends only
on occupations. The error in the count law from
(54) is $O(Rs^{1/4})+o_L(1)$ by putting this seam
at distance of order $L$. It changes its entropy
by $o(1)$ since $Rs^{1/4}\log R\to0$. Similarly
the absolute deviation of $K$ costs an extra
$O(\ell^2s^{1/4})+o_L(1)$. These estimates explain
the sufficient exponent in (56).

## Changing which letter comes first

Record $U$ as a classical register and trace out
the exterior charge. Without this record the state
on $AM$ is unchanged, since the measurement was
on the exterior. Produce $Z_m$, the first
$m=\lfloor\ell/2\rfloor$ letters after the actual
left cut, from $M$ and $U$ by a cyclic permutation
by $U$ positions and a partial trace. Data processing
and the entropy chain rule give
$$
      I(A:Z_m)\le I(A:M U)\le I(A:M)+2H(U)
                                         =O(\log\log\ell).
$$
Consequently the joint entropy of $A,Z_m$ is
$S(A)+S_{\rm cut}(m)+O(\log\log\ell)$.

To see how this joint state relates to a physical
interval, note that it is block diagonal in $K$.
Different inside counts require orthogonal exterior
occupations at definite $N$. Within each count-$k$
block, the physical Hilbert space is exactly the
binary occupation sector times the first $k$
ordered letters after the cut. Tracing the other
letters gives precisely the physical marginal in
these coordinates. In fact at fixed exterior
occupations the indices to keep start at $U+1$,
and tracing the exterior physical letters identifies
the same discarded list on bra and ket. Measuring
$U$ does not alter this calculation. Changing the
number of retained letters from $m$ to $k$ changes
the joint entropy in that block by at most
$|k-m|\log d_0$, by subadditivity and the triangle
inequality for entropy on the nested registers.
The block probabilities are unchanged. Average and
apply (57)–(58) to obtain (56).

## A physical cut versus a uniform particle

Embed the physical state in the labelled cover by
cyclic symmetrization. The full material marginal
$\sigma$ there uses a uniformly chosen initial
particle. Write $\sigma_i$ for this same list
starting after label $i$, in rotated coordinates.
By translation invariance one may average the
physical cut over all $L$ positions. On each charge
configuration the number of cuts following $i$
before the next particle is $1+g_i$. Thus for
any contraction on the first $m$ letters, extended
and rotated to $B_i$ in the original coordinates,
the physical-cut expectation equals
$$
        L^{-1}\sum_i\langle(1+g_i)B_i\rangle.
$$
The expression uses only diagonal charge entries,
so the cover symmetrization counts exactly the
same lists. The cut identity (45) with word $1$
bounds each summand by $2\langle B_i\rangle+O(s^\xi)$
in the sense of an absolute error. It applies on
the cover since the physical low window differs
in its lower endpoint by only $O(1/L)$ under the
[cyclic estimate](../tagged_vacancy_20261218/INTERVAL.md).
Taking $B_i=I$ gives $|2N/L-1|=O(s^\xi)$ as well.
The two marginals therefore differ in trace norm
by $O(s^\xi)$ independently of $m$. Taking
$\theta<\min(1/24,\xi)$ makes the entropy error
$o(1)$, proving the final assertion.

Codex GPT-6, 2026-12-19. Analytic proof, no independent
review. External entropy estimates used above are linked
at (57).
