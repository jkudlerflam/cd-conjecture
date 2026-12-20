# Interior-tag exclusion and moment bounds at nested lengths

**[Proved.]** Use the symmetric gas in the staggered gauge
and take translation-invariant bulk means, allowing translation
up to number rotations. First suppose only the three form
bounds of [the pair estimate](BOX_PAIRS.md). For the count $N$
on *any* interval of $J$ sites one has
$$
 \mathbb E[N^3;\ N\ge n_*]\le C J^3\log(e_{\rm nat}J)m           \tag{IM1}
$$
for an absolute integer $n_*$. Here $m$ is the critical
energy per site and $e_{\rm nat}$ is Euler's number.
The proof below in fact requires only finite critical energy
density. This is a full third moment estimate, with no upper
cutoff on the count.

For the remaining assertions use [the detuned box assumptions](DETUNED_BOX.md)
in any of the four regimes there. Write
$$
 J_1=\lfloor1/\lambda\rfloor,\quad A=B^{1/3},
 \quad K=\lceil\log B\rceil,\quad
 X_s=N_s/s,\quad N_s=N([1,sJ_1]).
$$
For all dyadic integers $1\le s\le 2A$,
$$
 \mathbb E X_s^3\le C,\qquad
 \mathbb E[X_s^q;\ X_s\le C_0 K]+
       K^q\mathbb E[X_s^2;\ X_s>K]\le C_{q,C_0}                 \tag{IM2}
$$
for any fixed $q>0$, $C_0>0$. All statements take
the thermodynamic limit first.

## Energy reserved for interior tags

Partition a long line into boxes of $J$ sites. Consider one
tagged insertion interval in the representation of
[the critical form](CONTACT.md#reassembling-the-ordered-particles).
If both immediate neighbours of the tag lie in the same box,
the moving particle stays in that box throughout its entire
legal insertion interval. The count in that box stays fixed.
Assign the whole nonnegative interval cost $M$ to that box and
count. This cannot allocate the same cost to two boxes.

Fix count $n\ge n_*$ there. Sum only over triples of consecutive
particles that exclude the first and last particles in the box.
Their physical spans sum to at most $2J$. For $n_*$ large, at
least $n/2$ such triples have span at most $T=\lceil 8J/n\rceil$.
For each, use [the local three-particle inequality](EXCLUSION.md#a-local-three-particle-inequality)
with the same covering in shifted coordinates $y_i=x_i-2i$.
Both fixed flanks are in this box. Clipping the common interval
to these flanks keeps all the internal edges and anchors in the
same count. At an anchor the middle particle's whole insertion
interval has the cost paying for that anchor. On moving edges
each of the three possible tags has both neighbours in the box.
The clipping and sorting proof of (15), with at most three triples
per moving index and bounded covering multiplicity, therefore gives
$$
 n\Pr(N=n)\le C T^2\log(e_{\rm nat}T)\,M_{J,n},
$$
where $M_{J,n}$ is the expected assigned cost in this box at
count $n$, including its probability. Since $T\le9J/n$,
summing proves (IM1) by the mean box energy bound $Jm$.
More precisely one may sum over any subset of $n\ge n_*$
and use **only** its assigned energies. The usual ring cut
has vanishing cost per site on taking the bulk limit.
The argument applies to mixed states by purification.

## The intermediate length controls both sides

The first bound of (IM2) follows from (IM1), since
$\log(e_{\rm nat}sJ_1)=O(B)$. Take $S$ the largest dyadic
integer at most $B^{1/7}$. The estimates of
[the detuned theorem](DETUNED_BOX.md) give, for a fixed
sufficiently large $C_1$,
$$
                \mathbb E[(X_S-C_1)_+^2]\le C/S.
$$
Use that theorem at scaled length $\lambda SJ_1$ and adjust
the bounded factor $1+O(\lambda)$ in the density. This also
follows directly from (DB2) and its second-moment tail,
including at the continuous edge. For $s\ge S$, tile the interval by
$s/S$ boxes of $SJ_1$ sites.
Convexity gives the same bound for $X_s$. In (IM2) the
part $X_s>2C_1$ then costs at most $O_{q,C_0}(K^q/S)$
for $K>2C_1$.

For $s<S$ the [constant-mode substitution](THIN.md#a-larger-box-at-the-same-parameters)
changes the count law in variation by $O(S^{-2})$, giving
$\operatorname{Bin}(N_S,s/S)$ conditionally on $N_S$.
The bad event $N_S>2C_1S$ has probability $O(1/S)$.
Off this event the conditional exponential moment of the
new $X_s$ at exponent one is at most
$\exp(2C_1s(e_{\rm nat}^{1/s}-1))\le C$. This proves the
truncated moment estimate with additive error $O(K^q/S)$.
Also $\Pr(X_s>K)\le C(1/S+e_{\rm nat}^{-K})$. Hölder with
the full third moment gives the remaining bound even after
multiplication by any fixed power of $K$.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
