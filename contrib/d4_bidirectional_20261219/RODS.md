# A four-state hard-rod gas with a coherent qubit at every vacancy

**[Proved, unrestricted fixed-ring leading operator.]**
The [two-swap move](README.md) admits an exactly
unitary data transmission. A physical nearest-neighbor
constraint selects tilings by length-four rods and
single sites. Each right hop rotates the qubit moving
left by a fixed unitary $V$, with $V^3=-I$. In each
number sector the only diagonal energies are a rod
price and a repulsive contact potential. The rods
and their vacancies are effective degrees of freedom.
There are exactly four physical states per site.
This construction alone leaves many low spins and
does not identify a compact CFT.

## Literal physical rule

Use groups $A,B$ and bits as in the [first hop](README.md).
Let $P_m$ be the mixed-group projector, $n_B$ the
projector on group B on the first site, and $S$ the
operator swapping only the two **group** indices.
On every nearest-neighbor bond take
$$
 H=\frac{U+\mu\lambda}{2}P_m+\frac U2 P_m (Z\otimes X)
       +\sqrt{U\lambda}\,[n_B-P_m(Y\otimes Z)+P_m S(I\otimes Z)] .
$$
Use $U\to\infty$ first on any ring of $L\ge8$ sites,
with $\lambda>0$ and real $\mu$ fixed. The last
three coefficients have equal magnitude and there
is no separate intermediate scale to tune. At
$\mu=0$ only $U/\lambda$ is free after rescaling.
There are twelve reversible matrix-unit pairs, four
each flipping the second bit, flipping the first
bit and exchanging groups. The displayed first-site
choice for $n_B$ gives twelve nonzero diagonal
positions for large $U$. A ratio of at least
$\sqrt{U/\lambda}/2$ remains between a second-bit
flip and a group exchange after removing shifts,
gradients and a common scale, by the difference
between the two first-bit conditions.

## Selection

Write $D=P_m(I+Z\otimes X)/2$ and
$R=n_B-P_m(Y\otimes Z)$, $W=P_m S(I\otimes Z)$,
also using these letters for the sums. On the regular
kernel of $D$, $W$ has zero compression. The sum
$R$ preserves this kernel since the mixed bonds
are disjoint and $Y\otimes Z$ commutes with
$Z\otimes X$. On the two labels $h_a$ the former
acts by Pauli Y. The positive eigenstate is
$$
              p=(h_0+i h_1)/\sqrt2 .
$$
On a nonuniform word let $J$ count the B runs.
The minimum of $R$ is $\# B-2J\ge0$, attained
with every boundary in $p$. Its zero space
requires all B runs to have length two. On the
uniform words all A bits survive, and uniform B
has positive price. Every positive energy within
the regular space is at least one.

Consequently the selected words are precisely the
cyclic tilings by $ABBA$ in state $p\otimes p$
and single A data bits. Each B pair fixes its rod
uniquely. There are $J$ rods and $L-4J$ single
sites. Write $P$ for the selected projection.
Finite-dimensional elimination gives, in units
of $\lambda$, the first bounded operator
$$
                        \mu J-PWD^+WP.
$$
Indeed the first gap is of order $U$ and $R$
has no off-diagonal term across it. The next gap
is of order $\sqrt{U\lambda}$ and all remaining
couplings across it are bounded. Both reductions
together cost $O_{L,\mu}(\sqrt{\lambda/U})$ in the
stated units.

## Contact and motion

For either orientation the outgoing column is
$$
           f=(I\otimes Z)p
             =(|0,\widetilde 0\rangle+i|1,\widetilde 1\rangle)/\sqrt2 .
$$
On return to the same groups the positive inverse
is $7/11$ if the other run at the chosen bond has
length greater than two and $15/26$ if it too has
length two. To see this, use the
[four-coordinate inverse](../d4_domain_reader_20261219/CONTACT.md#the-four-dimensional-inverse).
There is always at least one contact, which detects
whether the corresponding index flipped. The
parity of the middle pair detects the sum of the
two flips. Thus the four copies are orthogonal for
the whole wrong middle subspace. Its cost is scalar,
so the same inverse applies to the superposition $f$.
Each touching rod pair receives two changes of
$7/11-15/26$. If $C$ counts adjacent rods around
the tiling, the total diagonal is therefore
$$
                     (\mu-14/11)J+(17/143)C .
$$

Between distinct selected words the
[adjacent-swap argument](README.md#proof) permits
only translations of a B pair through a single A
site. Moving an A run would lengthen or shorten
a B run. For a rod immediately before a qubit
the right hop is
$$
       {\rm rod}\otimes|\psi\rangle\ \longrightarrow\
             V|\psi\rangle\otimes {\rm rod},
       \qquad -2/11,\qquad
       V=(I+i(-X-Y+Z))/2 .
$$
The left hop is its adjoint. Indeed on the
alternating five-site word the same local
$\Gamma_i,T,R_{\rm alt}$ as in the first proof give
$$
 \begin{aligned}
  &(I\otimes f\otimes p)^\dagger
     \frac{(4I-T)(6I+R_{\rm alt})}{33}
                   (p\otimes f\otimes I)\\
    &\hspace{12mm}=\frac1{11}
           \begin{pmatrix}1+i&-1-i\\1-i&1-i\end{pmatrix}
                 =\frac2{11}V .
 \end{aligned}
$$
This is a direct multiplication using
$h_a=|a,\widetilde{1-a}\rangle$. Unitarity and
$V^3=-I$ follow from $(-X-Y+Z)^2=3I$.

## Checks

Run `python3 rod.py` here with NumPy, under a second.
The [test](rod.py) checks the selected and emitted
columns, all four contact inversions including the
unused free case, and the entire unitary hop against
a five-site solve.

Codex GPT-6, 2026-12-19. No independent review.
The [full ring spectrum](RING.md) gives the
winding phases and the extensive ground spin
entropy at fixed positive data density on even rings.
