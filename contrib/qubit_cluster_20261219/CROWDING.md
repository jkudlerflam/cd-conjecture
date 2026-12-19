# Removing configurations with many close pairs

**[Proved.]** Use the [real resonance comparison](RESONANT_ANGLE.md)
on the line with weakly ordered coordinates $y_i=x_i-2i$.
For fixed integer $R\ge2$ put
$$
      n_R(y)=\#\{1\le i<N:y_{i+1}-y_i\le R\}.
$$
For all counts $N$ and all compactly supported $f$,
$$
     \sum_{y:n_R\ge10} n_R(y)^3|f(y)|^2
                         \le C_R N^2\mathcal M_c[f].             \tag{AC}
$$
In particular for fixed $\alpha>0$ and $N$ sufficiently
large the squared mass at $n_R\ge\alpha N$ is at most
$C_{R,\alpha}\mathcal M_c[f]/N$. This includes the
case where every close pair is very far from all the
others. The estimate uses three disjoint gap conditions
and does not require a global lower bound on the full
product of resonant profiles.

## Three independent insertions

Select three indices $i\le N-1$ with mutual differences
at least two. Freeze all tags except the three selected
ones. Their three insertion intervals are independent
because at least one fixed tag separates any two.
For each selected tag the event in $n_R$ restricts
it to at most $R+1$ positions at the right end of
its interval. Let $s_i=y_{i+1}-y_{i-1}+1$ be the
interval size, with $s_1=\infty$ for the semi-infinite
left end.

Divide $f$ by just the profiles touching the three
moving tags. The quotient $G$ has norm bounded by
a constant times that of $f$, since only six factors
at most were removed. Its internal edge cost on the
rectangular product is bounded by a constant times the
three tagged energies, by (18) with the profile of
[the real comparison](RESONANT_ANGLE.md#uniform-bounds-at-both-ends).

For any target site in the rectangle use a cube of
side $T=\min_i s_i$ containing that site. The squared
value of $G$ there is bounded by
$$
        C T^{-3}\sum_{\rm cube}|G|^2
                        +C\sum_{\rm cube\ edges}|\nabla G|^2.
$$
Indeed in the Neumann cosine expansion the zero term
gives the first estimate. For the rest, Cauchy-Schwarz
with eigenvalue weights costs at most
$C T^{-1}\sum_{0<|j|\le 2T}|j|^{-2}=O(1)$ in three
dimensions, using the product eigenvector sup norm
and the sine lower bound. This is valid also at $T=1$.

Sum over the at most $(R+1)^3$ targets. After summing
over the frozen backgrounds, the bound for these
three simultaneous events is
$$
       C_R\sum_{i\ \mathrm{selected}}
           \left(\mathcal M_{c,i}[f]+\sum_y s_i^{-3}|f(y)|^2\right),
$$
where $\mathcal M_{c,i}$ denotes the whole tagged form.
Here $T^{-3}\le\sum s_i^{-3}$. The total of the
$s_i^{-3}$ terms over all indices is $O(\mathcal M_c)$
by [triple exclusion (15)](EXCLUSION.md) with the same
uniform real-profile extension. Indeed on dyadic
lengths $2^j$ the bound costs $C(1+j)2^{-j}\mathcal M_c$.
The end index contributes zero.

Each index occurs in $O(N^2)$ choices of three tags.
With $n_R\ge10$ there are at least $c_0 n_R^3$
admissible triples of these indices. Selecting one
index deletes at most three candidates. Summing proves
(AC).

## A cutoff with small form error

Fix $0<\alpha<1/4$. Choose a Lipschitz function
$\psi$ equal to zero through $\alpha$ and $\pi/2$
from $2\alpha$ on. Split
$$
    f_0=f\cos\psi(n_R/N),\qquad f_1=f\sin\psi(n_R/N).
$$
For either $Q=\mathcal M_c$ or the odd form
$Q=\mathcal I$ of [the circulation proof](CIRCULATION.md),
$$
   |Q[f]-Q[f_0]-Q[f_1]|\le C_{R,\alpha}N^{-2}\mathcal M_c[f].
                                                                    \tag{AD}
$$
A hop changes $n_R$ by at most two. The off-diagonal
multiplier in this difference is one minus the cosine
of a change $O_\alpha(1/N)$, zero unless both configurations
have $n_R\ge\alpha N-2$. Each absolute row sum is $O(N)$,
so (AC) proves (AD). Thus
$$
   \mathcal M_c[f_0]\le (1+C_{R,\alpha}N^{-2})\mathcal M_c[f],
     \qquad |\mathcal I[f_1]|\le C_{R,\alpha}\mathcal M_c[f].
$$
The first bound uses positivity, the second just the
row bound and (AC). All cutoff assertions are for
sufficiently large $N$ at fixed $R,\alpha$.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
