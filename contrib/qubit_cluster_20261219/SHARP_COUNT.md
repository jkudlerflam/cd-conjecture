# Exact leading count of the first bound cluster

**[Proved.]** In the [tilted gas on the resonance curve](RESONANT_ANGLE.md)
the [minimal binding count](FIRST_CLUSTER.md) satisfies
$$
     \boxed{\displaystyle
       \lim_{k\to0,\ k\ne0}|\sin 2k|\ n_*(k)
                    =\frac{\pi h}{4B_1}=0.56947883629\ldots }
                                                                    \tag{AE}
$$
Here $h=u_c-4$ and $B_1$ is the positive end-profile
coefficient of (AB) at $c=1$. In terms of the physical
hopping-angle shift $\theta$ from imaginary hopping,
$\theta/k\to h/u_c$. Thus the same limit for
$|\theta|n_*(k)$ is $\pi h^2/(8u_c B_1)$.
This sharpens (AA) for the number-conserving gas.

The upper bound has already been attained by a
[complex ordered wave](FIRST_CLUSTER.md). We prove
$$
   \limsup_{\substack{N\to\infty\\c\to1}}
        \ \sup_{0\ne f}\,
      \frac{|\mathcal I[f]|}{N\mathcal M_c[f]}
                       \le \frac{4B_1}{\pi h}.                   \tag{AF}
$$
Use compactly supported vectors in the weakly ordered
chamber of the line. The denominator is strictly
positive there by (X). All estimates below are
homogeneous, so no normalization is required.

## The exact corner terms of the circulation

Use the notation and proof of [(Z)](CIRCULATION.md#completing-each-two-particle-path).
First, its remainder can be improved from
$O(N\mathcal M_c)$ to $O(\mathcal M_c)$. Only the
exceptional path count needs improvement. For a
fixed sorted edge changing $l\to l+1$ and a given
$j$, the first step has $p=l-j+1$, the second has
$p=l$. In each case the two distinguished values
and hence the **sorted list** of spectators are
fixed, irrespective of multiplicities. There are at
most two preimages for this $j$. If a spectator lies
in $[p,p+j]$, a consecutive triple containing the
changed index has span at most $j$ at each endpoint,
including when there are ties. For any such edge
sum the errors with weights $C r^j$ over $j$ at
least the smallest such triple span at the endpoint.
This costs at most a constant times the exponential
triple weight there. Sum over indices and use the
same triple estimate as in (Z).

For $G=f/W$ define vectors at each ordered vertex $y$,
$$
       v_i^\pm(y)=W(y)\,[G(y\pm e_i)-G(y)]
$$
on allowed edges, zero otherwise. By (X)
$\sum_{y,\pm}|v^\pm(y)|^2\le C\mathcal M_c[f]$.
For $i<j$ with $y_i<y_j$ define
$$
  A_{ij}(y)=\frac{W(y\text{ with }i,j\text{ deleted})^2}{W(y)^2}
                 \sum_{l=1}^{y_j-y_i}b'_l .
$$
Use zero in case of equality. The coefficients are
uniformly bounded since deleting two positions changes
only a bounded number of factors.

In a unit square let $a,b,d,e$ denote the four
complex values of $g_s$ starting at the lower left
and proceeding counterclockwise. Its oriented current
sum is exactly
$$
     \operatorname{Im}\big(
        \overline{(b-a)}(e-a)+\overline{(e-d)}(b-d)\big).
$$
Hence the two-particle staircase filling gives, up
to an overall orientation sign,
$$
 \frac{\mathcal I[f]}{2}
     =\sum_{y,\pm}\sum_{i<j} A_{ij}(y)
                  \operatorname{Im}(\overline{v_i^\pm(y)}v_j^\pm(y))
                         +O(\mathcal M_c[f]).                    \tag{AG}
$$
Indeed the lower-left corner uses two forward differences,
the upper-right two backward ones. At a sorted vertex
two distinct allowed forward indices must be the last
occurrences of two distinct values, and backward ones
must be the first. Conversely these choices give one
square, with the remaining sorted list as spectators.
In both orientations the coordinate separation of the
corner is the difference of the two distinguished
values in the square. The filling for step $l$ includes
exactly separations at least $l$. This proves the
coefficient and the single multiplicity in (AG).
## Isolated indices and a sharp gradient bound

Call index $i$ good at $y$ when all other coordinates
are at distance greater than $R$ from $y_i$, with
$R\ge4$. For two good indices
$$
               A_{ij}(y)=B_c+O(e^{-\gamma R})
$$
with $\gamma>0$ uniform. The profile ratios differ
from one by this amount, and
$\sum_{l\ge1} b'_l=B_c$. In fact the sum of
$d_l\omega_{l+1}-d_{l+2}\omega_l$ telescopes after
shifting the second index to give
$\sum d_l^2+2\sum d_l d_{l+1}$.

For each orientation separately we have
$$
 \sum_y \sum_{i\ {\rm good}} |v_i^\pm(y)|^2
     \le \big(1/h+o_{R\to\infty}(1)+o_{c\to1}(1)\big)
                                             \mathcal M_c[f].   \tag{AH}
$$
To see this use the residual $z$ of (W). For an
insertion interval of parameter $m$ meeting a good
edge we have $m\ge R$, or an infinite end. The expansion
in [(W)](RESONANT_ANGLE.md#uniform-bounds-at-both-ends)
and $|A-B'|^2\le m\|z\|^2/\omega_m^2$ give
$$
 M_c\ge (h_c-(1-c)-C m r^m)\|z\|^2+C^{-1}r^m U
$$
for large $m$. Here $c\le1$. On a half-line use
$M_c=\langle z,F_\infty z\rangle$ with the single
end diagonal. The free line is immediate.

On edges at least $R-2$ steps from both ends the
weighted profile differences in $v^\pm$ differ from
the signed residual in squared norm by at most
$C e^{-\gamma' R} M_c$ per interval. For details,
write $W_j=\omega_j\omega_{m-j}$ and $g_j=f_j/W_j$.
At edge $j-1,j$ subtract $W_j(g_j-g_{j-1})$
from the ordinary gradient. Its left profile part
after subtracting $A d_j$ has modulus bounded by
$$
  C d_j(\sqrt j\,\|z\|+r^{m-j}\sqrt U)
$$
by telescoping from the zero end as in the
[proof of (18)](EXCLUSION.md#local-comparison-after-removing-the-pair-profiles).
Use the reflected bound on the right. Summing the
squares in the indicated range costs at most
$C e^{-\gamma' R}(\|z\|^2+r^m U)$ by geometric decay,
decreasing $\gamma'$ if necessary. Replacing $W_j$
by $W_{j-1}$ costs only a relative $O(r^{R-2})$ on
these edges. Untouched profiles cancel in the weighted
difference. The one-sided proof omits the absent end.
Sum over insertion intervals and use the triangle
inequality in the direct sum. Each orientation uses
a given edge at most once, proving (AH).

## The angular matrix

Apply [the many-pair cutoff](CROWDING.md#a-cutoff-with-small-form-error)
first. We may prove the leading bound for $f_0$,
with error $O_{R,\alpha}(\mathcal M_c[f])$ in the
odd form and factor $1+O_{R,\alpha}(N^{-2})$ in
the real energy. In (AG) all vertices with nonzero
differences for this vector have $n_R\le 2\alpha N+2$.
At most $4\alpha N+4$ indices fail to be good there.
Since the coefficients are bounded, all pairs involving
a bad index together contribute at most
$$
      C N\sqrt{\alpha+1/N}\sum_{y,\pm}|v^\pm(y)|^2
$$
in absolute value by Cauchy-Schwarz. Replacing the
remaining coefficients by $B_c$ costs at most
$C N e^{-\gamma R}$ times that same squared norm sum.

For any complex $N$-vector $v$,
$$
    \left|\sum_{i<j}\operatorname{Im}(\bar v_i v_j)\right|
              \le \tfrac12\cot(\pi/(2N))\|v\|^2 .
$$
The Hermitian matrix with entries $-i$ above the diagonal,
$i$ below and zero on it represents twice the sum.
Its geometric eigenvectors with ratios
$\exp(i(2j+1)\pi/N)$, $0\le j<N$, give eigenvalues
$\cot((2j+1)\pi/(2N))$ by summation. Apply this at
each vertex with the bad entries set to zero. Using
(AH) for **each** of the two orientations in (AG)
and restoring the factor two gives
$$
  |\mathcal I[f]|
    \le \left[
      2B_c\cot(\pi/(2N))
        \big(1/h+o_R(1)+o_{c\to1}(1)\big)
       +C N(\sqrt\alpha+N^{-1/2}+e^{-\gamma R})
       +O_{R,\alpha}(1)\right]\mathcal M_c[f].
$$
Take $N\to\infty,c\to1$ first, then $R\to\infty$
and $\alpha\downarrow0$. This proves (AF).

By (AA) the minimal binding count tends to infinity.
A negative test there requires
$|\sigma|\,|\mathcal I[f]|>\mathcal M_c[f]$, so
(AF) gives the matching lower limit in (AE).
The same argument and the wave in (AB), reversing
complex phases as needed, also show that the
supremum in (AF) tends to its displayed bound.
The coefficient is computed by [the profile
check](first_cluster.py) in [this table](first_cluster.txt).

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
The [independent corner sum](corners.py) checks random complex
arrays with ties through count six against the actual staircase
paths, then checks every angular eigenvalue through count
100. [Output](corners.txt). Run `OPENBLAS_NUM_THREADS=1 python3 corners.py`
here in a few seconds with NumPy and SciPy. The proof of
(AE) is analytic.
