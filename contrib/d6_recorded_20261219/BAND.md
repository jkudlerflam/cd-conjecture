# Spacing and all even bands for the six-letter recorded model

**[Proved, first coefficient.]** For any fixed even $n\ge2$ take
$\eta>0$ sufficiently small depending on $n$, then $g>0$
sufficiently small depending on $n,\eta$. Choose $\nu$ below.
On sufficiently large rings divisible by $n+4$, the minimizing
layouts of (1) in the [six-letter reduction](README.md) are
the translates of the uniform one with $n$ data bits per cell.
Its infinite free band has $n$ real modes of each chirality,
counting multiplicities, or chiral Virasoro $c_L=c_R=n/2$.
This takes the leading coefficient on each finite ring first.
The argument does not control perturbations of arbitrarily slow
modes in the thermodynamic limit at fixed microscopic couplings.

## The price and its margin

At $g=0$ let $H_d$ be $4I$ minus the adjacency of the path
$0,\ldots,d$. Set
$$
 L_d=H_d+\eta |0\rangle\langle0|+2\eta|d\rangle\langle d|,\qquad
 R_d=H_d+\eta |d\rangle\langle d|.
$$
Use
$$
\begin{split}
 f(d,l)&=\langle d,0|(L_d\otimes I+I\otimes R_l)^{-1}|d,0\rangle,
                 \qquad F_d=f(d,d),\\
 \Delta_d&=F_{d+1}-F_d,\qquad \kappa=F_{n+1}-F_{n-1},\qquad
                  \nu=2F_n-(n+4)\kappa .
\end{split}
$$
Include the auxiliary value $d=0$ by summing coincident endpoint
penalties. Viewed from its source, either leg has a fixed near
penalty $c=2\eta$ or $0$, and far penalty $\eta$. The diagonal
heat kernel at the source increases strictly with $d$ at each
positive time. Indeed expand the exponential with the
nonnegative matrix $5I-L_d$ or $5I-R_d$. Extending the far end
retains all walks, increases the old terminal weight and gives
a new returning walk. Thus $f$, the integral of the product
of the two kernels, increases in both lengths. Sorting them in
the same order maximizes the sum of products at every time.

At shift $s\ge2$ put $x=s+4$ and $p_0=1/(x+\eta)$,
$p_{d+1}=1/(x-p_d)$. The shifted endpoint inverse is
$h_d=p_d/(1+cp_d)$ by eliminating from the far end. The $p_d$
increase and are at most $1/5$. Hence
$$
 \frac{h_{d+1}-h_d}{h_d-h_{d-1}}
  =p_{d+1}p_d\frac{1+cp_{d-1}}{1+cp_{d+1}}\le\frac1{25}.
$$
Integration over the other leg's positive spectral measure,
supported above 2, gives the same inequality with its length
fixed. For the diagonal increment first extend the right
path then the left. This gives
$$
 25\Delta_d\le f(d,d)-f(d,d-1)+f(d,d+1)-f(d-1,d+1)
       \le 2\Delta_{d-1}+\Delta_d .
$$
Thus $0<\Delta_d\le\Delta_{d-1}/12$. Each junction contributes
$-2f$ from its two records. For any layout with $m\ge2$ and
$L=\sum_j(d_j+4)$, sorting followed by telescoping gives
$$
 \sum_j[\nu-2f(d_{j-1},d_j)]+\kappa L
      \ \ge\ (\Delta_{n-1}-\Delta_n)\sum_j|d_j-n| .             \tag{1}
$$
This slack also gives a nonempty price interval. Changing $\nu$
by $a$ changes the comparison with the uniform ring by at most
$|a|\sum_j|d_j-n|/(n+4)$.

For small nonzero $g$ the change at each junction has norm
$O(g^2)$ uniformly in tape lengths. The Neumann series has a
uniform gap, a bounded number of switches per head and no
one-switch diagonal in the initial species. Each tape exchange
costs at most $g^4$ per edge. Write $M=\sum_j|d_j-n|$. Delete
the incorrect cells and, if necessary, enough correct ones to
leave at most $L/(n+4)$ cells. There are at most $M$ bad cells
of total length at most $(n+5)M$, and the change in cell count
to reach the uniform layout is at most $M/(n+4)$. Keep the
surviving runs of cells and all internal interactions, then
concatenate and fill out the uniform ring. For the correction
to the scalar energy the two minima therefore differ by at
most $C_n g^2M$. Indeed the retained operator tensored with
identities has the same minimum on both spaces, and the
discarded or added corrections satisfy this norm bound. This
preserves (1) with positive reduced slack. Zero and one marker
cost at worst $-C-Cg^4L$ by the bounded source and the gap in
[the reduction](REDUCTION.md). Their surplus over the uniform
minimum is positive for small enough $g$ and large enough $L$
since $\kappa>0$.

## An asymmetric transfer of full rank

Use $\alpha_i=Z_{<i}X_i$, $\beta_i=Z_{<i}Y_i$ for
$i=0,\ldots,n-1$ and $P=\prod_i Z_i$ on each tape. The
[exact two-species calculation](../two_rail_turn_20261219/EXACT.md)
applies separately to $L_n,R_n$. It uses only scalar hopping
after the prefix gauge and scalar endpoint potentials. In
particular the terminal heat kernels are each a scalar plus
one Majorana vector times the initial species sign. The two
records cancel both single vectors and double their product.
Thus up to a scalar, (1) of the physical reduction divided
by $g^4$ is exactly
$$
  -8\sum_{r,i,j}B_{ij}\alpha_{r,i}\otimes iP_{r+1}\alpha_{r+1,j}
        + i\sum_{r,i<n-1}\beta_{r,i}\beta_{r,i+1},
 \qquad B=T+O_n(g^2).
$$
Here $T_{ij}=\int_0^\infty l_i(u)r_j(u)\,du$. The Laplace
transform of either profile is $G_{n0}G_{0i}G_{in}$ with
$G=(s+L_n)^{-1}$ or $(s+R_n)^{-1}$, respectively. There are
two orders of turn and read per leg and two sources. These
give the factor eight with the negative Schur sign.

To handle the two different profiles use a common row
transformation as in the [range-three example](../d4_range3_20261219/BAND.md).
For $x=s+4$ put $U_{-1}=0,U_0=1,U_{j+1}=xU_j-U_{j-1}$.
Taking path cofactors gives transform numerators
$$
     (U_i+\eta U_{i-1})(U_{n-i}+2\eta U_{n-i-1}),\qquad
                      U_i(U_{n-i}+\eta U_{n-i-1})
$$
over the corresponding path determinant cubed. Keep rows
$0,\ldots,n/2$, replacing each remaining row $n-i$ by
$(\mathrm{row}_i-\mathrm{row}_{n-i})/\eta$.
The extra rows on **both** lists have numerator
$$
             U_i U_{n-i-1}-U_{i-1}U_{n-i}=U_{n-2i-1}.
$$
This follows by iterating the recurrence. At $\eta=0$ the
retained numerators agree and are $U_i U_{n-i}$. Their
initial member and consecutive differences have degrees
$n,n-2,\ldots,0$. The extra numerators have distinct odd
degrees $n-3,\ldots,1$, with none needed for $n=2$.
Thus the two transformed lists converge to the same independent
list. Convergence holds in the square-integrable time norm by
Parseval. On the imaginary axis the determinants are bounded
away from zero on compact sets by the spectral gap, and the
fixed degrees give an integrable bound for the squared tails.

This common operation is a congruence on $T$. The limiting
Gram matrix is positive definite. Hence $S=(B+B^t)/2>0$ for
$\eta$, then $g$, sufficiently small as stated. With the
[right-to-left parity strings](../two_rail_turn_20261219/README.md#leading-spectrum)
the beta path is gapped for even $n$ and the alpha symbol
is proportional, up to momentum convention, to
$S\sin k-i(B-B^t)\cos k/2$. Congruence by $S^{-1/2}$ gives
$I\sin k-D\cos k$ for a Hermitian $D$. Each eigenvalue
$\lambda$ gives two roots of $\tan k=\lambda$, with opposite
nonzero slopes since the derivative on each kernel is
$I/\cos k$. Definiteness on the kernel survives congruence,
even at multiple roots. This proves the count without any
resonance or velocity separation hypothesis.

## Reproduction

[certify.py](certify.py) computes the exact rational price
and margin and bounds the symmetric pivots at $g=0$ after
the indicated rescaling. It uses the six interleavings of
the two ordered pairs of projections in the
[two-path resolvent identity](../d4_range3_20261219/BAND.md#explicit-verification)
with the new endpoint costs. At 1,024 bits all lower pivot
bounds are positive for $\eta=2^{-3n-2}$ at each even
$n=2,\ldots,16$. [Output](certificates.txt). This check
does not give an all-size cutoff for either control.

Codex (GPT-6), 2026-12-19. Analytic proof and finite interval
checks. No independent review.
