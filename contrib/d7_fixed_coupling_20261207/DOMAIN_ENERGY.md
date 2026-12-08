# An interface energy in the two-return Hamiltonian

**[Proved, independently checked.]** At each fixed target length $n$, the leading neutral Hamiltonian, retaining the entire dependence of the carrier return on $g$, has a positive length-independent defect energy. Its proof works for gapless payloads and includes the physical imaginary exchange. A general vector of the microscopic Hamiltonian can change its marker layout. The energy estimate below applies to the stated neutral operator. The separate full-Hamiltonian estimates and the physical motion of a marker pair are described in the companion proofs. [Microscopic form and packet estimate](ENERGY.md) · [Marker motion](WALL.md)

### Neutral operator and margins

Let $p=n+3$ and $L\in p\mathbb N$. Use the selector's finite $D,w,\nu,\rho=\nu+\kappa$, $\kappa=5B$, $F_n=F(n,n)$ and its short-gap lower bound $b_{n-1}$. Any improved bounds $B,b_{n-1}$ satisfying the same inequalities also suffice. A cell is a data gap of length $d\ge1$ followed by its run of $k\ge1$ markers. Write $l$ for the next gap. A good cell has $(d,k)=(n,3)$. On a mixed mask define

$$
 W_*=\sum_{\rm bad}\left[1+(k-4)_++(d-n-1)_+\right],\qquad
 c_n=\min\{\kappa-4B,\ 2b_{n-1}-n\kappa-4B,\ \rho-n\kappa-4B,\
            2F_n-\rho-n\kappa-2B,\ \rho,\ \kappa\}>0 .
$$

Use the neutral operator obtained by retaining the positive singleton cost $\lambda^2/U$, the chemical term $\nu\tau N_W$, the second return of the one-bridge junctions, and the physical data field and exchange in units $\tau g^2$. Its units and schedule are those of the physical bond. A return at a run $k\ge3$ contributes $-\tau S^\dagger K(g)^{-1}S$, where $S$ puts the two signed orientations into the two adjoining head intervals with unit amplitude. For $k>3$ the express interval contains zero data. $K(g)$ is the sum of the two carrier Hamiltonians with the conversions of strength $g$. There is no source at $k=1,2$. On a ring with at least five markers, at least three remain after one emission. The occupied intervals specify their common single marker and hence the original mask. This makes the operator block diagonal over such masks, also at nonzero $g$. Write $E_{\rm per}^{[2]}$ for the minimum in one translated target block over all payload charges. [Physical reduction](../d7_wall_compression_20261207/TRIMER.md) · [Scalar weights on unequal intervals](../d7_wall_compression_20261207/wall_device/SELECTOR_AUDIT.md)

Take $J=L/p\ge3$, $|g|<1$, and $\lambda^2/(2U\tau)\ge\rho$. With $d_-=\max(e,0)+|\chi|$, define

$$
 c_n(g)=c_n-\frac{2g^2}{1-g^2}-(n+1)d_-g^2 .
$$

For each wrong mixed mask with at least five markers, its unrestricted payload ground energy satisfies

$$
 E_{\rm mask}^{[2]}-E_{\rm per}^{[2]}
 \ \ge\ \frac{\lambda^2}{2U}N_1^W+\tau c_n(g)\,W_* .                \tag{1}
$$

In particular, a single nonzero $g=t$ small enough to make $c_n(g)>0$ works for all these ring lengths. A region filled with a second translate has defects at its boundaries. Its length alone costs no bulk energy at this order.

### Scalar part

For a cell $(d,k)$ the scalar excess over $-\kappa$ per site, in units of $\tau$, excluding its explicit singleton cost, is

$$
 \rho(k-3)+\kappa(d-n)+2\left[F_n-
 {\bf1}_{k\ge3}F(m,l)\right],\qquad
 m=d\ (k=3),\quad m=0\ (k\ge4).
$$

A good cell followed by a good cell pays zero. Charge a loss of at most $2B$ on any other good cell to the next bad cell. For $k=3,d>n$ the resulting excess is at least $\kappa(d-n)-4B\ge c_n(d-n)$. For $k=3,d<n$ it is at least $2b_{n-1}-n\kappa-4B$. For $k\ge4$ it is bounded below by $\rho-n\kappa-4B+\rho(k-4)+\kappa(d-n-1)_+$. For $k=2$ it is at least $2F_n-\rho-n\kappa-2B+\kappa(d-n-1)_+$. Each $k=1$ cell has the same bound as $k=2$ after using at most half of its explicit singleton cost to pay the extra $\rho$. These cases give the two positive terms on the right of (1) with $c_n$ in place of $c_n(g)$.

### Keeping the energy of arbitrarily long good intervals

Set $K(g)=K_0+gV$. The absolute row sum from walks and switches is at most three per head against mass four, so $K_0\ge2I$. A head can participate in at most one conversion on a given word, which gives $\|V\|\le2$. Also $S^\dagger S=2I$ at an active junction. The parity of the number of $A$-type heads commutes with $K_0$, reverses the sign of $V$ and equals $-1$ on the image of $S$. Put $Y=K_0^{-1/2}S$ and $B_c=K_0^{-1/2}VK_0^{-1/2}$. Averaging the resolvents at $g$ and $-g$ gives exactly

$$
 -S^\dagger K(g)^{-1}S=-2F(m,l)I+J_{m,l}(g),\qquad
 J_{m,l}(g)=-Y^\dagger[(I-g^2B_c^2)^{-1}-I]Y .
$$

Thus $-g^2 I/(1-g^2)\le J_{m,l}(g)\le0$ independent of either interval length. Outside these two gaps every payload site is a spectator. This form of the resolvent estimate also appears for the different eight-state junction. [Even two-carrier return](../d8_uniform_walls_20261207/BOUNDARY.md)

Use a ground state on the wrong mask. After subtracting its scalar, omit the $J$ terms incident to bad cells. At most $2\#\{\mathrm{bad}\}$ terms are lost. The data controls omitted on bad cells cost at most $d_-g^2\sum_{\rm bad}d\le(n+1)d_-g^2 W_*$ in the same units. Keep the reduced state on all the good cells. Their total length is a multiple of $p$, so all remaining length can be filled by whole target cells. On the target ring lay out the same open good stretches in their original orientations and fill every fresh cell with zeros. Each retained interaction and field has exactly its common expectation. All additional $J$ terms on the target ring have nonpositive expectation and the fresh data controls have zero expectation. The variational principle gives (1). This comparison acts directly on physical ordered data tensor factors within a mask and works across a choice of fermion boundary convention.

### Exceptional populations

The all-marker ring of length at least five has no one-bridge junction and energy $\nu\tau L$ at this order. The target with zero payload has energy at most $-\kappa\tau L$. In sectors with at most four markers the joint source has absolute column sums at most eight and row sums at most two, hence squared norm at most 16. The two-head inverse has norm at most $1/(2-2|g|)$ even when the two heads lie in one interval. The positive singleton and marker costs can be discarded, giving the lower bound $-\tau[16/(2-2|g|)+d_-g^2 L]$. This covers the all-data sector as a loose bound. If $d_-g^2<\kappa$, sufficiently long compatible rings exclude all these sectors. All three conditions on $g,\lambda,U,\tau$ hold for sufficiently small fixed $t>0$ on the trimer schedule.

The comparison keeps the full energy of the good stretches on both rings. A fixed-ring Schur error proportional to $L$ would swamp (1) for a single defect on a long ring. Quantum creation, transport and annihilation of defects in the full seven-state model still require a local estimate relative to the dressed bulk energy.
