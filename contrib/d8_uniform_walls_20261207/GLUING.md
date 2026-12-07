# Comparing a wrong wall pattern with the selected ring

Let $M=n+2$, $b=M+1$, and use the eight-state bond with the unit express termination and the chemical potential of the [scalar selector](../d8_wall_band_20261204/SELECTOR.md). Allow a field $u$ per occupied bit and a signed imaginary data exchange $\chi$, both in units of $\tau=\lambda^2g^2$. Write $B=B_M$, $\kappa=5B$, $\nu=2F(M,M)-b\kappa$. Use any selector bounds with $0\le\delta(m,l)=F_\infty-F(m,l)$, $\delta(M,M)\le B$ and $\delta(m,l)\ge b_{M-1}$ for $1\le m<M$, satisfying $2b_{M-1}>(5M+5)B$. Either the original bounds or the [sharpened scalar estimates](../small_d_campaign_20261207/SCALAR_COST.md) suffice with their respective prescription for $\nu$. Set $F(m,l)=0$ if either interval is empty. In this convention the short-cell bound extends to an empty leg because $F_\infty\ge\delta(M-1,M)\ge b_{M-1}$.

## A length-weighted scalar margin

Suppose a cyclic list of bulk interval lengths $m_i\ge0$ has at least three walls. Write $r$ for the number with $m_i\ne M$, $N_0$ for the number of empty intervals, and define

$$
 W=\sum_{m_i>M}(m_i-M)+\#\{i:m_i<M\}.
$$

At order $\lambda$ the unavoidable cost is $2\lambda N_0$, one missing flank for each side of a wall-wall bond. At order $\lambda^2$ the scalar excess over the density $-\kappa$ is at least $BW$. Indeed the cell contribution is

$$
 \kappa(m_i-M)+2[\delta(m_i,m_{i+1})-\delta(M,M)].
$$

A good cell followed by a wrong cell can lose $2B$. Charge this loss to the following cell. A long cell then pays at least $5B(m_i-M)-4B\ge B(m_i-M)$. A short cell pays at least $2b_{M-1}-5MB-4B>B$. This includes two active junctions sharing a one-site interval. With three walls the unordered pair of intervals reached at an active junction is unique, so two different walls have orthogonal two-head intermediate spaces. The formula with zero legs follows because a wall missing a flank cannot emit the pair.

## Gluing lemma

For a cyclic list with at least three cells, remove the weak field and exchange on its wrong cells. Suppose it admits the following comparison for a partition into open runs of good cells and single cells. Cut $d\ge1$ junctions between the parts. The isolated single cells retain their bare intracell Hamiltonian, flank pins and any weak data terms still present. The open-run Hamiltonian is common to identical ordered runs. Remove the wall chemical potentials and missing-flank constants separately. Assume that the bottom energy differs from the sum of the part bottoms **minus** $2\lambda^2\sum_{j\ {\rm cut}}F(m_j,m_{j+1})$ by at most $d\eta$. A good singleton belonging to a run uses the same open-run convention on both sides. The [microscopic seam estimate](SEAMS.md) proves these hypotheses for the physical bond.

Choose $L\in b\mathbb N$, with at least three target cells. If $r>0$, cut every junction incident on a wrong cell, at most $2r$. There are $h\le r$ nonempty remaining good runs. Keep all their exact bottom energies, including their interacting payloads. The length in wrong cells is a multiple of $b$, so it can be replaced by

$$
 f=\frac1b\sum_{m_i\ne M}(m_i+1)\le r+W/b
$$

fresh target cells. Concatenate the same good runs and the $f$ single cells on a compatible selected ring. Cutting this ring between its parts uses at most $h+f$ seams. The replacement lengths need only add up over the entire ring. No individual wrong run needs to be divisible by $b$.

Each bare wrong part has nonnegative energy above the constants after deleting its weak data controls. The all-zero data word with a $P$ wall gives energy zero above the constants in each fresh target part, including its imaginary exchange. Restoring the original wrong-cell controls lowers the comparison by at most $d_-\lambda^2g^2\sum_{m_i\ne M}m_i\le d_- b\lambda^2g^2 W$, where $d_-=\max(0,-u)+|\chi|$. There are at most $m_i$ bulk-bulk bonds in such a cell. The internal selected junctions are identical on the two sides. Adding their scalar contributions to both sides gives exactly the scalar comparison above. Since $2r+h+f\le(4+1/b)W\le5W$, the exact energy excess satisfies

$$
 E_{\rm wrong}-E_{\rm target}
 \ \ge\ 2\lambda N_0+
   [B\lambda^2-5\eta-d_-b\lambda^2g^2]W.                     \tag{1}
$$

In particular $5\eta/\lambda^2+d_-bg^2\le B/2$ gives at least $B\lambda^2W/2$ above the selected sector. One arbitrarily long wrong cell and a finite number of wrong cells in an arbitrarily long good run are both included. This comparison minimizes over all microscopic charges.

Cutting every junction on the selected ring and testing the all-zero bare singletons also gives

$$
 E_{\rm target}\le-\kappa\lambda^2 L+(L/b)\eta.             \tag{2}
$$

The few-wall sectors and the physical hypotheses for the comparison are treated in the companion proofs.
