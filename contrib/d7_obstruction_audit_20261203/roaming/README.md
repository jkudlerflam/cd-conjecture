# Gap of the two-bit roaming pilot

**[Certified at leading order.]** In the November 30 roaming model with $n=2$, $w=w_t=1$, charged energy $\Delta=6$, an energy cost of 10 per L datum, a hard ban on L–R adjacency, fixed outer walls and the specified antisymmetric pair source, the two-by-two one-body symbol has one band of each sign for every cell momentum. In units of the coefficient of $\lambda^2g^2$,

$$
3.8132\times10^{-12}
< \min_{j,k}|E_j(k)|
\le 3.8133\times10^{-12}.
$$

This applies at zero added background field and at the vacuum-subtracted energy used in the original pilot. The literal segment contains three cell payloads. The Bloch symbol comes from translating the contribution of that one junction. The pilot provides evidence for a gapped member of this specific roaming rule table. Larger cells, other physical controls, higher perturbative orders and an interacting thermodynamic limit require their own analysis. [Original pilot](../../small_d_unbounded_20261130/explore/d2_brute.py)

**[Certified control.]** Replacing the A-head walk sign $(-1)^{\rm bit}$ by $+1$ while keeping the other rules and inputs fixed also gives a gap. Its minimum absolute band energy lies between $7.69863\times10^{-11}$ and $7.69864\times10^{-11}$. Thus this pilot cannot attribute the absence of crossings to that sign alone. The published signed bands disperse strongly, with the positive eigenvalue about $8.76\times10^{-9}$ at $k=0$ and $3.81\times10^{-12}$ at $k=\pi$. The flat strong-orbital energies of the independent-walker argument are an approximation.

## Check

The charged-sector Hamiltonian is $H_0+gV$ and $S$ injects the two port orientations. The coefficient of $g^2$ in $-S^t(H_0+gV)^{-1}S$ is $-(VH_0^{-1}S)^t H_0^{-1}(VH_0^{-1}S)$. The script computes that coefficient in exact rational arithmetic and subtracts its vacuum value from the one-particle block.

Every walk preserves the relative order of the two heads and the order and occupation of the data. Multiplying a state by $(-1)^P$, where $P$ counts occupied bits to the left of each A head and sums over those heads, removes all data-dependent signs from the walks. The same gauge enters each insertion of the port and the conversion. Every sector then uses the same strictly diagonally dominant $210\times210$ walk matrix. An independent floating-point evaluation using the original 7,560-state literal graph, with $H_0$ and $V$ extracted separately, differs from the resulting one-body matrix by at most $6.4\times10^{-23}$ (relative to its largest entry, $1.5\times10^{-14}$).

The Hermitian Bloch symbol has range two in cell units and real-space coefficients are real. Its determinant at energy $E$ is a polynomial of degree at most four in $x=2\cos k$. A rational Sturm sequence checks strict negativity on $[-2,2]$ both at $E=0$ and at $E=\pm3.8132\times10^{-12}$. At the next quoted threshold one of these tests fails, giving the upper bound.

From the repository root run the following command with python-flint 0.9.0. Both checks take about three seconds on one CPU. This is an independent Codex AI calculation.

    python3 contrib/d7_obstruction_audit_20261203/roaming/check.py
