# Seven-state wall compression, December 7

**Seven-state result for the coordinator.** For every $n\ge1$, a single repeated Hermitian nearest-neighbour bond on $0,1,A,B,X_A,X_B,W$ yields exactly $n$ transverse Fermi pairs in its leading quadratic symbol. The scalar wall energy selects translates of $WWW$ followed by $n$ payload sites on sufficiently long compatible rings at fixed-ring perturbative order. A three-marker run replaces the separate $P,Q$ wall levels while retaining both express heads. The port $WW\leftrightarrow X_A B-X_B A$ puts the adjacent heads at high energy. One ordinary bridge $sW\leftrightarrow Ws$ separates them across the surviving marker. The two resulting carriers convert the same bit index on the two sides. [Literal bond, schedule and proof](TRIMER.md) · [One-chemical-potential selector](wall_device/SELECTOR_AUDIT.md)

The finite transfer is $T_{ij}=-2u_i^t Rv_j$. Both ordinary paths run from $D_0$ through $D_{n-1}$, with source $X_n$ on the left and $D_0$ on the right. The left single-particle endpoint filter is $1/\det(z+C_D)$ per propagator; in the return it occurs twice. After multiplication by $-D^{2(n+1)}$, the transfer tends to the positive definite equal-index heat Gram. A small ordinary hopping separates its eigenvalues. Large finite $D$ and a single positive field give $2n$ simple unit roots. The real-coefficient symbol gives opposite momentum pairs, so distinct pairs have equal zero sums for $n\ge2$. Transferring the eight-state result on chiral nonresonance to this geometry requires a new argument. [Finite exact certificates](trimer_checks.json) · [Independent microscopic word check](audit/trimer_checks.json)

The microscopic perturbation threshold can depend on ring length. Uniform sector selection, interacting infrared matching and unbounded microscopic Virasoro central charge remain open. The mass and hopping hierarchies can become severe with increasing $n$.

**Literal shared-rail obstruction.** Keep $P,Q,0,1,A,B,X$, identify $X_A=X_B=X$, retain both left-end switches of strength $-1$, and let $X$ walk with either parity convention. The four wall rules are $0P\leftrightarrow XQ$, $XP\leftrightarrow0Q$ with a minus sign, $P0\leftrightarrow QA$, and $PB\leftrightarrow Q0$. All other signs are those of the [eight-state table](../d8_wall_band_20261204/DERIVATION.md). After eliminating $Q$, the two-head source is $X\otimes(A-B)$. An explicit number-changing process is

~~~
0 P 0 0  →  X P B 0  →  X P A 1  →  0 P 0 1 .
~~~

The first and last arrows are effective ports, each obtained from two physical wall flips. The middle arrow is the original conversion. Thus the process has four physical wall flips and one conversion, contributing at $\lambda^2g$. The independent auditor also bounded the full two-junction coefficient away from zero in the original mass and hopping regime. The [sign calculation and independent finite checks](audit/README.md) give the full coefficient on the stated finite examples.

**Two-site wall obstruction.** The quiet word $WW$ can mediate a signed pair source through $qW\leftrightarrow Wq$, where $q=B$ or $X_B$ shares an existing walkable bulk species. With outer rules $0W\leftrightarrow X_A q$, $X_BW\leftrightarrow0q$ (minus), $W0\leftrightarrow qA$, and $WB\leftrightarrow q0$, two wall ports and two forced walks also give

~~~
0 0 W W  →  0 XA q W  →  XA 0 q W  →  XA q 0 W  →  0 W 0 W .
~~~

There is no conversion or internal bridge in this process. An energy penalty can detune the split configuration. The literal fixed-dimer span already leaks.

**Mobile companion.** Keep both wall levels and both active species. Use a mobile seventh symbol $Z$ as a separate companion, one per interval. It passes only binary data, so a head emitted to its right stays on its right and a head to its left stays on its left. A bound left-emitted pair $Zs$ shields a conversion reading the datum immediately to the left of $s$. This retains both species during transit. There is an exact invariant ordering. A ten-step conversion bypass has 246 shortest paths of the same sign on its six-site support. Band growth for this companion model remains open. [Proof and enumerated paths](shared_rail/README.md)
