# Independent audit of the physical wall comparison

December 7, 2026. This audit uses the eight physical levels and transitions in the [literal bond](../d8_wall_band_20261204/bond.py), the positive unit express termination, $a=4$, $0<w\le 1$, $D\ge1$, and unconstrained ground energies in each wall-position sector. The original scalar prescription assumes $w\le1/2$. The [sharpened scalar prescription](../small_d_campaign_20261207/SCALAR_COST.md) covers $w\le1$. Write $\tau=\lambda^2g^2$. The on-site energy of $1$ is $\tau u$ with $u=-e$ in the real selector. The optional [imaginary data exchange](../d8_wall_band_20261204/chirality/README.md) is $\tau i\chi(|10\rangle\langle01|-|01\rangle\langle10|)$. Put $d_-=(-u)_++|\chi|$. Write $s$ for the number of walls and $A$ for the number of wall-wall bonds. All ring bonds have distinct endpoints and the comparisons below use $L\ge3$.

## A physical lower bound for few walls

**[Proved.]** For $|g|\le1/2$, choose $c=1/2$. For $0<\lambda\le c/8$ and every $U>0$, the exact sector bottom obeys

$$
 E_W\ \ge\ 2\lambda A+(\nu-8/c)\lambda^2s-d_-\tau L.       \tag{1}
$$

For $s=0$ and $\chi=0$ the exact energy is $-(-u)_+\tau L$. For $s=0$ and general $\chi$, (1) gives $E_W\ge-d_-\tau L$. The proof also covers one wall with both flanks in the same long interval, two walls acting on the same pair of intervals, and a bulk site shared by two walls.

Let $N_h$ count the four head letters on bulk sites. Conditional on the wall letters, absolute row sums of swaps, left switches and conversions give a lower bound $(a-3-|g|)N_h\ge cN_h$ for the head Hamiltonian. The unit termination is positive. The on-site field has lower bound $-(-u)_+\tau L$ and the exchange has norm at most $|\chi|\tau$ per bond. For $\chi=0$ a head-free word realizes the lower bound when no walls are present.

At wall $j$ use the emission map $C_j=L_j+R_j$ of the physical bond, omitting operators on missing flanks. With $Q_j$ the excited-wall projector, define

$$
 Z_j=\sqrt U\,Q_j+\sqrt\lambda\,|Q\rangle_j\langle P|C_j.
$$

The wall energy $UQ_j$ and its four emission or absorption terms equal $Z_j^\dagger Z_j-\lambda P_j C_j^\dagger C_j$. This identity holds in the full microscopic Hilbert space even when different $C_j$ share a site. If $f_j$ flanks are present, the sum of same-side terms in $C_j^\dagger C_j$ is at most $f_j I$. For both flanks present let $D_j$ project on at least one head among those two sites. The cross term $X_j=L_j^\dagger R_j+R_j^\dagger L_j$ has norm at most 2, zero local no-head block, and $\|D_j X_j(1-D_j)\|=\sqrt2$. Its only image of a no-head input comes from $00$, with two orthogonal output words. For any $\beta>0$, completing a scalar square gives

$$
 \lambda P_j X_j \le (2\lambda+\beta)D_j + (2\lambda^2/\beta) I.
$$

An absent flank makes $X_j=0$. The inequality $\sum_j D_j\le 2N_h$ accounts for a head next to two walls. Set $\beta=c/4$ and use $2(2\lambda+\beta)\le c$. The $2\lambda$ per wall leaves $\lambda\sum_j(2-f_j)=2\lambda A$. Adding the chemical potential gives (1).

## A target trial uniform in ring size

**[Proved.]** Write $b=M+1$, $F=F(M,M)$, and $\nu=2F-b\kappa$ with $\kappa>0$ from the chosen scalar prescription. Assume $M\ge2$, $t>0$, $g=t$, $\lambda=t^5$, $U=t^{-30}$, with $M,w,D,u,\chi$ fixed. Choose an integer $K\ge\max(3,16F/(b\kappa))$. For sufficiently small $t$, independent of $L$, every compatible target ring with $L/b\ge2K$ satisfies

$$
 E_{\rm target}\le-\tfrac12\kappa\lambda^2 L.                    \tag{2}
$$

Cut the ring between the first and second bulk sites of selected target cells. Choose open patches containing $q$ walls each with $K\le q\le2K-1$. Such a partition has at least two patches by taking blocks of $K$ and adding the integer remainder to the last. Each patch retains both bulk flanks of all its walls, all its on-site energies, and every physical term on its internal bonds. Each of its $q-2$ interior wall junctions has two full length-$M$ flanking intervals.

For fixed $q$ the all-$P$ Schur complement has wall term $-\lambda\sum_j C_j^\dagger C_j+o_q(\lambda^2)$ on this finite patch. Indeed the excited-wall denominator is $UN_Q+O_q(1+\sqrt{\lambda U})$ and the bound on its correction between wall ports is $O_q(\lambda/U+\lambda^{3/2}/\sqrt U)$. One can use the complement at spectral parameter zero as a trial: append minus the inverse excited block times the port applied to the low vector. The squared norm correction is $O_q(\lambda/U)$.

On the all-$P$ all-zero word $v$, the expectation of $W=2q-\sum_j C_j^\dagger C_j$ vanishes. Its image $S=Wv$ is a sum of two-head sources, one per junction. Test the all-$P$ block with $v-\lambda H_2^{-1}S$, where $H_2$ is the positive head Hamiltonian on the two-head states at $g=0$. Its contribution at order $\lambda^2$ is $q\nu-\langle S,H_2^{-1}S\rangle$. The field, imaginary exchange and $g$ variation of the head energy contribute $o_q(\lambda^2)$ to this trial. Each open-patch junction feeds a different pair of bulk pieces, and these subspaces are orthogonal and invariant under $H_2$. Each of the $q-2$ interior returns gives $2F$ by the scalar trees. The two remaining inverse quadratic forms are nonnegative. It follows that

$$
 \limsup_{t\downarrow0}\lambda^{-2} E_{\rm patch}(q)
 \le q\nu-2(q-2)F=-qb\kappa+4F.
$$

The finitely many patch sizes admit a common $t$ threshold so that each patch has energy at most $-qb\kappa\lambda^2/2$. Choose a ground state of definite total additive charge for each patch. Every off-diagonal term on a cut bulk-bulk bond changes the charge on each side. Thus its expectation in the patch product vanishes. The two endpoints of every cut belong to distinct patches. Summing the patch energies proves (2).

With $\gamma=(8/c-\nu)_+$, $d_- g^2\le\kappa/4$, and $L\ge\max(2Kb,16\gamma/\kappa)$, (1) and (2) imply the exact lower excess

$$
 E_W-E_{\rm target}\ \ge\ 2\lambda A+\tfrac18\kappa\lambda^2 L
 \qquad (s\le2).
$$

All thresholds precede the thermodynamic limit. This sparse-sector argument is independent of the interpolation between sectors with many walls.

## Checks of the many-wall argument

- **Scalar margin.** For $F(m,l)=0$ with an empty leg, the deficit is $F_\infty\ge1/(D+2a)$ by convexity of the inverse on the infinite source spectral measure. This exceeds the short-leg lower bound $b_{M-1}$ in the original prescription. Subtracting the loss of at most $2B_M$ from a preceding correct cell leaves a long cell of excess length $k\ge1$ at least $(5k-4)B_M\ge kB_M$. A short or empty cell retains at least $2b_{M-1}-(5M+4)B_M>B_M$. Restoring the field and imaginary exchanges on a wrong cell lowers its energy by at most $d_-\tau m$, and $m\le (M+1)\max(1,m-M)$ on every wrong cell.
- **Local projection.** If a cell Hamiltonian $h$ has kernel projector $p$, $h\ge\Delta(1-p)$, and all other terms touching that cell have total norm $v<\Delta$, let $H_{\rm ext}$ contain the unaffected exterior. A vacuum product gives $E\le E_{\rm ext}+v$. Projecting the ground-state equation for $H_{\rm ext}+h+V$ gives $\|(1-p)\psi\|\le v/(\Delta-v)$. This only uses the single-cell gap to a head or excited wall. The field on arbitrarily long wrong cells is removed before invoking this bound and paid for by their scalar margin. The higher-order terms from the finite-depth wall rotation have original support within a bounded distance of an actual wall, so only boundedly many meet a long cell.
- **Seam identity.** The junction pair operator $V_j$ changes head parity in each incident interval. On the joint no-head, all-$P$ block $P$, let $S=V_j P$ and $G=R S-S^\dagger R$, with $R=(h_i+h_{i+1})^{-1}$ on the one-head-per-cell output. Then $[H_0,G]=S+S^\dagger$ and $P[V_j,G]P=2 S^\dagger R S$. With a coefficient $z\lambda$ at this junction the leading derivative of the energy with respect to $z$ is $-4z\lambda^2 F(m,l)$. A distinct active edge on any cycle of at least three cells has a cell in its symmetric difference with $j$. This makes the corresponding commutator's joint no-head block zero by parity, including the three-cell case. A one-site interval uses one physical endpoint bit in both neighboring pins. The local repair of that bit counts every incident pin. The ground-state expectation of the commutator with the full Hamiltonian vanishes even at a degenerate eigenvalue. The one-parameter eigenvalue bound applies to all ground vectors, which suffices to integrate the piecewise differentiable finite-ring bottom.
- **Preserving common runs.** The lengths of *all* wrong cells together give an integer $f=\sum_{\rm wrong}(m+1)/b$ of filler target cells. The good runs can be placed consecutively and separated by cuts in the comparison ring, also when $f$ is smaller than the number of gaps in the original pattern. The estimate requires deleting or retaining small transformed terms by their full finite-depth gate footprints, and treating freshly bare singletons in the same convention on both sides. Retaining the exact open-run bottom energies cancels all interior payload contributions.

**[Checked.]** I rederived the constants (1)–(8) in the [single-seam proof](SEAMS.md). A two-site physical term meets at most $2+4+6$ disjoint gates through the three layers. At most $40\cdot5$ original terms contribute to the error touching one cell, including a long interval with two distant ends. The order-$\lambda$ interwall exchange conserves the number of $Q$ walls and annihilates all-$P$ states on both sides. In the pin reset, the two incident seam norms sum to at most four, giving $2\sqrt 2\cdot4<12$ times $\lambda\sigma$. The two-state bound for the $Q_X$ terms gives $2\cdot2\cdot32=128$ times $\lambda\sigma^2$. A seam commutator uses at most four cells, so its projection error is bounded by $2\sqrt4\cdot2\|G\|\sigma\|O\|\le16\sigma\|O\|$. Integrating its scalar derivative gives $-2\lambda^2F$ per added seam. Eight-cell collars cover the finite footprints of all terms whose retention might otherwise depend on the neighboring run. This gives the stated $\eta=o(\lambda^2)$ per cut. The [length-weighted comparison](GLUING.md) and (1) above then give the fixed-coupling wall-sector bounds of the main theorem.

I also checked the [alternative local-repair proof](MICRO.md). Each emission generator now carries the edge between its prospective cells even with a missing flank, and the two orientations of a cross-wall commutator are grouped. These conventions keep operators on a retained run independent of exterior wall spacings. The successive overlap bounds give $128$, $5120$ and $w_2=12s_1v$. The analytic tail bound follows by summing $(2r)^k(k+1)!$ against the ordered exponential coefficients on the stated radius. Local replacement preserves the entire exterior marginal, including entanglement between exterior cells, and the high-block terms annihilate the corresponding vacuum on both sides. I obtain the same $13\eta$ error in its final comparison.

## Reproduction and provenance

The worker launched as the independent auditor, model GPT-6.2 Astra, effort Max. The coordinator received the independent square argument and patch trial, and the boundary and microscopic workers received challenges about the one-site interval, field support, pin restrictions and the support of the local repair. The patch trial above uses two or more distinct patches to enforce the charge selection rule on each omitted bond.

The [standalone check](audit_check.py) uses the literal repeated bond and NumPy. From the repository root run

~~~sh
python3 contrib/d8_uniform_walls_20261207/audit_check.py
~~~

The [recorded output](audit_checks.json) contains the two-flank source Gram matrix, 8,184 wall patterns for the missing-flank identity, and the charge transfers on a cut bulk bond. An integer $144\times144$ calculation for two walls sharing both bulk sites checks the signed second coefficient of the symmetric rotation directly against $[C,C^\dagger]$. The interwall exchange has 48 nonzero word entries, conserves $Q$ count and annihilates all-$P$ states on both sides. Six complete four-site microscopic wall sectors were also diagonalized in every additive-charge block at each of two parameter settings. The finite tests used $\lambda=1/32$, $U=32$, $g=1/4$, $D=1$, $\nu=0$, $w=1/2$, with $(u,\chi)=(-1/4,0)$ and $(1/4,1/4)$, to check the $U$-independent bound (1). The real wall-free bottom was $-1/16384$ and the chiral wall-free bottom was $-1/65536$. The two-adjacent-wall bottom was $0.070211743036$ at both settings against the lower bound $0.03118896484375$. The local run took under one second using Python 3.12 and NumPy 2.3.5. No IAS job was submitted.
