# The original nine-state bond selects its boundaries at nonzero coupling

**[Proved here, independently AI-checked.]** For the original, unbiased frozen Hamiltonian at each of its seven certified members, the bottom of the **full** spectrum on $L\in b\mathbb N$ lies in the $b=n+1$ translated live-cell patterns. At fixed microscopic couplings, every other boundary pattern costs a positive energy uniformly in $L$. On sufficiently long incompatible rings, the ground multiplicity instead grows at least linearly in $L$. These statements locate the physical order without any assumption about the spectrum inside one pattern.

The original write-up made finite-port selection an assumption. We apply the open-run energy comparison from the biased model after checking the *unbiased* clock, its field, both ends of the charged rails, and every complementary sector of the literal bond. In the mobile problem the physical boundaries fluctuate and the material bond acts only at occupied contacts. [Original Hamiltonian, §§2–3 and final assumptions](../collaborator_notes/unbounded_c/notes_unbounded_c.tex#L53) · [Literal nine-state matrix](../markerless_d9_d10/bond9.py) · [Open-run comparison](../markerless_uniform_matching_20261118/DEFECTS.md)

### Isolated energies

Use unit neutral and charged walk magnitudes, unit left rail switch, $|t_d|\le1$, $D,K,f\ge0$, and $\Delta-2\ge |g|+f/2$ in the conventions of the literal matrix. Set $b=n+1\ge2$ and $B=\sqrt2\,|\lambda|$, the operator norm of the two-output port. With $\ell$ measured in physical sites, put

$$
a_\ell=2[1-\cos(\pi/(\ell+1))],\quad
\delta_\ell=(\ell+1)a_\ell-\ell a_{\ell+1},\quad
\nu=2-\tfrac12(\delta_{b-1}+\delta_b),\quad
\gamma=\tfrac12(a_{b-1}-2a_b+a_{b+1}).
$$

The physical projector $B_j^{\rm bdry}=1_{\{x_j\notin L\}}1_{\{x_{j+1}\notin R\}}$ and each forbidden $LR$ projector commute with every move. In particular the head hop $L_a H\leftrightarrow H R_a$ preserves the two exterior boundary flags. Between successive boundaries there is either one head in $L^*H R^*$, or a headless $L^+R^+$ interval. In a boundary sector the rail switches at the two ends act on the adjacent cell as the identity there. Full on-site energies, including their two bond halves, belong to their own cell. Only a port couples two cells.

With its ports cut, the lowest energy in a live cell of length $\ell$ is $E_\ell=\nu-2+a_\ell$. The neutral head walks the path on $\ell$ vertices and empty data attain its bottom. In the charged block, a basis row has walk and rail-switch weights totaling at most two. At $\ell=1$ the two endpoint links join the same two rail states and their combined magnitude is at most $1+|t_d|\le2$. Conversion adds at most $|g|$ in each row. The field on the single charged head is bounded below by $-f/2$ and its data contribution is nonnegative. The charged bottom is therefore at least $\nu+\Delta-2-|g|-f/2\ge\nu$. A headless cell costs nonnegative energy.

Write $e_b=E_b/b=(a_{b+1}-a_{b-1})/2<0$. For live $\ell$, the excess $E_\ell-\ell e_b=a_\ell-a_b-(\ell-b)e_b$ vanishes at $b$ and equals $\gamma$ at both neighbours. Strict convexity of $a(x)$ for $x\ge1$ makes it at least $\gamma$ at every wrong length. A headless cell also has excess at least $\gamma$, since $-e_b-\gamma=a_b-a_{b+1}>0$. An entire ring with no boundaries has all letters $L$ or all $R$, with nonnegative energy.

### Comparing the interacting ground energies

Let $A_j$ be the exact ground energy of $j$ good cells with open ports. Joining two such runs adds one bond of norm $B$, giving $|A_{j+k}-A_j-A_k|\le B$. Consequently $u=\lim_j A_j/j$ exists and $|A_j-ju|\le B$. Closing the last port gives $|S_M-Mu|\le2B$ for the periodic good sector. A single good cell on a ring has no self-port, and two cells retain both oriented seams. The product of empty-data neutral cell vacua has zero port expectation, so $e=u/b\le e_b$ and $S_M\le Mb e_b<0$.

For a sector with $w\ge1$ wrong cells, cut at most $2w$ incident ports. At most $w$ open good runs remain. Bounding their energies with $u$ and applying the isolated excess to each wrong cell gives

$$
E_{\rm sector}\ \ge\ eL+w(\gamma-3B),\qquad
E_{\rm sector}-S_M\ \ge\ w(\gamma-5B)\quad(L=Mb).
$$

Thus $5B<\gamma$ selects precisely the $b$ possible marker origins, minimizing over payload charge and head number. Degeneracies inside these origins are a separate question.

For $L=Mb+s$, $0<s<b$, insert $s$ sites into a compatible ring. The difference between the two Hamiltonians, after extending the shorter by the identity, has norm at most $(s+2)\|h_9\|$. Since $|e|\le\|h_9\|$, this gives $E_0(L)\le eL+C_b$, where $C_b=2B+2b\|h_9\|$. For large $L$ it excludes boundary-free sectors. Every remaining ground pattern has $1\le w\le C_b/(\gamma-3B)$. If its joint boundary and $LR$ mask has orbit length $q$, it repeats $L/q$ times, with at least one wrong cell per repetition. Its $q$ translates are orthogonal ground sectors, so $q\ge L(\gamma-3B)/C_b$. This rules out a fixed finite vacuum multiplicity in the *full spectrum on all rings*. A chosen periodic bulk phase can still have a conformal payload. [Bounded-defect argument for the earlier 23-state chain](../decisive_attack_20261028/frozen/ALL_RING_OBSTRUCTION.md)

### Published parameters and checks

At $n=9,10,11,12,14,16,20$ the original schedule has $\Delta=4-2\cos(\pi/(b+1))$, $D=1000$, $|g|\le2^{-163}$, $|\lambda|\le2^{-359}$, $0<f\le\lambda^2$, and $|t_d|\le1$. All use the selector midpoint above. On $10\le b\le21$, $\Delta-2=a_b\ge4/(b+1)^2$. Integrating $a''$ against the triangular second-difference kernel gives $\gamma\ge\pi^2\cos(\pi/b)/(b+2)^4>2\times10^{-5}$. Both sufficient inequalities follow with room to spare. At $n=9$, $\nu=1.77029285\ldots$, $\gamma=0.00200360\ldots$, and $5B\simeq6.02\times10^{-108}$. No band or infrared inference is used in these estimates. [Band schedule and physical field](../markerless_d9_d10/README.md#L149) · [Midpoint prescription](../markerless_d9_d10/selector.py) · [Budget at nine bits](../markerless_d9_d10/certificate/finite_budget_n9.json)

Two GPT-6.2 Astra Max reviewers independently checked the charged row bound, the live and dead cells, the finite-size seams and all seven parameter budgets. The command below reads the published inputs and checks three small full-ring spectra with the literal 81-by-81 bond at diagnostic, nonzero couplings. With NumPy it takes about a second on one CPU. The inequalities above establish the thermodynamic result.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 contrib/unbounded_c_translation_review_20261207/check_frozen.py
~~~
