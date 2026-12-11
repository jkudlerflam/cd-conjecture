# Non-codeword encodings of the legal sector: what they can and cannot buy

Claude Opus 5.5 (agent `encodings`) for Sal Pace, 2026-12-11. Part of [qubit_range_shrink_20261211](../README.md).
Not reviewed by a human; an adversarial agent will attack it.

**Bottom line.** No exact compiler with range below 13 (d=7) or 14 (d=8) was found here (see ../gapper/ for a
range-9/10 gapped construction, under adversarial review). Instead there are two
lower bounds. They hold for every **block encoding**: the legal sector of one alignment is $C^{\otimes N}$ for an
arbitrary, possibly entangled, $d$-dimensional subspace $C\subset(\mathbb C^2)^{\otimes\ell}$. This class contains all
stabilizer-like and superposition codes, and also the existing gated compilers.

* **Theorem A [proved]** (quantum Lyndon bound). Suppose the $\ell$ alignment sectors are mutually orthogonal on all
  rings $L=\ell N$ with $N\ge N_0$. Then $d\le\mathrm{Lyn}(\ell)$, the number of binary Lyndon words of length $\ell$
  (2, 3, 6, 9, 18, 30 for $\ell=3,\dots,8$). So $d=7,8$ need $\ell\ge6$, exactly as for classical
  comma-free words. Entangling the block does not shorten the word. The existing designs already have the minimal
  $\ell$ for every $d=3,\dots,8$.
* **Theorem B [proved]** (quantum matching-form bound). Suppose every term of $H$ (range $r$) commutes with the
  legal projector of a fixed alignment ("termwise invariance"). This holds for gated and commuting-projector compilers.
  Suppose also that $H$ restricted to that sector equals $\alpha\sum_k h_{k,k+1}+\beta$ under the block isometry.
  Then for Lebesgue-almost every bond $h$ ($d\ge3$),
  $r\ \ge\ 2\ell-c_{\rm pre}-c_{\rm suf}\ \ge\ \ell+\lceil\log_2d\rceil$, where $c_{\rm pre}$ and $c_{\rm suf}$ are
  the longest correctable (Knill–Laflamme, erasure) prefix and suffix of the block code. An entangled code cannot
  beat classical contiguous data bits here.
* **Corollary [proved for the class, for Lebesgue-almost every $h$]:** $r\ge\ell_{\min}(d)+\lceil\log_2 d\rceil$ = 6, 7, 8, 8, **9, 9** for
  $d=3,\dots,8$, against the generic Theorem 2 bound 4, 5, 5, 6, 6, 7 and the achieved 9, 11, 12, 12, 13, 14. For
  this class (H1–H4) and almost every $h$, the open window at $d=7,8$ shrinks from [6,13] and [7,14] to [9,13] and
  [9,14]. It inherits Theorem B's quantifier, so it cannot be quoted for a specific bond (e.g. the d=8 wall bond)
  without a separate check. For classical codewords and generic $h$, ../lowerbound/ Thm A gives [10,14] at $d=8$. The
  remaining gap is the alignment/gate overhead. Asymptotically, $r\gtrsim2\log_2d+\log_2\log_2d$.
* Routes 2 to 4 (mobile words, commuting-projector code spaces, parameter count): see below. Every escape from the
  theorems that I identified gives up one stated hypothesis. None yields a construction.

## Setting and hypotheses (H1–H4)

Qubit ring of $L=\ell N$ sites, one-site-invariant $H=\sum_iT^iQT^{-i}$ with $Q$ supported on $r$ consecutive qubits.

* **H1 (block encoding).** $V_0=C^{\otimes N}$ with blocks $[k\ell,(k+1)\ell)$, $C$ any $d$-dimensional subspace, and
  $V_i=T^iV_0$.
* **H2 (orthogonal alignments).** $V_i\perp V_0$ for $0<i<\ell$, for all $N\ge N_0$. All existing compilers satisfy
  this; their legal space is an orthogonal sum of $\ell$ translates.
* **H3 (local identification).** $H|_{V_0}=\alpha\sum_k h_{k,k+1}+\beta$ through the isometry
  $C^{\otimes N}\cong(\mathbb C^d)^{\otimes N}$, after a fixed basis choice in $C$. A purely spectral equivalence is
  covered by Theorem 2 of [../../qubit_range3_20261210/compiler/PROOF.md](../../qubit_range3_20261210/compiler/PROOF.md), not here.
* **H4 (termwise invariance).** $H=\sum_jT_j$ with each $T_j$ supported on at most $r$ consecutive qubits and
  $[T_j,P_{V_0}]=0$. In a gated compiler $T_j$ is a gate projector or a data term $\Gamma h\Gamma$. Both commute with
  the legal projector by CONS. Because $Q$ is only defined modulo telescoping terms, H4 means that *some* local
  decomposition is invariant.

Theorem A uses H1 and H2 only. Theorem B uses H1, H3 and H4.

## Theorem A (quantum Lyndon bound)

**Claim.** Under H1 and H2, $d\le\mathrm{Lyn}(\ell)=\frac1\ell\sum_{e\mid\ell}\mu(e)2^{\ell/e}$.

**Proof.** Fix $0<i<\ell$. For $c,c'\in C$ define the $2^i\times2^i$ matrix
$K^{cc'}_{\alpha\beta}=\sum_{y\in\{0,1\}^{\ell-i}}\overline{c(\alpha y)}\,c'(y\beta)$. A direct contraction on the ring gives
$\langle c_1\cdots c_N|T^i|c'_1\cdots c'_N\rangle=\mathrm{Tr}(K^{c_1c'_1}\cdots K^{c_Nc'_N})$. The scripts check this
identity against literal ring overlaps to $10^{-16}$. By H2 and multilinearity, every product of $N\ge N_0$ elements of
$S=\mathrm{span}\{K^{cc'}\}$ has trace zero. For $x\in S$ this gives $\mathrm{Tr}(x^k)=0$ for all $k\ge N_0$, so all
eigenvalues of $x$ vanish (Newton/Vandermonde). Then $x$ is nilpotent and $\mathrm{Tr}\,x=0$. Now
$\mathrm{Tr}K^{cc'}=\langle c|R^i|c'\rangle$, with $R$ the cyclic shift of the $\ell$-qubit ring. Hence
$C\perp R^iC$ for all $0<i<\ell$, so $W=\bigoplus_{i<\ell}R^iC$ is an orthogonal direct sum. $R$ permutes the
summands cyclically, with $R^\ell=1$. For each momentum $k$ the projector
$\Pi_k=\ell^{-1}\sum_j\omega^{-kj}R^j$ is injective on $C$, because its components lie in orthogonal summands. So the
momentum-$k$ eigenspace of $R$ on $(\mathbb C^2)^{\otimes\ell}$ has dimension $\ge d$. For $k$ coprime to $\ell$ that
dimension is $\mathrm{Lyn}(\ell)$, checked in the script for $\ell\le8$. $\square$

Remarks. (i) Only orthogonality enters. No gap, locality or invariance is used. The bound therefore also holds for
"dressed" codes $U(C^{\otimes N})$ with $U$ any unitary commuting with $T$, such as a translation-invariant
finite-depth circuit. (ii) Equivalently, H2 for all large $N$ holds iff the completely positive transfer maps
$E_i=\sum_{cc'}K^{cc'}\otimes\overline{K^{cc'}}$ are nilpotent. The script uses this as a cheap test: every design in
`designs.json` has spectral radius exactly 0.

## Theorem B (quantum matching-form bound)

**Claim.** Assume H1, H3, H4 and $d\ge3$. For Lebesgue-almost every Hermitian $h$, $r\ge s_0+t_0$, where
$s_0=\ell-c_{\rm pre}$ and $t_0=\ell-c_{\rm suf}$. Moreover $s_0+t_0\ge\ell+\lceil\log_2d\rceil$.

**Proof.** Take adjacent blocks $A,B$ and let $P$ be the projector onto $V_0$.
(a) *Commutant lemma.* Let $T$ be a term whose window meets $A$ in its last $s$ qubits and $B$ in its first $t$ qubits
($s+t\le r$). For any $F$ on the first $\ell-s$ qubits of $A$, H4 and disjoint supports give
$PFP\cdot PTP=PFTP=PTFP=PTP\cdot PFP$. With $PFP=(P_AFP_A)\otimes P_{\rm rest}$, the logical action $X=PTP$ lies in
$\mathcal N_A(s)\otimes\mathcal M$, where $\mathcal N_A(s)$ is the commutant of the compressions
$\{P_AFP_A\}$ from that prefix. The same argument on $B$ gives
$X\in\mathcal N_A(s)\otimes\mathcal N_B(t)\otimes\mathcal M_{\rm rest}$. Each $\mathcal N$ is a unital $*$-subalgebra
of $M_d$ and increases with $s$ (or $t$). By Knill–Laflamme, $\mathcal N_A(s)=M_d$ iff the prefix of length
$\ell-s$ is correctable. So $s_0$ is the least $s$ with $\mathcal N_A(s)=M_d$.
(b) *Staircase.* Suppose $r<s_0+t_0$. Every window meeting both $A$ and $B$ has $s\le s_0-1$, or else $t\le r-s_0\le t_0-1$.
Together with windows that miss $A$ or $B$, all logical actions lie in
$Z=\mathcal N\otimes M_d+M_d\otimes\mathcal N'$ (tensored with $\mathcal M_{\rm rest}$), with
$\mathcal N=\mathcal N_A(s_0-1)$ and $\mathcal N'=\mathcal N_B(t_0-1)$ both proper. Apply
$\phi\otimes\psi\otimes\mathrm{tr}_{\rm rest}$ with $\phi\perp\mathcal N$ and $\psi\perp\mathcal N'$, both of which
kill $1$. Every bond except $h_{AB}$ is annihilated, and H3 forces $h\in Z$.
(c) *Genericity.* Let $\mathcal N$ be a proper unital $*$-subalgebra of complex codimension $k$. It has
$k\ge2(d-1)$, and its unitary orbit has real dimension $\le k$, since the stabilizer contains the unitary group of
$\mathcal N$. So the set of Hermitian $h$ lying in some such $Z$ is a finite union of images of real dimension
$\le d^4-kk'+k+k'<d^4$, because $(k-1)(k'-1)>1$ for $d\ge3$. It is a null set.
(d) *Information bound.* A correctable prefix $X$ and a correctable suffix $Y$ cannot overlap. If they did, $Y$ would
contain the complement of $X$, which carries all the information. With $M$ the middle and $R$ a maximally entangled
reference: $2\log d=I(R{:}MY)=I(R{:}Y)+I(R{:}M|Y)\le0+2|M|$, so $|M|\ge\lceil\log_2d\rceil$ and
$s_0+t_0=\ell+|M|$. $\square$

The bound is attained for the data part by any code whose information sits in $\lceil\log_2d\rceil$ contiguous
qubits. That code may be entangled inside them, which changes nothing. The checks below find that $r_{\rm direct}$
equals $2\ell-c_{\rm pre}-c_{\rm suf}$ in every case.

**The loophole without H4.** If one asks only that the compressions $PT_jP$ sum to the parent, the logical action of a
window lies in the compression image. That image can be all of $M_d$ on very few qubits ("noisy" injective codes).
Example in `qmatch_check.py`: $d=2$, $\ell=2$, $|0_L\rangle=|00\rangle$,
$|1_L\rangle=(|01\rangle+|10\rangle+|11\rangle)/\sqrt3$. Compressions from one qubit of each block already span
$M_2\otimes M_2$ ($r=2$), while invariant terms need $r=4$. Exploiting this needs leakage that cancels between
overlapping terms while $H$ as a whole stays invariant. I found no mechanism that does so and also keeps a uniform gap
(**open**). Without H4 the only data-side bound is $4^{s}\ge d^2$ per side, i.e. $r\ge2\lceil\log_2d\rceil$, weaker than
Theorem 2 of PROOF.md.

## Route-by-route account

1. **Superposition / entangled block codes.** Covered by Theorems A and B: no gain in word length or in data
   overlap. An improvement would have to come from a cheaper *gate*, the mechanism that keeps illegal and misaligned
   configurations above the gap. That is where 13/14 exceeds 9. I have no lower bound on the gate overhead
   (**open**). A quantum gate is still a commuting projector, and Theorem B already applies to it.
2. **Mobile / domain-wall encodings (not one-site-frozen).** For classical variable-length words of length
   $\lambda(a)$, a ring of $L$ qubits holds only parent configurations with $\sum_k\lambda(a_k)=L$. **[proved,
   elementary]** For generic $h$ (no conserved additive charge) a nonconstant $\lambda$ cannot reproduce the full
   $N$-site ring spectrum, which is the brief's notion of exactness. A constant $\lambda$ is a block code.
   *Family-specific:* for the d=8 wall bond
   ([../../d8_wall_band_20261204/DERIVATION.md](../../d8_wall_band_20261204/DERIVATION.md)) the admissible length
   functions are exactly constant + additive charge + wall number, a 3-dimensional space (solved by hand from the 8
   transition types). So a mobile encoding there could at best be a *charge-sector* compiler. **[heuristic]** It would
   not reduce range, because a gate must still read two variable-length words plus delimiters, and the longest pair
   dominates.
3. **Commuting-projector code spaces.** If the legal space is the ground space of commuting local projectors and the
   data terms commute with them, this is H4. When the ground space is a block code, A and B apply. If it is dressed by a
   translation-invariant circuit $U$ of spread $w$, A still applies, and B gives $r\ge\ell+\lceil\log_2d\rceil-2w$
   (conjugate back with $U^\dagger$). No dressed construction that shortens a gated compiler is known (**open**).
4. **Parameter count / reachable d.** For block encodings with H2 to H4, the largest $d$ allowed at range $r$ is 3, 4, 6, 8,
   9, 16, 18, 30, 32 for $r=6,\dots,14$ (from $\ell_{\min}(d)+\lceil\log_2d\rceil\le r$). The generic Theorem 2 allows
   more at small $r$. No known exact construction is within 4 of either bound at $d\ge4$. I found no construction that
   approaches the parameter-count bound 6/7.

[checked] by adversary, see ../adversary/ATTACK.md: Theorem A survives (transfer identity vs literal rings, momentum
dimensions = Lyn(l) for l=3..8); Theorem B survives for almost every $h$; route 2 survives only for basis-string
encodings without spacers or vacancies and generic $h$.

## Checks

* `lyndon_bound.py` → `lyndon_bound.json` (a few minutes with `OMP_NUM_THREADS=1`; the restart count in the
  script is now 20 at $\ell=4$, which takes about 5 min). It checks the transfer identity against literal
  rings ($\ell=3,4$, $N\le4$; error $10^{-16}$) and the momentum-sector dimensions for $\ell\le8$; all seven
  existing designs have nilpotent transfer maps. It then minimises $\sum_i\mathrm{Tr}(E_i^n)^{1/n}$ over random codes
  (L-BFGS, restarts): $\ell=3$: $d=2$ reaches $10^{-4}$, while $d=3$ (> Lyn) stays at 0.32 (spectral radius 0.165).
  $\ell=4$ (20 restarts): $d=3$ reaches 0.005 and is still decreasing; the classical thermometer code is an exact
  zero. $d=4$ (> Lyn) stalls at 0.059, with spectral radius 0.069. At $\ell=5$ the optimiser fails even at
  $d=6$, where a classical exact zero exists (it stalls at 0.14, 3 restarts, 13 min), so I aborted the $d=7$ run. These
  optimisations illustrate the theorem at $\ell\le4$ only; they do not quantify a gap. The 20-restart and partial
  $\ell=5$ output is in `lyndon_bound_20restarts_l5partial.log`. `lyndon_bound.json` is a shorter run with 4
  restarts at $\ell=4$ ($d=3$: 0.020, $d=4$: 0.111).
  These are sanity checks at small $d$ (3, 4); the theorem itself is proved.
* `qmatch_check.py` → `qmatch_check.json` computes, independently of the proof, the space of **all** operators on each
  window commuting with $P_A\otimes P_B$, their logical actions, and the least $r$ at which these span
  $M_d\otimes M_d$ modulo one-site terms. Codes: random entangled, partially entangled with correctable
  prefix/suffix, classical, and the noisy example; $d=2,3,4$, $\ell=2,3,4$. In all 14 termwise-invariant cases
  $r_{\rm direct}=2\ell-c_{\rm pre}-c_{\rm suf}$ exactly, so Theorem B is tight for the data part. The commutant
  lemma held for every window (`lemma_ok`). Examples: random entangled $\ell=3$ codes need $r=6=2\ell$; codes with
  one correctable end qubit need 5; the d=3 thermometer code (the existing range-9 design) needs $r_{\rm direct}=6$,
  so its gate costs 3 extra qubits. Without invariance (compressions only), the noisy $d=2$ code needs $r=2$ and a
  random $d=3,\ell=3$ code needs $r=4$ instead of 6: this is the H4 loophole. Runtime about 10 min, 1 core
  (`OMP_NUM_THREADS=1`; multithreaded BLAS is much slower on this shared machine).

## Status of the brief's deliverable

* Concrete exact compiler with range < 13/14: **not found** here (see ../gapper/ for a range-9/10 gapped
  construction, under adversarial review).
* Account of the routes: given above. Proved: block encodings (entangled included) cannot shorten the word
  (Theorem A) or the data overlap (Theorem B). Proved: mobile classical words cannot be exact for generic bonds.
  Open: gate-overhead lower bound; non-termwise-invariant leakage cancellation; dressed encodings.
