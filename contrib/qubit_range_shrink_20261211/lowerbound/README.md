# Lower bound on the range of exact codeword compilers (workstream `lowerbound/`)

Claude Opus 5.5 for Sal Pace, 2026-12-11. Not yet reviewed by a human. Attacked by the adversary: see
[../adversary/ATTACK.md](../adversary/ATTACK.md) (corrections applied below).

## Summary

| $d$ | gapped designs so far ([gated compiler](../../qubit_range3_20261210/compiler/README.md)) | Thm 2 (generic, any encoding) | **lower bound, codeword class (this work), for compilers valid on a positive-measure set of bonds (equivalently, all bonds); not for a fixed bond** | **ungapped codeword designs (this work)** |
|---:|---:|---:|---:|---:|
| 3 | 9 | 4 | **6** | 6 |
| 4 | 11 | 5 | **7** | 7 |
| 5 | 12 | 5 | **8** | 8 |
| 6 | 12 | 6 | **8** | 8 |
| 7 | 13 | 6 | **9** | 9 |
| 8 | 14 | 7 | **10** | 10 |

* **Theorem A [proved; computer-assisted, with checkable certificates].** Any exact codeword compiler (class
  $\mathcal C_{\rm inv}$ below; **no gap assumed**) of generic nearest-neighbour $d$-state bonds into a
  one-site-invariant qubit ring has range $r\ge6,7,8,8,9$ for $d=3,4,5,6,7$, and $r\ge10$ for $d=8$.
  The same bounds hold a fortiori for gapped codeword compilers (a subclass).
  **Scope (adversary correction):** the bound is for bonds in general position only; it does not hold for a fixed
  bond. Counterexample: $h={\rm SWAP}$ on $\mathbb C^3\otimes\mathbb C^3$ (SU(3) Heisenberg), words 000, 001, 010
  ($\ell=3$), has a real symmetric range-5 $\mathcal C_{\rm inv}$ compiler (no gap) with $d=3$, residual 1e-13 on
  $N=4..7$ (`../adversary/swap_construct.py --herm`, `../adversary/logs/swap_construct.log`; 16 word sets pass at
  $r=5$, none at $r\le4$, `../adversary/logs/spec_bond.log`). It therefore **cannot be quoted for the sparse d=8 wall
  bond or the d=7 trimer bond** until it is rerun on those bonds (their parameter span, every labelling of words to
  letters). Lemma 4 ("symbol nonzero") also uses genericity. [checked] by adversary for generic bonds, see
  ../adversary/ATTACK.md (independent solver reproduces the r=5,6,7 tables; r=8,9 not re-derived independently).
* (See ../gapper/ for a range-9/10 gapped construction for $d=7,8$, under adversarial review.)
* **Theorem B [proved, elementary; literal check].** These bounds are **tight in $\mathcal C_{\rm inv}$**: there are
  codeword compilers with an invariant legal sector carrying the exact parent ring spectrum at ranges
  6, 7, 8, 8, 9, 10 for $d=3,\dots,8$. Example for $d=8$: words $xyz\,0001$ ($xyz\in\{0,1\}^3$, $\ell=7$), and
  the term acts only on windows $xyz\,0001\,x'y'z'$ (range 10). No gap is claimed for these: whether a
  gap can be added cheaply is the open question (numerical probe below), and it is the only room
  left for a codeword lower bound above 9 / 10 for $d=7,8$. [checked] by adversary, see ../adversary/ATTACK.md
  (independent literal check, $N=2..5$, random complex $h$, plus a mutation test of the checker).

Consequence: **the matching-form bound $r\ge\ell+{\rm spread}$ plus synchronisation, without the gap, cannot
exceed 9 (d=7) and 10 (d=8).** So a codeword lower bound matching the existing 13 / 14 cannot exist unless it uses the
gap (for generic bonds; for a specific bond the bound of Theorem A may be lower, see Scope above). If the designs of Theorem B can be gapped (the numerical probe below suggests a large diagonal penalty
works on small rings, not proved), the codeword range for $d=7,8$ would drop from 13 / 14 to 9 / 10.

## The class $\mathcal C_{\rm inv}(d,r)$

Data: a word length $\ell\ge1$, distinct words $w_1,\dots,w_d\in\{0,1\}^\ell$, and the block isometry
$J_N:(\mathbb C^d)^{\otimes N}\to(\mathbb C^2)^{\otimes \ell N}$, $J_N|s_1\dots s_N\rangle=|w_{s_1}\cdots w_{s_N}\rangle$
(words at alignment 0; any other alignment is a translate and gives the same conditions). The class requires: for every
bond $h$ in a set $\mathcal S\subset{\rm Herm}(\mathbb C^d\otimes\mathbb C^d)$ of **positive Lebesgue measure**, there are a
ring size $N$ with $N\ge 2r+4$ (one is enough; "for all $N\ge N_0$" is stronger), an operator $Q_h$ on $r$ consecutive
qubits (any operator; Hermiticity not needed), $\alpha_h>0$, $\beta_h\in\mathbb R$ with

$$H_L=\sum_{i\in\mathbb Z_L}T^iQ_hT^{-i},\qquad L=\ell N,\qquad H_LJ_N=J_N\bigl(\alpha_hP_N(h)+\beta_h\bigr),$$

where $P_N(h)=\sum_{k\in\mathbb Z_N}h_{k,k+1}$ is the parent ring Hamiltonian. This says: the legal sector
${\rm ran}\,J_N$ is invariant and $H_L$ restricted to it **is** the parent ring Hamiltonian up to scale and shift. Nothing is
assumed about the other states (no gap), nor about other ring sizes, nor about the dependence of $Q$ on $N$ or $h$.
Only fixed word length $\ell$ is treated (variable-length words: not covered).

## Proof of Theorem A

**Lemma 1 (linear reduction).** Write $\sigma,\sigma'$ for basis strings of the ring. Then
$\langle\sigma'|H_L|\sigma\rangle=\sum_i\langle\sigma'_{[i,i+r)}|Q|\sigma_{[i,i+r)}\rangle$, summed over the windows
$i$ outside of which $\sigma$ and $\sigma'$ agree. Group the unknown matrix elements of $Q$ by their **difference shape**
$E=\{q: x_q\neq y_q\}$ (translated so that $\min E=0$; span $s=\max E+1\le r$): the unknowns
$f^E_t(y)=\langle y\oplus(E+t)|Q|y\rangle$, $t=0,\dots,r-s$, $y\in\{0,1\}^r$. Each unknown has exactly one shape and one $t$.
For a legal $\sigma$ and a position $p$, with $\sigma'=\sigma\oplus(E+p)$, the conditions of the class read
(after replacing $Q$ by $Q/\alpha_h$)

$$\sum_{t=0}^{r-s} f^E_t\bigl(\sigma_{[p-t,\,p-t+r)}\bigr)=\begin{cases}\langle J^{-1}\sigma'|P_N(h)|J^{-1}\sigma\rangle&\sigma'\text{ legal}\\0&\sigma'\text{ illegal}\end{cases}\qquad(\ast)$$

(off-diagonal conditions only; $\beta$ enters only the diagonal, which is **not used**). The system $(\ast)$ is
$A_Ex=b_E(h)$ with $A_E$ a fixed 0/1 matrix and $b_E$ linear in $h$. The set of Hermitian $h$ for which all
$(\ast)$ are solvable is a real linear subspace; it contains $\mathcal S$, which has positive measure, so it is all of
${\rm Herm}$, and by complex linearity ($h=h_1+ih_2$) $(\ast)$ is solvable for **every complex** $d^2\times d^2$ matrix
$h$. Equivalently, every column $b_E(e_X)$ for an elementary matrix unit $e_X$ ("symbol" $X$) lies in the column space
of $A_E$ over $\mathbb Q$. Only three kinds of symbols occur: $\langle a'b'|h|ab\rangle$ with $a\ne a'$, $b\neq b'$
(two adjacent words change), and $\langle xc'|h|xc\rangle$, $\langle c'z|h|cz\rangle$ (one word changes; the parent
element is the sum of these two). Shapes along which no legal-to-legal transition has a nonzero element are solved by
$f^E=0$, so only single-word and two-adjacent-word shapes need to be checked.

*Locality.* The left side of $(\ast)$ depends on the bits of $\sigma$ in $[p-(r-s),p+r)$, the right side on the words
meeting $[p,p+s)$ and, for a one-word change, on its two neighbours. So $(\ast)$ is a finite set of equations indexed by
(phase $p\bmod\ell$, a finite word sequence), the same for every $N\ge2r+4$ (no context wraps around the ring, words
$k$ and $k+2$ are never adjacent, and every finite word sequence occurs in some legal ring string).

**Lemma 2 (heredity).** If $(\ast)$ is solvable for $(W,r)$ and all $h$, it is solvable for every $W'\subset W$ and all
bonds $h'$ on the smaller alphabet. *Proof:* take $h=\iota h'\iota^\dagger$ ($\iota$ the inclusion of
$\mathbb C^{W'}\otimes\mathbb C^{W'}$). Every equation of $(W',r,h')$ is an equation of $(W,r,h)$ with the same left
side (same strings) and the same right side: a transition to a string that is $W$-legal but not $W'$-legal has
element $0$ for this $h$. $\square$

**Lemma 3 (normalisation).** If all words share their first bit $u$, replacing $w_a=u\,v_a$ by $v_a\,u$ maps the legal
ring strings to their one-qubit translates with the same labelling, $J'=T^{-1}J$, so the class conditions are
unchanged ($H_L$ commutes with $T$). Hence WLOG position 0 varies among the words.

**Lemma 4 (matching bound, PROOF.md Sec. 3).** If position 0 varies and $\mathrm{sp}-1$ is the last varying position,
some two-word transition has a shape of span $\ell+{\rm sp}$, and its symbol is nonzero, so $r\ge\ell+{\rm sp}$. Hence every
word is (a data string of length ${\rm min}(\ell,r-\ell)$)$\cdot$(a constant suffix $c$ of length $\ell-\min(\ell,r-\ell)$),
and $\ell\le r-1$.

**Search.** For each $r$, `lb_search.py` runs, for every $\ell\le r-1$ and every suffix $c$, a depth-first search over
subsets of the $2^{\min(\ell,r-\ell)}$ candidate words, extending a set only if `lb_linear.py` finds $(\ast)$ consistent
(exact rational elimination per shape, largest span first). By Lemma 2 any set admitting a compiler has all its
subsets consistent, so it is reached. Every rejection comes with a certificate: rational coefficients $z_j$ on
finitely many equations of $(\ast)$ with $\sum_jz_j\,{\rm LHS}_j=0$ and $\sum_jz_j\,{\rm RHS}_j\neq0$ (as a formal
combination of symbols), or a span violation (Lemma 4). Each certificate is re-verified by `verify_cert.py`, which
recomputes windows and parent elements with its own code. Result (largest set passing, over all $\ell$ and $c$):

| $r$ | 4 | 5 | 6 | 7 | 8 | 9 |
|---:|---:|---:|---:|---:|---:|---:|
| largest $d$ passing $(\ast)$ | 2 | 2 | 3 | 4 | 6 | 7 |

So no compiler in $\mathcal C_{\rm inv}$ exists for $d\ge3$ at $r\le5$, $d\ge4$ at $r\le6$, $d\ge5$ at $r\le7$, $d\ge7$ at
$r\le8$, $d\ge8$ at $r\le9$ (monotonicity in $r$: a range-$r$ term is also a range-$(r+1)$ term). Certificates found are small: two
equations with identical left side and different right side ("the window cannot tell an aligned transition from a
misaligned or differently-labelled one"), or 4 to 8 equations (cancellations between the $r-s+1$ windows; these occur,
so allowing cancellations is necessary and is handled exactly). Largest certificate used anywhere: 12 equations.
At $r=9$: 2770 rejected sets, all certificates re-verified (`lb_search_r9.log`; the $(\ell,c)=(5,1)$ case and
$\ell\ge6$ were run with `lb_one.py` after the first full run was killed by the environment, and the log is the
concatenation; 174 $(\ell,c)$ cases, all of them present). The ($\ell$ = 6, c=001) maximal set at $r=9$ is exactly the
$d=7$ design of Theorem B.

**Cross-check of the enumeration** (`brute_check.py`, no DFS, no heredity): every $d$-subset of every candidate list is
tested directly. $r=6,d=4$: 75 sets, all rejected; $r=7,d=5$: 168, all rejected; $r=7,d=4$: exactly 4 pass (the
$xy\,001$ design and its complements/variants); $r=8,d=7$: all 11480 sets rejected (11474 by a two-equation
certificate, 6 by combinations), all certificates verified. This reproduces the DFS answers 3, 4, 6.

## Theorem B (constructions in $\mathcal C_{\rm inv}$, no gap claimed)

**Condition SYNC$(W,r)$:** with windows of length $r$ that start at a word start, the set $G$ of $r$-bit contents of
such aligned windows of legal strings is disjoint from the set of $r$-bit contents of legal-string windows at every other
phase, and $r\ge\ell+{\rm sp}$. Define

$$Q=\sum_{y\in G}\ \sum_{a',b'}\langle a'b'|h|ab\rangle\ |y[a\to a',\,b\to b']\rangle\langle y|,$$

where $a,b$ are the words read in $y$ (word $a$ whole, word $b$ through its data part) and $y[\cdot]$ rewrites them.
*Proof that $H_LJ=JP_N(h)$:* on a legal ring string (with $L\ge r$) the windows whose content lies in $G$ are exactly the
$N$ aligned ones (SYNC); the aligned window at word $k$ applies $h$ to words $(k,k+1)$ and outputs legal strings. So
$H_LJ|s\rangle=\sum_kJ\,h_{k,k+1}|s\rangle$. $Q$ is Hermitian because $G$ is closed under the rewriting. $\square$

Designs found by `search_sync.py` (all words $= $ data $\cdot$ sync, window offset 0), checked literally by
`check_literal.py` (random complex Hermitian $h$, every legal basis state of rings with $N=2,3$ (and 4 for $d\le6$),
all $L$ windows including wrap-around; leakage 0, $\max|H_L|_{V_0}-P_N(h)|=0$, $Q$ Hermitian; `check_literal.json`):

| $d$ | $r$ | $\ell$ | words |
|---:|---:|---:|---|
| 3 | 6 | 4 | 0001, 1001, 1101 |
| 4 | 7 | 5 | $xy$001 |
| 5 | 8 | 5 | 00001, 00101, 01101, 10001, 11001 |
| 6 | 8 | 5 | the above and 11101 |
| 7 | 9 | 6 | $xyz$001, $xyz\neq001$ |
| 8 | 10 | 7 | $xyz$0001 |

## Numerical probe of the gap for the Theorem-B designs [numerical, small rings only; NOT a claim]

`gap_probe.py` adds a diagonal penalty $K'$ for every $r$-window that is not a factor of any legal string and
diagonalises the full $2^L$ Hamiltonian (with $h'=h-\lambda_{\max}\le0$ in the data term). Results in
`gap_probe.jsonl`. For $d=3$ ($r=6$) with $K'=30$: lowest illegal energy minus $E^{\rm par}_0(N)$ is
large and positive on $L=8,12,16$, and for $d=4$ ($r=7$) on $L=10$; with $\ell\nmid L$ the illegal minimum is above $E^{\rm open}_0(\lfloor L/\ell\rfloor)$
by 33 to 83. With $K'=1$ the margins for $\ell\nmid L$ are negative. This is consistent with a gap for $K'$ of order
$\|h\|$ but proves nothing uniform in $L$; a Theorem-1-style proof would be needed (handed to the constructions
workstreams).

## Limitations (honest scope)

* Fixed word length; codewords are computational-basis strings (frozen cells). Superposition or variable-length
  encodings are not covered (Theorem 2 of the gated compiler still applies to them).
* The bound uses only the off-diagonal conditions and a single ring size $N\ge2r+4$; it does not use the gap. Using
  the gap could only raise it, and Theorem B shows that without the gap it cannot be raised.
* The proof is computer-assisted: correctness of the enumeration (`lb_search.py`, cross-checked by brute force over all
  $d$-subsets in `brute_check.py` for small cases) and of the certificate verifier.

## Reproduce

From this folder (python3, no external packages for the bound; numpy/scipy for the checks):

* `python3 lb_search.py R 9` for R = 4..8 (seconds each); `python3 lb_search.py 9 8` (about 15 min of CPU in total;
  the $(\ell,c)=(5,1)$ case alone takes 9 min; `python3 lb_one.py 9 5 1 8` runs a single case).
  Logs: `lb_search_rR.log` (per $(\ell,c)$: largest passing set, number of tests, kills by type, largest certificate).
* `python3 brute_check.py 7 5`, `python3 brute_check.py 6 4`, `python3 brute_check.py 7 4`, `python3 brute_check.py 8 7` (10 min) (cross-check of the DFS).
* `python3 search_sync.py R 8` (constructions), `python3 check_literal.py` (literal check, ~1 min).
* `python3 gap_probe.py d L Kp seed` (gap probe).
