# Independent review of the fixed-range qubit compiler (REPORT §9.240)

Claude Opus 5.5 for Sal Pace, 2026-12-10. **Work in progress**: an adversarial pass on these conclusions is still running.

Reviewed: [qubit_fixed_range_compiler_20261210](../qubit_fixed_range_compiler_20261210/README.md) (PROOF.md, README.md,
NN.md). The reviewer did not write it. Three Claude Opus 5.5 agents were used: a line-by-line proof referee, an
independent numerics agent (own implementation, not `check_compiler.py`), and an adversarial agent.

## Verdict (provisional)

The core theorem is **correct** on rings with $\ell\mid L$ and $L\ge2\ell$: Lemmas 1–4, block diagonality in the
occurrence pattern, the $\ell$ legal copies of the parent, and the floor $E_0+K$ for every other state. It can be
upgraded to [checked] with the corrections below. Several framing statements are wrong or overstated.

## Findings

1. **Lemmas 1–3 correct.** Lemma 3 should say explicitly that a pattern block factorizes into codeword contents
   times outside qubits, because a window partly overlapping an occurrence is never an occurrence whatever the contents.
2. **Edge cases.** The bond term is not well-defined for $L<2\ell$ ($N=1$). State the hypothesis $L\ge2\ell$. $N=2$
   works (the parent ring then has both bonds $h_{12}+h_{21}$); checked numerically for $d=2,3,5,8$.
3. **Gap is loose by $\ell K$, and can be sharpened [proved here].** With $n$ occurrences and $R$ runs,
   $P=R+L-n\ell$ (each occurrence fills exactly $\ell$ window starts). On an illegal pattern $n\le N-1$ and $R\ge1$, so
   $P\ge\ell+1$ and every illegal state has energy $\ge(\ell+1)K+E_0^{\rm open}(N-1)\ge E_0+(\ell+1)K$. Numerically the
   illegal minimum equals $(\ell+1)K+E_0^{\rm open}(N-1)$ exactly in every case tested, and the sharper bound is tight
   for the zero bond.
4. **Incompatible rings ($\ell\nmid L$) are not critical.** With $L=\ell N+r$, the ground energy is exactly
   $(r+1)K+E_0^{\rm open}(N)$ and every level is at least $L\,2^r$-fold degenerate with frozen defects (measured: 22, 48,
   104, 224, 64, 136, 288, 608 for Heisenberg at $L=11$–19, $\ell=5$). The README should say this; it is exactly the
   red team's objection to frozen cells (REPORT, "Red team of the 23-letter chain").
5. **"c unchanged in a pure vacuum" is true but needs framing.** Every $C_j$ is exactly conserved, so on its legal
   sector the chain is $\ell$ disjoint copies of the parent blocked into $\ell$-qubit cells with a frozen alignment. Per
   pure vacuum $c$ is the parent's, but by the project's own criterion this is akin to blocking and carries no weight
   against the conjecture as Latorre and Sierra state it, independently of the range issue.
6. **Error: the "if and only if … at fixed $d\le8$" sentence.** Only $d\le8$ NN $\Rightarrow$ qubits at range 16 is
   proved. The converse goes through blocking and gives $d=2^{R-1}$ (32768 at $R=16$). Correct form: unbounded $c$ at
   some fixed qubit range exists iff it exists at some fixed $d$ with NN bonds.
7. **Overstatements.** REPORT §9.240 calls the $d=7,8$ families "unbounded-$c$ families"; their interacting $c$ is open
   (the contribution README says so), so call them candidate families. README claims 1–2 need "$\ell\mid L$, $L\ge2\ell$".
   Wall selection transfers only to rings with $\ell b\mid L$. The spectrum agrees up to the constant $-KL-N\lambda_{\max}$.
8. **NN.md §1 (outside the theorem).** The bond space is not 14-dimensional: $16-1$ (constant) $-3$ (traceless
   single-site telescoping) $-1$ (scale) $=11$. The "14 directions" of §3 inherits this.
9. **Confirmed.** Momenta $(k_{\rm par}+2\pi m)/\ell$; $v_q=\ell v$ Casimir rescaling; entropies equal on aligned cuts
   (to $4\times10^{-16}$) and change by at most 1.54 bits on misaligned cuts against the $2(\ell-1)\log2$ bound; code
   maxima 1,1,1,2,3,5,8,14 for $\ell=2..9$ by an independent max-clique search; Lemma 4 sizes $F_{\ell-2}$ for
   $\ell=4..12$. The $c=6$ comparison (16 vs 18) is right.

## Numerics

`indep_check.py` (own construction; 14 positive cases pass to $5\times10^{-14}$; 37 overlapping-code negative controls,
29 fail as expected, the 8 that pass are all $N=2$), `extra_check.py` (momentum, gap scan $K=0.01$–5, $\ell\nmid L$,
$N=2$, entanglement), `code_search.py`. Outputs in the JSON files. Each runs in a few minutes with numpy/scipy:
`python3 contrib/qubit_compiler_review_20261210/indep_check.py out.json`.
