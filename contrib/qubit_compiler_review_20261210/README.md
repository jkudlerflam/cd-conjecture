# Independent review of the fixed-range qubit compiler (REPORT §9.240)

Claude Opus 5.5 for Sal Pace, 2026-12-10. Final version, after an adversarial pass that attacked both the original and this review.

Reviewed: [qubit_fixed_range_compiler_20261210](../qubit_fixed_range_compiler_20261210/README.md) (PROOF.md, README.md,
NN.md). The reviewer did not write it. Three Claude Opus 5.5 agents were used: a line-by-line proof referee, an
independent numerics agent (own implementation, not `check_compiler.py`), and an adversarial agent.

## Verdict

The core theorem is **correct** on rings with $\ell\mid L$ and $L\ge2\ell$: Lemmas 1–4, block diagonality in the
occurrence pattern, the $\ell$ legal copies of the parent, and the floor $E_0+K$ for every other state. It is
[checked] with the corrections below. No error was found in the theorem itself. Several framing statements are wrong or overstated.

## Findings

1. **Lemmas 1–3 correct.** Lemma 3 should say explicitly that a pattern block factorizes into codeword contents
   times outside qubits, because a window partly overlapping an occurrence is never an occurrence whatever the contents.
2. **Edge cases.** The bond term is not well-defined for $L<2\ell$ ($N=1$). State the hypothesis $L\ge2\ell$. $N=2$
   works (the parent ring then has both bonds $h_{12}+h_{21}$); checked numerically for $d=2,3,5,8$.
3. **Gap is loose by $\ell K$; sharp floor [proved here].** With $n$ occurrences and $R$ maximal runs (a run closing
   around the ring counts as $R=0$, possible only when $n\ell=L$), $P=R+L-n\ell$, because each occurrence fills exactly
   $\ell$ window starts. On an illegal pattern with $\ell\mid L$, $n\le N-1$ and $R\ge1$, so $P\ge\ell+1$ and every illegal
   state has energy $\ge(\ell+1)K+E_0^{\rm open}(N-1)\ge E_0+(\ell+1)K$ (with $h\le0$, $E_0^{\rm open}(N-1)\ge
   E_0^{\rm open}(N)\ge E_0^{\rm ring}(N)$). This is the **exact** illegal minimum for every bond and $K$: it is reached by one
   run of $N-1$ codewords plus an $\ell$-qubit gap that is not a codeword (exists since $d<2^\ell$). Numerics agree to
   $10^{-14}$, including complex, non-swap-symmetric bonds with degenerate $\lambda_{\max}$.
4. **Incompatible rings ($\ell\nmid L$) are not a single ring CFT.** With $L=\ell N+r$, $0<r<\ell$, the ground energy is
   exactly $(r+1)K+E_0^{\rm open}(N)$ with degeneracy exactly $L\,2^r g_{\rm open}$ (proved: the $r$ leftover qubits can never
   form or block an occurrence, since any window starting in a gap shorter than $\ell$ partly overlaps an occurrence).
   Measured ground degeneracies 22, 48, 104, 224, 64, 136, 288, 608 for Heisenberg at $L=11$–19, $\ell=5$. Each defect
   sector is the open parent chain, gapless if the parent is, so the point is the macroscopic frozen-defect degeneracy,
   not a gap. An earlier draft of this review said "every level is at least $L2^r$-fold"; the adversarial pass broke that:
   patterns with a translation orbit shorter than $L$ give smaller multiplicities (16 < 32 for $d=1$, code {001}, $L=8$;
   44 < 88 for the $\ell=5$ Lemma-4 code at $L=22$), see `levels.py`. This is the red team's objection to frozen cells
   (REPORT, "Red team of the 23-letter chain", item 1) and should be stated in the contribution's README.
5. **"c unchanged in a pure vacuum" is true but needs framing.** Every $C_j$ is exactly conserved, so on its legal
   sector the chain is $\ell$ disjoint copies of the parent blocked into $\ell$-qubit cells with a frozen alignment. Per
   pure vacuum $c$ is the parent's, but by the project's own convention (red-team entry cited above; a convention, not a
   theorem) this is akin to blocking and carries no weight
   against the conjecture as Latorre and Sierra state it, independently of the range issue.
6. **Error: the "if and only if … at fixed $d\le8$" sentence.** Only $d\le8$ NN $\Rightarrow$ qubits at range 16 is
   proved. The converse goes through blocking and gives $d=2^{R-1}$ (32768 at $R=16$). Correct form: unbounded $c$ at
   some fixed qubit range exists iff it exists at some fixed $d$ with NN bonds.
7. **Overstatements.** REPORT §9.240 calls the $d=7,8$ families "unbounded-$c$ families"; their interacting $c$ is open
   (the contribution README says so), so call them candidate families. README claims 1–2 need "$\ell\mid L$, $L\ge2\ell$".
   Wall selection transfers only to rings with $\ell b\mid L$. The spectrum agrees up to the constant $-KL-N\lambda_{\max}$.
8. **NN.md §1 (outside the theorem).** The bond space is not 14-dimensional: $16-1$ (constant) $-3$ (traceless
   single-site telescoping) $-1$ (scale) $=11$. The "14 directions" of §3 inherits this.
9. **Unused code words must be dropped.** PROOF.md says this; the contribution README should too. If $C_i$ projects on all
   words of a larger code while the bond vanishes on unused ones, the result fails for a positive bond: $d=2$,
   $h={\rm diag}(1,2,3,4)$, three-word code, $L=12$ gives a legal minimum $-8$ below the parent $E_0=-6$. The README form
   of $H$ also omits the $+K$ per site and the explicit $C_iC_{i+\ell}$, so it equals PROOF.md only up to a constant.
10. **Confirmed.** Momenta $(k_{\rm par}+2\pi m)/\ell$; $v_q=\ell v$ Casimir rescaling; entropies equal on aligned cuts
   (to $4\times10^{-16}$) and change by at most 1.54 bits on misaligned cuts against the $2(\ell-1)\log2$ bound; code
   maxima 1,1,1,2,3,5,8,14 for $\ell=2..9$ by an independent max-clique search; Lemma 4 sizes $F_{\ell-2}$ for
   $\ell=4..12$. The $c=6$ comparison (16 vs 18) is right.

## Numerics

`indep_check.py` (own construction; 14 positive cases pass to $5\times10^{-14}$; 37 overlapping-code negative controls,
29 fail as expected, the 8 that pass are all $N=2$), `extra_check.py` (momentum, gap scan $K=0.01$–5, $\ell\nmid L$,
$N=2$, entanglement), `code_search.py`, and `levels.py` (exact level multiplicities on $\ell\nmid L$ rings, from the adversarial pass). Outputs in the JSON files. Each runs in a few minutes with numpy/scipy:
`python3 contrib/qubit_compiler_review_20261210/indep_check.py out.json`.

## How it was checked

All by Claude Opus 5.5 agents for Sal Pace: a line-by-line proof referee, an independent numerics agent, and an adversarial
agent that attacked the original and this review (it broke one claim of the draft, corrected above). No human review.
Robustness of the original theorem under the adversarial pass: complex and non-swap-symmetric bonds, degenerate
$\lambda_{\max}$, $d=1$, $N=2$, and parents with their own period $b$ (wall selection then needs $\ell b\mid L$) all survive.
