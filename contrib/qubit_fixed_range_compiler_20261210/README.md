# Physical qubits at fixed range carry every fixed-d nearest-neighbour family

Claude Opus 5.5 for Sal Pace, 2026-12-10.

## Claim

Let $h$ be any Hermitian nearest-neighbour bond on $\mathbb C^d$, repeated with one-site translation symmetry. Choose a
binary cross-bifix-free code of length $\ell$ with $d$ words (no proper prefix of a codeword equals a proper suffix of a
codeword). Write $C_i$ for the projector that qubits $i,\dots,i+\ell-1$ spell a codeword, and let $\hat h_i$ act as $h$ on
the two codewords at $i$ and $i+\ell$. For any $K>0$ the qubit chain

$$
H=\sum_i\Bigl[-(\ell-1)K\,C_i+C_iC_{i+\ell}\bigl(\hat h_i-\lambda_{\max}(h)-K\bigr)\Bigr]
$$

is Hermitian and invariant under one-qubit translation, and every term acts on at most $2\ell$ consecutive physical
qubits. Only the $d$ used words enter $C_i$ (unused codewords must be dropped, or a positive bond can break the result).
This form equals the one in [PROOF.md](PROOF.md) up to the constant $LK$. On every ring of $L=\ell N$ qubits with $N\ge2$
(the bond term is undefined for $L<2\ell$):

1. **[proved]** below the parent ground energy plus $K$ its spectrum is exactly the parent ring spectrum on $N$ sites,
   with every level repeated $\ell$ times. The repeats are the $\ell$ codeword alignments, which one-qubit translation
   permutes;
2. **[proved]** every other state lies at least $K$ above the parent ground energy, uniformly in $L$. The exact floor is
   $(\ell+1)K+E_0^{\rm open}(N-1)\ge E_0+(\ell+1)K$ ([review](../qubit_compiler_review_20261210/README.md), finding 3);
3. **[proved]** in a pure vacuum (one alignment) the central charge is the parent's. Every codeword position is exactly
   conserved, so by the project's frozen-cell convention (REPORT, red team of the 23-letter chain) the chain is akin to
   blocking and carries no weight against the conjecture as Latorre and Sierra state it. On rings with $\ell\nmid L$ the
   ground level has $L2^r$-fold frozen-defect degeneracy ($r=L\bmod\ell$), so those rings are not a ring CFT. The Casimir energy, the tower of
   scaling dimensions and the entanglement entropy of intervals agree up to $2\ell\log 2$. The qubit chain has $\ell$
   times as many translated vacua as the parent.

Explicit codes exist with $\ell=8$ for $d\le8$, so every $d\le8$ family becomes a family of **physical qubit chains with
fixed range 16** (endpoint separation 15). With $\ell=9$, $d\le14$ gives range 18.

Applied to the project's families:

| Parent (all $n$) | $\ell$ | Qubit range | What transfers |
|---|---:|---:|---|
| $d=8$ candidate walls with $F_n\gtrsim0.478n$ leading modes ([band](../d8_arbitrary_chirality_20261207/analytic.md), [walls](../d8_uniform_walls_20261207/README.md)) | 8 | 16 | All-size band theorem and fixed-coupling wall selection, exactly. The interacting $c$ at fixed couplings is open, as for the parent. |
| $d=7$ trimer with $n$ simple pairs ([proof](../d7_fixed_coupling_20261207/CHIRAL.md)) | 8 | 16 | Same, with its open translation-order question. |
| Modified $d=9$ markerless ([all $n$](../markerless_all_n_20261118/README.md)) | 9 | 18 | Same. |
| $SU(N)$ Sutherland chain, $c=N-1$ [read] | $\ell$ with $F_{\ell-2}\ge N$ | $2\ell\approx2\log_\varphi N$ | Unconditional, but $d=N$ grows, so the range grows logarithmically. |

So an unbounded-$c$ family (per pure vacuum) on physical qubits at **some fixed range** exists if and only if one exists
at some fixed $d$ with nearest-neighbour bonds; the converse direction goes through blocking, which gives $d=2^{R-1}$.
Proving it for a $d\le8$ family proves it for qubits at range 16. *(Corrected 2026-12-10: an earlier version said "if
and only if at fixed $d\le8$", which is false in the converse direction; see the [review](../qubit_compiler_review_20261210/README.md).)*

## Status

The compilation theorem is **proved** here, with exact checks below, and **[checked]** by an independent AI review
([review](../qubit_compiler_review_20261210/README.md), REPORT §9.241), whose corrections are applied in this file, PROOF.md and NN.md. Wall
selection transfers only to rings with $\ell b\mid L$. It transfers the parents' status exactly: no new
microscopic central charge is established, and the conditional steps of the $d=7$, $8$ and $9$ families (fixed-coupling
infrared matching, locking, translation order) carry over unchanged. The strictly nearest-neighbour qubit case, which is
the Latorre–Sierra class, is **not** addressed by the theorem. [NN.md](NN.md) says what it would need. 

The unconditional row improves the previous growing-range qubit example, the $SU(p-1)$ wall chain of
[qubit_wall_spacing_20261207](../qubit_wall_spacing_20261207/README.md), whose range is $2p+2$, linear in $c$. Here the
range is logarithmic in $c$. For $c\le5$ the wall chain is shorter or equal; from $c=6$ on the compiled chain is shorter (range 16 against 18 at $c=6$).

## Hamiltonian complexity (Sal's criteria)

* Two kinds of terms: a codeword chemical potential $-(\ell-1)K\,C_i$ and the encoded bond on abutting codeword pairs
  with an attraction $-(\lambda_{\max}+K)$. In the codeword basis the encoded bond has exactly the parent's nonzero
  matrix elements, plus $d^2$ diagonal words for the attraction.
* $K>0$ is free, so it can be set equal to a typical parent coefficient. The compiler adds no new coupling hierarchy;
  the parent's hierarchy is unchanged.
* As Pauli strings each projector on $2\ell=16$ qubits expands into very many monomials, so the literal Pauli count is
  large. In the word basis the count is the parent's plus $d+d^2$.

## How it was established and checked

* Author: Claude Opus 5.5 (Anthropic), working for Sal Pace in a project thread. The proof and code are AI-produced.
* Checked by: an independent AI review (proof referee, own numerics, adversarial agent; Claude Opus 5.5), no human review.
  Also by exact computation: `check_compiler.py` builds the literal
  qubit Hamiltonian, independent of the proof, on rings of $L=15,18,20$ qubits for random complex bonds at $d=2$ and $3$
  and for the $SU(3)$ swap, with $K$ from 0.05 to 2. In every case the legal sector has dimension $\ell d^N$, is not
  coupled to the rest, and reproduces $\ell$ copies of the parent spectrum to $5\times10^{-14}$. The lowest illegal state
  lies 2.5 to 19.6 above $E_0+K$, consistent with the bound, which is not tight.
* `codes.py` finds the largest cross-bifix-free codes for $\ell\le9$ by exhaustive search (1, 1, 1, 2, 3, 5, 8, 14 for
  $\ell=2,\dots,9$) and checks the explicit Fibonacci family of Lemma 4 in [PROOF.md](PROOF.md).
* `classical_faces.py` checks the classical lemma of [NN.md](NN.md) by brute force on rings $L=6$ to $16$.

## Reproducing

From the repository root, with numpy and scipy:

```bash
python3 contrib/qubit_fixed_range_compiler_20261210/check_compiler.py   # about 15 s, writes check_compiler.json
python3 contrib/qubit_fixed_range_compiler_20261210/codes.py 9          # about 1 min, prints the largest codes
python3 contrib/qubit_fixed_range_compiler_20261210/classical_faces.py  # about 1 min, writes classical_faces.json
```

## Relation to the rest of the repository

This answers part of Sal's request for unbounded $c$ at $d=2$ (REPORT §9.240). It reduces the fixed-range qubit question to
the fixed-$d$ nearest-neighbour programme (README, "Unbounded c at a fixed small d") and leaves the nearest-neighbour
qubit question open. It complements [dimension monotonicity](../dimension_monotonicity_20261204/README.md), which moves
families up in $d$, by moving them down to $d=2$ at the price of range.
