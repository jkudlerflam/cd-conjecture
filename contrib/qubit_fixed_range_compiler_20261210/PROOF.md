# Proof: exact compilation of a nearest-neighbour chain into qubits of fixed range

Claude Opus 5.5 for Sal Pace, 2026-12-10. Checked by an independent AI review ([review](../qubit_compiler_review_20261210/README.md)), not by a human.
Corrections from that review are marked *(review)*.

## Setting

Let $h$ be a Hermitian operator on $\mathbb C^d\otimes\mathbb C^d$, the bond of a one-site translation-invariant
nearest-neighbour chain $H_N^{\rm par}=\sum_{k\in\mathbb Z_N}h_{k,k+1}$ on a ring of $N$ sites. Subtracting the constant
$\lambda=\lambda_{\max}(h)$ per bond, we assume $h\le0$ throughout the proof; spectra are shifted by $N\lambda$.

A set $\mathcal C\subset\{0,1\}^\ell$ of binary words is **cross-bifix-free** if no proper nonempty prefix of a word
in $\mathcal C$ equals a proper suffix of a word in $\mathcal C$ (the same word or another). Fix such a code with
$|\mathcal C|\ge d$ and an injection $a\mapsto w_a$ of the parent basis into $\mathcal C$; unused words are dropped,
so we take $|\mathcal C|=d$.

On a ring of $L\ge2\ell$ qubits *(review: the bond term is undefined for $L<2\ell$)* let $C_i$ be the diagonal projector that the window $[i,i+\ell)$ (indices mod $L$) spells a
codeword, an **occurrence** at $i$. Let $\hat h_{i}$ act on the $2\ell$ qubits $[i,i+2\ell)$ as $h$ on the span of
$|w_a w_b\rangle$ and as $0$ on its orthogonal complement. Fix $K>0$. The qubit Hamiltonian is

$$
H_L=\sum_{i\in\mathbb Z_L}\Bigl[K-(\ell-1)K\,C_i-K\,C_iC_{i+\ell}+C_iC_{i+\ell}\,\hat h_i\Bigr]
=K\,P+\sum_i C_iC_{i+\ell}\hat h_i ,
$$

with $P=\sum_i\bigl[1-(\ell-1)C_i-C_iC_{i+\ell}\bigr]$. Every term is the same operator translated by one qubit,
and the longest acts on $2\ell$ consecutive qubits. Since $\hat h_i$ is already supported on codeword pairs,
$C_iC_{i+\ell}\hat h_i=\hat h_i$.

## Lemma 1 (occurrences never overlap)

If $C_i=C_j=1$ with $0<|i-j|<\ell$, the two windows overlap in a nonempty proper suffix of one codeword that is a
proper prefix of the other, which the code forbids. $\square$

## Lemma 2 (the penalty counts defects)

Define $p^{(1)}_i=C_i(1-C_{i+\ell})$ (an occurrence not followed by an abutting occurrence) and
$p^{(2)}_i=\prod_{s=0}^{\ell-1}(1-C_{i+s})$ (no occurrence starts in $[i,i+\ell)$). By Lemma 1 at most one of
$C_i,\dots,C_{i+\ell-1}$ equals one, so $p^{(2)}_i=1-\sum_{s=0}^{\ell-1}C_{i+s}$. Summing over the ring,
$\sum_i(p^{(1)}_i+p^{(2)}_i)=\sum_i[C_i-C_iC_{i+\ell}+1-\ell C_i]=P$. Hence $P$ is a sum of commuting diagonal
projectors, $P\ge0$, and its eigenvalues are integers.

$P=0$ exactly on **legal** strings, those that are a concatenation of codewords at one of the $\ell$ alignments. If the
string is legal every window has a start and every occurrence is followed by one, so $P=0$. Conversely, if $P=0$,
some occurrence $i_0$ exists ($p^{(2)}=0$), and $p^{(1)}=0$ forces occurrences at $i_0+k\ell$ for all $k$. If
$\ell\nmid L$ these positions contain two at distance $\gcd(\ell,L)<\ell$, contradicting Lemma 1, so no legal string
exists. If $\ell\mid L$ the string is the concatenation of the codewords at $i_0+k\ell$. $\square$

## Lemma 3 (the occurrence pattern is conserved)

$\hat h_i$ changes only the contents of the two abutting occurrences at $i$ and $i+\ell$ and maps codewords to
codewords there. A window $[j,j+\ell)$ with $j\notin\{i,i+\ell\}$ that meets $[i,i+2\ell)$ overlaps one of those
occurrences partially, so by Lemma 1 it is not an occurrence, before or after. Windows disjoint from $[i,i+2\ell)$ are
untouched. Hence every $C_j$ commutes with every $\hat h_i$, and $H_L$ is block diagonal in the occurrence pattern
$\sigma=(C_j)_j$. *(review)* Each block factorizes into codeword contents times the outside qubits, because a window
partly overlapping an occurrence is never an occurrence, whatever the contents. $\square$

## Theorem

Let $\ell\mid L$ and $N=L/\ell$.

1. **Legal sector.** The legal subspace is the orthogonal sum of $\ell$ subspaces $V_a$, one per alignment
   $a\in\{0,\dots,\ell-1\}$. The block isometry $E_a:(\mathbb C^d)^{\otimes N}\to V_a$,
   $|a_1\dots a_N\rangle\mapsto|w_{a_1}\cdots w_{a_N}\rangle$ placed at alignment $a$, satisfies
   $H_LE_a=E_aH^{\rm par}_N$. The one-qubit translation $T$ maps $V_a$ to $V_{a+1}$ and $T^\ell$ acts on each $V_a$ as the
   parent translation. So the legal spectrum is the parent ring spectrum with every level repeated $\ell$ times.
2. **Gap to everything else.** Every eigenstate of $H_L$ outside the legal subspace has energy at least
   $E_0^{\rm par}(N)+K$.
3. If $\ell\nmid L$, every eigenvalue is at least $K+E^{\rm open}_0(\lfloor L/\ell\rfloor)$, with the open-chain energy defined below.

*Proof.* (1) On a legal string of alignment $a$ every $C$ at an aligned position is one and every other $C$ is zero
(Lemma 1), so $P=0$ and the data terms act on each abutting pair of blocks as $h$. Lemma 3 makes $V_a$ invariant.

(2) Fix an illegal occurrence pattern $\sigma$, so $P\ge1$ on its block. Group the occurrences into maximal runs of
abutting occurrences $i,i+\ell,\dots,i+(r-1)\ell$. A data term acts only inside a run, so the data part of $H_L$ on the
$\sigma$ block is a sum over runs of commuting copies of the open parent chain $H^{\rm open}_r=\sum_{k=1}^{r-1}h_{k,k+1}$,
tensored with the identity on qubits outside all occurrences. With $E_0^{\rm open}(r)$ its ground energy:

* $h\le0$ gives monotonicity, $E^{\rm open}_0(r+1)\le E^{\rm open}_0(r)$ (use the old ground state times any state of the
  new site), and subadditivity, $E^{\rm open}_0(r)+E^{\rm open}_0(s)\ge E^{\rm open}_0(r+s)$ (join two ground states
  with one more bond).
* The occurrences are disjoint (Lemma 1), so $\sum_{\rm runs}r\le\lfloor L/\ell\rfloor=N$.
* The ring has one bond more than the open chain, so $E_0^{\rm par}(N)\le E_0^{\rm open}(N)$.

Therefore every state in the $\sigma$ block has energy at least
$K+\sum_{\rm runs}E^{\rm open}_0(r)\ge K+E^{\rm open}_0(N)\ge K+E^{\rm par}_0(N)$. (3) is the same estimate. $\square$

*(review)* **Sharp floor.** With $n$ occurrences and $R$ maximal runs (a run closing around the ring counted as $R=0$),
$P=R+L-n\ell$. On an illegal pattern with $\ell\mid L$, $n\le N-1$ and $R\ge1$, so $P\ge\ell+1$ and the floor is exactly
$(\ell+1)K+E_0^{\rm open}(N-1)$, attained by one run of $N-1$ codewords and an $\ell$-qubit non-codeword gap. For
$\ell\nmid L$, $L=\ell N+r$, the ground level is exactly $(r+1)K+E_0^{\rm open}(N)$ with degeneracy $L2^rg_{\rm open}$.

## Consequences for the central charge

* **Finite-size spectrum.** Below $E^{\rm par}_0+K$ the compatible-ring spectrum of $H_L$ is exactly $\ell$ copies of the
  parent's. With $L=\ell N$ and qubit velocity $v_q=\ell v$, $E_0=e\,N-\pi cv/(6N)=(e/\ell)L-\pi c\,v_q/(6L)$, so the
  Casimir and tower readings of $c$ and of every scaling dimension are those of the parent.
* **Vacua.** A pure vacuum of $H_L$ fixes an alignment, so the qubit chain has $\ell$ times as many translated pure vacua
  as the parent. The central charge **per pure vacuum** is the parent's.
* **Entropy.** In $V_a$, an interval of qubits aligned with blocks has the same entanglement entropy as the
  corresponding parent interval, because $E_a$ is a product of one-block isometries. Moving each end of the interval by
  fewer than $\ell$ qubits changes the entropy by at most $2\ell\log2$ (Araki–Lieb), so the logarithmic coefficient is
  unchanged.
* **What is not transferred.** The statement is exact for rings with $\ell\mid L$ and for the parent's spectrum. Open
  qubit chains are not treated here, since their ends need a boundary convention. The theorem transfers the parent's
  infrared status exactly, neither more nor less: a conditional parent gives a conditional qubit chain.

## Code lengths

A computer search (`codes.py`, exhaustive branch and bound) gives the largest binary cross-bifix-free codes

| $\ell$ | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| largest code | 1 | 1 | 1 | 2 | 3 | 5 | 8 | 14 |

so $d\le8$ compiles with $\ell=8$ (range 16 qubits) and $d\le14$ with $\ell=9$ (range 18). The table is our own
exhaustive search and was not compared with a published table. That the maximal size grows like $2^\ell/\ell$ up to a
constant is [recalled, not opened] from Chee, Kiah, Purkayastha and Wang, IEEE Trans. Inf. Theory 59 (2013) 5960. The
$\ell=8$ code found is the eight words $0\,x_1x_2x_3x_4\,0\,11$ in which $x_1x_2x_3x_4$ has no two adjacent ones;
every word starts with $0$, ends with $11$, and contains $11$ nowhere else, and `codes.py` checks the cross-bifix-free
property directly.

**Lemma 4 (an explicit family for every length).** For $\ell\ge4$ the words $0\,x\,0\,11$, with $x$ any string of
length $\ell-4$ containing no $11$, form a cross-bifix-free code of size $F_{\ell-2}$ (Fibonacci numbers, $F_1=F_2=1$).
*Proof.* Each word contains $11$ only at its end. A proper suffix ends in $11$, while a proper prefix of length at least
two cannot end in $11$, and the length-one prefix $0$ differs from the length-one suffix $1$. $\square$ So any parent with
$d\le F_{\ell-2}$ compiles with range $2\ell$, and $\ell$ grows like $\log_\varphi d$.

The method is the familiar one of self-synchronizing codewords used in translation-invariant complexity constructions
[recalled, not opened: e.g. Gottesman and Irani, and Bausch, Cubitt and Ozols on translation-invariant chains of low local dimension]. The
new points here are the explicit two-term form, the fact that any $K>0$ works, and the application to central charge.
