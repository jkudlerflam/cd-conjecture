# Proofs: the gated-field compiler and the parameter-counting lower bound

Claude Opus 5.5 for Sal Pace, 2026-12-10. Not yet checked by a human or an independent agent.

Notation as in [the range-16 compiler](../../qubit_fixed_range_compiler_20261210/PROOF.md): $h$ is a Hermitian bond on
$\mathbb C^d\otimes\mathbb C^d$, $h'=h-\lambda_{\max}(h)\le0$, $H^{\rm par}_N=\sum_{k\in\mathbb Z_N}h'_{k,k+1}$, and
$E^{\rm open}_0(n)$ is the ground energy of the open chain of $n$ sites with bond $h'$ ($E^{\rm open}_0(1)=0$). Because
$h'\le0$: $E^{\rm open}_0$ is non-increasing, subadditive, and $E^{\rm par}_0(N)\le E^{\rm open}_0(N)\le 0$.

## 1. The gated-field compiler

### Data

* A window length $r$ (the range) and a word length $\ell$.
* Two **fields** $F_1,F_2=F_1+\ell\subset\{0,\dots,r-1\}$ of $m$ positions each, and an injective encoding
  $a\mapsto x_a\in\{0,1\}^m$, $a=1,\dots,d$, with image $A$.
* A **gate**: a diagonal projector $\Gamma$ on $r$ qubits such that $\Gamma=1$ forces both fields to lie in $A$, and
  such that $\Gamma$ depends on the field contents only through their membership in $A$ (**closure**).
  $\Gamma_i$ is its translate to the window $[i,i+r)$ of a ring.
* The **data term** $\hat h_i=\Gamma_i\,h'_{F_1(i),F_2(i)}\,\Gamma_i$, which acts as $h'$ on the encoded contents of the
  two fields of window $i$ and as $0$ elsewhere.
* A **legal string** is a ring configuration in which $\Gamma_{i_0+k\ell}=1$ for all $k$, for some alignment $i_0$.

Two families are covered. (a) *Sync-bit words*: a word is $\ell$ bits, of which the positions $D$ ($|D|=m$) carry data
and the others fixed sync bits $u$; the gate checks that the window agrees with the periodic pattern
$\cdots u\,x\,u\,y\,u\cdots$ on every non-data position it covers (data positions of the two words in the middle are the
fields, data positions of further words are unchecked). (b) *Factor gates* (`table_gate.py`): the words are a code
$W$ of length $\ell$, the fields are the two middle words, and the gate also requires the $k_1$ bits before them to be a
suffix and the $k_2$ bits after them to be a prefix of a codeword.

The qubit Hamiltonian, with $K'>0$, is

$$
H_L=\sum_{i\in\mathbb Z_L}\Bigl[\tfrac{K'}{\ell}-K'\,\Gamma_i+\hat h_i\Bigr],
$$

one-qubit translation invariant, with every term on at most $r$ consecutive qubits. In the word basis it has two
couplings besides the parent's: a gate chemical potential $-K'$ and a constant.

### Finite conditions

With $S(\sigma)=\{i:\Gamma_i(\sigma)=1\}$ for a basis configuration $\sigma$:

* **CONS.** If $\Gamma_i(\sigma)=1$ and $\sigma'$ differs from $\sigma$ only on the fields of window $i$, with values in
  $A$, then $\Gamma_j(\sigma')=\Gamma_j(\sigma)$ for every $j$.
* **EXCL.** $\Gamma_i\Gamma_{i+\delta}=0$ for $0<\delta<\ell$.
* **FIELD.** $\Gamma_i\Gamma_{i+\delta}=0$ whenever a field of window $i$ and a field of window $i+\delta$ intersect
  without being equal.
* **SPACING.** $\Gamma_i\Gamma_{i+\delta}=0$ for $\ell<\delta<2\ell$. (Equivalently $G\ge2\ell$ in the scripts.)
* **LEGAL.** The gates at $i_0+k\ell$ determine every bit that is not in one of their fields (true when every
  non-field position of the window is checked and $r\ge\ell$), and every concatenation of words has all its aligned
  gates on.

Each condition involves two windows at offset $|\delta|<r$, so it is a finite check on at most $2r-1$ bits:
`gated.py` and `table_gate.py` enumerate all field values in $A^2$ and all free bits.

### Theorem 1

Assume CONS, EXCL, FIELD, SPACING and LEGAL, and set $K'=K>0$. On a ring of $L=\ell N\ge2r-1$ qubits (so that two
overlapping windows never wrap onto each other and the two-window checks apply verbatim):

1. **[proved]** the legal subspace is the orthogonal sum of $\ell$ subspaces $V_{i_0}$, each invariant, and
   $H_L|_{V_{i_0}}$ is unitarily equivalent to $H^{\rm par}_N$ (block isometry $|a_1\dots a_N\rangle\mapsto$ the word
   string). One-qubit translation maps $V_{i_0}$ to $V_{i_0+1}$. So the legal spectrum is the parent ring spectrum
   (shifted by $-N\lambda_{\max}$), every level repeated $\ell$ times;
2. **[proved]** every state orthogonal to the legal subspace has energy at least $E^{\rm par}_0(N)+K$;
3. **[proved]** if $\ell\nmid L$ there is no legal state and every energy is at least $K'/\ell+E^{\rm open}_0(\lfloor L/\ell\rfloor)$.

*Proof.* **Sectors.** By closure $\hat h_i$ maps a configuration with $\Gamma_i=1$ to combinations of configurations that
differ only on the fields of window $i$, with values in $A$. By CONS these have the same $S$. Bits outside the fields of
the gates in $S$ are not changed by any $\hat h_j$ with $j\in S$, and $\hat h_j=0$ for $j\notin S$. So $H_L$ is block
diagonal in $S$ and in the bits outside $\bigcup_{i\in S}(F_1(i)\cup F_2(i))$. The diagonal part is
$K'(L/\ell-|S|)$ on the block.

**Graph of a sector.** Fix $S$. By FIELD the fields of the gates in $S$ are pairwise equal or disjoint. $F_1(i)=F_1(j)$ or
$F_2(i)=F_2(j)$ forces $i=j$ and $F_2(i)=F_1(j)$ forces $j=i+\ell$. Take the distinct fields as vertices and the gates as
edges $F_1(i)\to F_2(i)$. Every vertex is the tail of at most one edge and the head of at most one, so the graph is a
disjoint union of directed paths and cycles, and consecutive gates on a path are at $i,i+\ell,i+2\ell,\dots$. A cycle
of $c$ gates satisfies $c\ell=wL$ with $w\ge1$. If $w\ge2$ there are more than $L/\ell$ gates, so two of them are closer
than $\ell$, against EXCL. So a cycle has exactly $N$ gates at $i_0+k\ell$ (and needs $\ell\mid L$). On the block, by
closure, each field ranges over $A\cong\mathbb C^d$ and the data part is the parent Hamiltonian on this graph, i.e. a sum of
commuting open chains (one per path, $n_c=$ gates$+1$ sites) and parent rings, tensored with the identity.

**Counting.** List the gates of $S$ in cyclic order. Consecutive gaps are $\ge\ell$ (EXCL), and a gap different from
$\ell$ is $\ge2\ell$ (SPACING), because two cyclically consecutive gates are a pair of simultaneously active gates. So
$|S|\le L/\ell$, and the gaps equal to $\ell$ are exactly the edges inside paths. Give the path whose first gate is $i$
and which has $p$ gates the territory $[i,i+(p+1)\ell)$. The next path starts at least $2\ell$ after the last gate
$i+(p-1)\ell$, so territories are disjoint, and the number of vertices satisfies $\ell\sum_c n_c\le L$.

**(1)** If $|S|=N$, all gaps equal $\ell$ and the graph is one cycle through the aligned gates; by LEGAL the block is
one-dimensional in the non-field bits, so it is $V_{i_0}$ and $H_L|_{V_{i_0}}\cong H^{\rm par}_N$ with zero penalty.
Different alignments give disjoint gate sets (EXCL), so the $V_{i_0}$ are orthogonal. Translation acts as stated.

**(2)** If $|S|<N$ the graph has no cycle, the penalty is $K'(N-|S|)\ge K$, and the data energy is at least
$\sum_cE^{\rm open}_0(n_c)\ge E^{\rm open}_0(\sum_cn_c)\ge E^{\rm open}_0(N)\ge E^{\rm par}_0(N)$ by subadditivity,
monotonicity and $\sum_cn_c\le N$. **(3)** is the same estimate with $|S|\le\lfloor L/\ell\rfloor<L/\ell$. $\square$

*Remark (dropping SPACING).* If only EXCL holds for the gaps, $\#\text{paths}\le L-\ell|S|$, hence
$\sum_cn_c-N\le(\ell-1)(N-|S|)$, and $E^{\rm open}_0(n+1)\ge E^{\rm open}_0(n)+\lambda_{\min}(h')$ gives the same
theorem with $K'=K+(\ell-1)\,(\lambda_{\max}(h)-\lambda_{\min}(h))$. All designs reported here satisfy SPACING, so
$K'=K$ and any $K>0$ works.

## 2. Lower bound by parameter counting

### Theorem 2 **[proved, conditional on a rank computation]**

Let $\mathcal N$ be a finite set of ring sizes and $R_d(\mathcal N)$ the generic rank of the Jacobian of the polynomial
map $F:h\mapsto\bigl(\operatorname{tr}(H^{\rm par}_N)^k\bigr)_{N\in\mathcal N,\,1\le k\le d^N}$ on the
$d^4$-dimensional space of Hermitian bonds. Suppose that for every $h$ in a set of positive Lebesgue measure there are
a one-site-invariant qubit interaction $Q_h$ of range $r$, constants $\alpha_h>0$ and $\beta_{h,N}$, and ring sizes
$L_h(N)\ge r$, such that for each $N\in\mathcal N$ the multiset $\alpha_h\,{\rm spec}H^{\rm par}_N+\beta_{h,N}$ is
contained in ${\rm spec}\,H_{L_h(N)}(Q_h)$. Then

$$
R_d(\mathcal N)\le 3\cdot4^{\,r-1}+1+|\mathcal N|+1 .
$$

No gap, locality of the embedding, block structure or translation property of the legal sector is assumed: only that each
parent ring spectrum appears, up to one overall scale and a shift per size, inside a qubit ring spectrum.

*Proof.* (i) *Qubit side.* For $L\ge r$ the map $Q\mapsto H_L(Q)=\sum_iT^iQT^{-i}$ is linear and kills every telescoping
interaction $B\otimes1-1\otimes B$ ($B$ on $r-1$ qubits), a space of dimension $4^{r-1}-1$. So it factors through a
fixed quotient $V$ of dimension $D_r=4^r-4^{r-1}+1=3\cdot4^{r-1}+1$, the same for all $L$. Fix a choice $c$ of the sizes
$L(N)$ and of index sets $I_N$ in the sorted spectrum of $H_{L(N)}$. The map
$(q,\alpha,\beta)\mapsto$ power sums of $(\lambda_{I_N}(H_{L(N)}(q))-\beta_N)/\alpha$ is semialgebraic (sorted
eigenvalues are continuous semialgebraic functions), so its image $Z_c$ is semialgebraic of dimension at most
$D:=D_r+|\mathcal N|+1$. There are countably many choices $c$, and the hypothesis says $F(h)\in\bigcup_cZ_c$.

(ii) *Parent side.* $F$ is polynomial, so the set $U$ where ${\rm rank}\,dF=R^*:=R_d(\mathcal N)$ is a nonempty
Zariski-open set and its complement is null. Near a point of $U$, by the constant-rank theorem $F$ is a submersion onto an
embedded $R^*$-dimensional manifold $M$. Each $Z_c\cap M$ is a finite union of $C^1$ manifolds of dimension $\le D$; if
$D<R^*$ it is null in $M$, and its preimage under the submersion is null. A countable union of null sets is null, which
contradicts positive measure. So $R^*\le D$. $\square$

*Rank computation.* At a point with simple ring spectra the Jacobian of the power sums has the same rank as that of the
eigenvalues (the power sums are a local diffeomorphism of distinct eigenvalues), and by Hellmann–Feynman
$d\lambda_j={\rm Tr}\bigl(dh\sum_k\rho^{(j)}_{k,k+1}\bigr)$. Since $R^*$ is the maximal rank, the rank at any one point is
a lower bound for it. The obvious invariances (on-site $U(d)$ gauge, $d^2-1$ directions, and telescoping
$B\otimes1-1\otimes B$, $d^2-1$ directions) give $R^*\le d^4-2d^2+2$. `lower_bound.py` finds exactly this value at a
random complex bond for $d=2,\dots,8$ with $\mathcal N\subset\{2,\dots,6\}$ (singular-value gaps of about 13 orders of
magnitude, see `lower_bound.json`), so the tag of the rank is **[numerical]**.

### Corollary (range needed for almost every bond)

With $R_d=d^4-2d^2+2$, $r$ must satisfy $3\cdot4^{r-1}+|\mathcal N|+2\ge R_d$:

| $d$ | $R_d$ | range lower bound | blocking bound $1+\lceil\log_2 d\rceil$ |
|---:|---:|---:|---:|
| 2 | 10 | 2 | 2 |
| 3 | 65 | 4 | 3 |
| 4 | 226 | 5 | 3 |
| 5 | 577 | 5 | 4 |
| 6 | 1226 | 6 | 4 |
| 7 | 2305 | 6 | 4 |
| 8 | 3970 | 7 | 4 |
| 9 | 6401 (not computed) | 7 [heuristic] | 5 |

The bound is about $r\ge\log_4(d^4/3)+1\approx2\log_2d+0.2$: asymptotically twice the blocking bound, and it says that
a range-$r$ qubit chain cannot carry the spectra of generic bonds with more than about $2^{(r-1)/2}\cdot1.3$ states.

## 3. A matching-form lower bound for classical block encodings [proved]

If the legal sector is spanned by computational basis strings with a block isometry $a\mapsto|w_a\rangle$ of length
$\ell$, and the compiled $H_L$ restricted to it equals the parent (generic $h$: every matrix element
$\langle ab|h|a'b'\rangle\ne0$), then some single term must contain, for each pair of words, every position where $w_a$
and $w_{a'}$ differ and every position where $w_b$ and $w_{b'}$ differ, shifted by $\ell$. Indeed a term that misses a
position where $w_a\ne w_{a'}$ has zero matrix element between the two strings, and the sum of terms must produce the
element. Taking pairs that differ at the first and at the last varying position, $r\ge\ell+{\rm spread}(D)\ge
2\lceil\log_2d\rceil$, where $D$ is the set of varying positions (and $\ell\ge{\rm spread}(D)\ge|D|\ge\log_2d$).
This is weaker than Theorem 2 for the generic question, but it is the reason every design of the gated type has
$r\ge\ell+m$.
