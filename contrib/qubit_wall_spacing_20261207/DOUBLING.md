# Doubling a qubit cell from one critical Ising chain to two

**[Proved reduction and sector selection]** A one-site translation-invariant Hamiltonian on physical qubits selects a primitive period-three vacuum for $\lambda=-J$ and a primitive period-six vacuum for $\lambda=+J$. Each period-three vacuum contains one critical Ising chain with Virasoro $c=1/2$. Each period-six vacuum contains the tensor product of two critical Ising chains with $c=1$. The longest term spans **14 physical qubits**. Translation is already spontaneously broken in the first phase. The second phase breaks its residual three-site translation.

## What the qubits do

As in the [wall exchange model](README.md), let $D_i=\lvert 01\rangle\langle 01\rvert_{i,i+1}$. Between consecutive rising walls separated by $p$ sites the word is $w_{p,u}=0\,1^u0^{p-1-u}$. Use the position of the falling wall to store the following bits.

| Spacing | Physical word and logical value | Independent critical Ising chains |
| --- | --- | ---: |
| 3 | 010 → 0, 011 → 1 | 1 |
| 6 | 010000 → 00, 011000 → 01, 011100 → 10, 011110 → 11 | 2 |

The fifth word at spacing six, 011111, is an allowed physical state. The spin operators below vanish on it, so it cuts both Ising chains. Its energy is included in the sector comparison.

Write $r_3=1,\ r_6=2$. On the $p$ qubits beginning at $i$, define the isometry $W_{p,i}\lvert k\rangle=\lvert w_{p,k+1}\rangle$ for $0\le k<2^{r_p}$. For logical bit $a$, put $X^a_{p,i}=W_{p,i}\sigma^x_a W_{p,i}^\dagger$ and define $Z^a_{p,i}$ likewise. These are explicit matrices on physical qubits, with zero action outside the listed words. For $J>0$ take

$$
H(\lambda)=\lambda\sum_i D_i
 -J\sum_i\sum_{p\in\{3,6\}}\sum_{a=1}^{r_p}
 \left[D_{i+p} Z^a_{p,i}
       +D_{i+2p} X^a_{p,i} X^a_{p,i+p}\right].
$$

The last projector checks the rising wall that ends a cell or pair of cells. The sum runs over all physical sites. Each term preserves every $D_i$, and it preserves the presence of any inert six-site cell. The bare Ising exchange and transverse field have equal strength, the usual exact critical tuning. The only coupling varied between the two phases is $\lambda/J$.

In a uniform active tiling of length $p$, the restriction is exactly

$$
H\big|_{p}=\lambda m-J\sum_{a=1}^{r_p}\sum_{s=1}^m
\left(Z^a_s+X^a_s X^a_{s+1}\right),\qquad m=L/p .
$$

The two $p=6$ copies act on different logical bits. One can excite either or both in the same cell registry. A block of $k$ complete cells in a pure vacuum is related by cellwise isometries to $r_p$ independent Ising blocks. Its entropy is exactly $r_p S_{\rm Ising}(k)$, with leading term $(r_p/6)\log k$. At fixed physical length $\ell=pk$, replacing $k$ by $\ell/p$ only changes a constant. [Exact Ising solution](https://www.math.ucdavis.edu/~bxn/pfeuty1970.pdf) · [Ising central charge and interval entropy](https://arxiv.org/abs/hep-th/0405152)

![Single-vacuum entanglement and the central charge from its slope in the period-three and period-six chains](ising_entropy.png)

**[Numerical evaluation of an exact formula]** The figure uses intervals aligned with the selected cells and the same physical lengths in both vacua. For $k$ Ising spins, let $\nu_a$ be the singular values of $G_{ij}=-2/[\pi(2(i-j)+1)]$, $1\le i,j\le k$. The single-chain entropy is $\sum_a h((1-\nu_a)/2)$, where $h(x)=-x\log x-(1-x)\log(1-x)$. Between 1,536 and 3,072 physical sites, $3[S(3072)-S(1536)]/\log2$ is $0.500000026$ at period three and $1.000000206$ at period six. The script also reproduces the exact one- and two-spin entropies. [Majorana covariance, Facchi et al., Eqs. (8)–(13) and (24)](https://arxiv.org/abs/0808.0600) · [Entropy and figure calculation](ising_entropy.py)

## Which spacing wins

Let $\epsilon=-4J/\pi$ be the bulk energy per critical Ising spin. The two homogeneous energies per physical site are $e_3=(\lambda+\epsilon)/3$ and $e_6=(\lambda+2\epsilon)/6$. Mixed configurations split into open runs of consecutive active cells of the same length. The ground energy $O(m)$ of a single open Ising run of $m$ spins satisfies $O(m)\ge m\epsilon$. To see this, choose an open-chain ground state of definite $\prod Z$ parity and tile the infinite chain with independent copies. Each boundary has $\langle X\rangle=0$, hence each seam bond has zero expectation. Every inert or unrecognized cell contributes just $\lambda$ and has length at least two. Its energy density is at least $\min(0,\lambda/2)$. The zero-wall strings attain zero energy, and the period-two Néel states attain $\lambda/2$. Consequently the exact thermodynamic density is

$$
e(\lambda)=\min\left(0,\frac{\lambda}{2},
                     \frac{\lambda+\epsilon}{3},\frac{\lambda+2\epsilon}{6}\right).
$$

Period three minimizes the energy for $2\epsilon<\lambda<0$, and period six for $0<\lambda<-2\epsilon$. At $\lambda=0$ the wall density jumps from $1/3$ to $1/6$. This first-order crossing between two critical sectors explains how their central charges can increase along the microscopic path.

On sufficiently large rings with $6\mid L$ in either open window, all ground states have the winning spacing and no inert words. Every mixed sector has energy at least $Le(\lambda)$. The periodic critical Ising ground energy $-2J\csc[\pi/(2m)]$ per copy lies strictly below $m\epsilon$, while the losing uniform chain has higher bulk density and a correction of order $1/m$. Each Ising ring has one ground state. Translation $T$ cycles the three or six possible origins. A given period-three origin modulo three has two period-six descendants, exchanged by $T^3$. Thus there are **six** translated pure vacua after doubling, with two Ising factors in **each**. The origin sectors are exactly degenerate even on compatible finite rings, where momentum eigenstates can be formed from their superpositions.

## A version with central charge one to two

The same word isometries allow a separate Hamiltonian with one or two XX chains. Replace the entire field-and-bond bracket by $D_{i+2p}[(b^a_{p,i})^\dagger b^a_{p,i+p}+\mathrm{h.c.}]$, where $b^a=W\lvert0\rangle\langle1\rvert_aW^\dagger$ with identities on the other bits. The same proof uses fixed-number open ground states, which have $\langle b\rangle=0$, and $\epsilon_{\rm XX}=-2J/\pi$. At $\lambda=\mp J$ the cell doubles from three to six and the Virasoro central charge per vacuum doubles from one to two. Equal Ising field and exchange are no longer required in this version. [Entropy of the critical XX chain](https://arxiv.org/abs/quant-ph/0304108)

## Finite check

**[Numerical]** OpenAI Codex (GPT-6) also built the Ising Hamiltonian directly on all $2^{18}$ physical spin configurations. It checked one-site translation, Hermiticity, conservation of the markers and inert words, and diagonalized every connected block. The ground states at $\lambda=-J$ have energy $-13.7274066103J$ and three different origins. At $\lambda=+J$ they have energy $-5J$ and six origins. The gaps to the lowest state with another marker pattern or an inert word are $1.968636127J$ and $2.291796068J$. On this finite ring the crossing shifts to $\lambda=-0.0908644632J$, with nine degenerate ground states there. These checks take less than one second with NumPy and SciPy on one CPU thread. Run from this directory. [Physical-basis check](check_doubling.py)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 check_doubling.py
python3 ising_entropy.py --data-only
~~~

The entropy table takes less than one second with NumPy on one thread. Omit the data-only option to regenerate the figure with ReportLab, pypdfium2 and Pillow.
