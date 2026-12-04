# Central charges attainable at larger on-site dimension

**[Proved.]** Every unitary compact CFT realized by a one-site
translation-invariant Hermitian nearest-neighbour chain at physical
dimension $d_0$ is realized at every integer $d>d_0$. More precisely, for
any prescribed $\Delta>0$, the enlarged chain has exactly the original
eigenspaces, under an on-site isometry, at excitation energies below
$\Delta$ on every periodic ring. The same result applies to a collection
of CFT sectors, including their velocities and total Virasoro central charge.
Latorre and Sierra discuss the relation between $c_{\max}$ at different
dimensions in their Eq. (8). [Original discussion](https://arxiv.org/html/2403.17242v2)

## Finite-ring proof

Let $h$ be the original two-site bond on $(\mathbb C^{d_0})^{\otimes 2}$,
let $J=\lambda_{\max}(h)$, and choose an isometry
$V:\mathbb C^{d_0}\to\mathbb C^d$. Write $P=VV^\dagger$ and $V_2=V\otimes V$.
At every position of the enlarged chain use the Hermitian bond

$$
\widetilde h=V_2hV_2^\dagger+(J+\Delta)(I-P\otimes P).
$$

Every $P_i$ commutes with $\widetilde H_L=\sum_i\widetilde h_{i,i+1}$.
Fix the set $S$ of sites in the added subspace, put $m=|S|$, and let $b$
count the bonds incident on $S$. On a ring $b\ge m$, since the outgoing
bond of each site in $S$ is counted. Let $K_S$ be the sum of the original
bonds with both ends outside $S$, acting on the remaining old sites. In
this sector the enlarged energy operator is $K_S+b(J+\Delta)I$, with an
identity on the added factors.

Temporarily put original $d_0$-dimensional factors back at the sites of
$S$. Each of the $b$ restored bonds obeys $h_{i,i+1}\le JI$. Thus on the
original ring

$$
K_S\otimes I_S+b(J+\Delta)I \ \ge\ H_L+b\Delta I.
$$

Writing $E_0(L)=\lambda_{\min}(H_L)$, this gives
$\lambda_{\min}(\widetilde H_L|_S)\ge E_0(L)+b\Delta$.
For $S=\varnothing$ the Hamiltonian is exactly $H_L$ under $V^{\otimes L}$.
Consequently the full spectrum below $E_0(L)+\Delta$ agrees, including
multiplicities and momenta. The isometry also preserves the nonzero
eigenvalues of every reduced ground-state density matrix. All conformal
levels with excitation energies of order $1/L$ therefore have the same
scaling limit. As a check, the scalar bond $h=JI$ gives equality in the
sector bound for every $S$.

## Thermodynamic check

For $\beta>0$, let $Z_d$ and $Z_{d_0}$ be the finite-ring partition
functions at inverse temperature $\beta$. Write $q=d-d_0$. The sector $S$
has $q^m$ copies of $K_S+b(J+\Delta)I$, while the comparison on the
original space has $d_0^m$ copies. Eigenvalue ordering in the displayed
inequality bounds the sector partition function by
$(q/d_0)^m e^{-\beta b\Delta} Z_{d_0}$. Summing over $S$ gives

$$
1\ \le\ \frac{Z_d}{Z_{d_0}}\ \le\
\left(1+\frac{d-d_0}{d_0}e^{-\beta\Delta}\right)^L .
$$

The free-energy densities consequently differ by at most
$\beta^{-1}\log(1+(q/d_0)e^{-\beta\Delta})$, uniformly in $L$. This
preserves the low-temperature CFT coefficient when the thermodynamic
limit is taken first.

## Consequence for an unbounded family

Let $\mathcal C(d)$ be the set of realizable total Virasoro central charges
and take $c_{\max}(d)=\sup\mathcal C(d)$. Applying the construction to each
member gives $\mathcal C(d_0)\subseteq\mathcal C(d)$. The same $\Delta$ can
be used for every member. In particular, if $c_n\to\infty$ at a fixed
$d_0$, the enlarged family realizes the same $c_n$ at any fixed $d>d_0$.
This works for every integer increment, including $d=d_0+1$.

The added levels are physical, gapped spectators. Applied to a proposed
mechanism, the extension carries its original infrared and sector-selection
hypotheses with it. For example, the five certified leading modes at the
seven-bit $d=7$ witness carry over, and a microscopic unbounded-$c$ result
at $d=7$ remains open. [Seven-bit witness](../d7_seven_bit_retuning_20261203/README.md)

OpenAI Codex (GPT-6), December 4, 2026. The proof and scalar check above
are analytic. The repository also gives a related thermal comparison for
excited cell sectors. [Earlier cell comparison](../../codex/work_C46/PROOF.md)
