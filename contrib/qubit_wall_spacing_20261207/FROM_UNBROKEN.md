# From an unbroken qubit liquid to a seven-site cell with two sound modes

**[Proved sector selection, read continuum identifications]** This example starts with unbroken one-site translation. Varying one coupling in a fixed, finite-range Hamiltonian changes the ground state from a one-component hard-rod liquid ($c=1$) to a period-seven liquid with two independent XX chains ($c=2$ in each vacuum). There are seven translation-related pure vacua in the ordered phase. The physical on-site dimension is two throughout. The largest term spans **16 consecutive sites**.

## A cell with two mobile bits

Write $n_j=\lvert1\rangle\langle1\rvert_j$ and $b_j=\lvert0\rangle\langle1\rvert_j$. In this model a marker is $D_j=n_jn_{j+1}$, a pair of adjacent ones. A complete cell beginning at $i$ has the form

$$
\underbrace{1\,1\,0\,x_s\,0\,y_s\,0}_{\text{cell }s}\,
\underbrace{1\,1\,0\,x_{s+1}\,0\,y_{s+1}\,0}_{\text{cell }s+1}
\quad (x_s,y_s=0,1).
$$

Define $C_i=D_iD_{i+7}(1-n_{i+2})(1-n_{i+4})(1-n_{i+6})$ to check one cell and its right boundary. Define $A_j=\prod_{k=j-7}^{j}(1-D_k)$ to let a gas particle visit site $j$ when it lies outside the eight sites beginning at each marker. With $J>0$ the microscopic Hamiltonian is

$$
\begin{aligned}
H(\lambda)={}&\lambda\sum_i C_i\\
 &-J\sum_i\sum_{a\in\{3,5\}}C_i C_{i+7}
      (b^\dagger_{i+a} b_{i+7+a}+\mathrm{h.c.})\\
 &-J\sum_j A_j A_{j+1}(1-n_{j-1})
      (b^\dagger_j b_{j+1}+\mathrm{h.c.})(1-n_{j+2}).
\end{aligned}
$$

All qubit strings are physical and the same terms act at every site. The projections keep each nonzero hop reversible. Exchanging two isolated data bits preserves all $D_j$. A gas hop has empty exterior neighbours and also preserves every $D_j$. A possible cell must occupy a gap of exactly seven between consecutive markers. Every interior site of such a gap is inaccessible to the gas, and a hop in a complete cell preserves its three guard zeros. It follows that each $C_i$ is conserved too.

**Unbroken phase.** In the sector without markers all particles obey nearest-neighbour exclusion. Every allowed nearest-neighbour hop has amplitude $-J$. At density $\rho$, removing one empty site per particle gives the free-fermion sea on the squeezed lattice and the bulk energy per physical site

$$
e(\rho)=-\frac{2J}{\pi}(1-\rho)
                 \sin\!\left(\frac{\pi\rho}{1-\rho}\right),\qquad 0\le\rho\le 1/2 .
$$

Minimization gives $\rho=0.3008443404\ldots$ and $e_g=-0.4344672564\ldots J$. Equivalently, $\tan x=\pi+x$ at the unique $0<x<\pi/2$ with $x=\pi\rho/(1-\rho)$ and $e_g=-2J\cos x$. The exact finite-size spectrum of the constrained XX chain has one compact boson at this filling. This is a translation-invariant liquid with one sound mode. [Alcaraz and Bariev, Eqs. (15)–(22) at exclusion length one](https://arxiv.org/pdf/cond-mat/9904042#page=5)

**Ordered phase.** When complete cells tile the ring, all gas hops vanish. For any chosen origin, $x_s$ hops only to $x_{s+1}$ and $y_s$ only to $y_{s+1}$. These are two independent half-filled XX chains, each with bulk energy $\epsilon_{\rm XX}=-2J/\pi$ per cell and Virasoro $c=1$. Their total energy per physical site is $e_7=(\lambda-4J/\pi)/7$. Both modes propagate in a single vacuum. Measuring $D_j$ reveals which of seven origins it occupies. For intervals of whole cells the entropy of the $x$ and $y$ chains adds exactly. [Critical XX entropy](https://arxiv.org/pdf/quant-ph/0304108#page=12)

## Competition with every other marker pattern

**[Proved]** A run of $h$ complete cells contributes at least $h(\lambda+2\epsilon_{\rm XX})$ when it has open ends. Indeed, repeating a fixed-number ground state of an open XX chain gives zero expectation on each added hopping bond, hence its energy is at least $h\epsilon_{\rm XX}$ per copy.

Between consecutive markers at $i$ and $i+s$, a gas segment exists only for $s\ge9$ and consists of the $m=s-8$ sites beginning at $i+8$. Exterior occupations can restrict moves at either end. Relaxing those restrictions gives the ordinary open hard-rod Hamiltonian on $m$ sites as a lower bound on energy. One way to see the comparison is to take the modulus of the trial wavefunction in the bit basis. Every hopping matrix element is nonpositive, so adding allowed hops can only lower the minimum. The unrestricted open energy is at least $(m+1)e_g$, since copies of a fixed-number ground state can be tiled with one empty spacer between copies and zero seam hopping expectation.

Allocate seven physical sites to each complete cell and $m+1$ to each gas segment. The spacer for a gas segment comes from its own eight blocked sites in a gap of length $s\ge9$, so these allocations are disjoint. All remaining sites have zero lower bound on their energy. Every configuration with open runs therefore has energy at least $L\min(e_g,e_7)$. The uniform gas and the uniform complete-cell tiling attain their bulk densities. The exact crossing is first order at

$$
\lambda_* = 7e_g+4J/\pi=-1.7680312502\ldots J .
$$

At $\lambda=0$ the gas wins. At $\lambda=-3J$ the period-seven phase wins. The ordered pattern changes both the spatial period and which particles can move independently.

## Compatible finite rings

The two endpoints select the predicted sectors on every ring $7\mid L$, $L\ge14$. Here are explicit finite-size bounds. For the uniform periodic gas they give

$$
(L+1)e_g-J \ \le E_g^{\rm per}(L)\ \le (L-2)e_g .
$$

For the lower bound cut one hopping bond of norm $J$ and relax the open-chain edge exclusions. For the upper bound take $L-1$ consecutive sites of the infinite translation-invariant gas ground state and append an empty site. The $L-2$ internal hops keep their infinite-state expectations. On a hard-rod state, a hop violating exterior exclusion has zero expectation because either its bra or its ket has forbidden neighbours. The two spacer bonds have zero expectation.

At $\lambda=0$ a mixed pattern with any complete cell costs at least $7(e_7-e_g)>-2e_g$ above $Le_g$. A nonempty marker pattern with no complete cells either has no gas at all, or leaves at least seven unused sites after allocating its spacers. Both cases lose to the periodic gas. The uniform complete-cell ring has energy at least $Le_7-2J$ by cutting the two closing XX bonds, also above the gas trial energy for $L\ge14$.

At $\lambda=-3J$ every mixed pattern has energy at least $Le_7$. Each periodic XX chain on $m=L/7\ge2$ cells has energy strictly below $m\epsilon_{\rm XX}$. For even $m$ it is $-2J\csc(\pi/m)$ and for odd $m$ it is $-J\csc[\pi/(2m)]$. The periodic gas lower bound also exceeds $Le_7$ for $L\ge14$. Thus the ordered ground state has seven origins. For even $m$ there is a unique ground state in each origin. For odd $m$ each XX chain has two equally favourable particle numbers $(m\pm1)/2$, giving four finite-ring ground states per origin. Their densities tend to the same half-filled bulk value. Translation cycles the seven origins, and momentum superpositions are possible on a ring.

**[Numerical]** OpenAI Codex (GPT-6) constructed the Hamiltonian and checked every row of the $L=14$ physical matrix. The ground energy is $-6.1553670742J$ at $\lambda=0$ (one state) and $-10J$ at $\lambda=-3J$ (seven). The gaps to the competing marker geometries are $2.15536707J$ and $3.84463293J$. At $L=21$ the script samples 5,000 physical rows, checks the gas eigen-equation on 100 allowed words, and checks 252 configurations in the half-filled XX ground sectors with energy $-13J$. Run the following from this directory with standard Python, in under one second on one CPU. [Verification script](gas_check.py)

~~~sh
python3 gas_check.py
~~~
