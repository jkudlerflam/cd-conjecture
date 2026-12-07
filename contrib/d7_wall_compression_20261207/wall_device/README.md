# A two-site port and the energy of three-site walls

**[Proved, checked.]** The seven-state trimer can select a run of three $W$ letters followed by any prescribed $n\ge1$ data sites at scalar order on sufficiently long compatible finite rings. Its required chemical potential is explicit. The proof covers mixtures of run and gap lengths, including the one-site express interval associated with a longer run. This selection concerns the leading band; thermodynamic matching to a unitary compact CFT with microscopic unbounded Virasoro $c$ remains open. [Selector audit](SELECTOR_AUDIT.md) · [Team interface](../INTERFACE.md)

An exact bounded tensor-product wall with freely available six-state bulk flanks instead forces every physical marker position to be conserved. For the unchanged literal bulk entries, this includes walls entangled across several sites. [Exact hypotheses and proof](RECTANGULAR_WALL.md)

## Two failed dimer ports

Start with the eight-state signed data/express walks, the $Ws\leftrightarrow WX_s$ boundary switch and the conversion $A1\leftrightarrow B0$. In the first seven-state test the quiet wall is $WW$ and $q=B$ or $X_B$. The left wall transitions are $0W\leftrightarrow X_A q$ and $X_BW\leftrightarrow0q$, the latter with a minus sign. The right transitions are $W0\leftrightarrow qA$ and $WB\leftrightarrow q0$. The bridge exchanges $Wq\leftrightarrow qW$. Three gates do give the opposite signed words $X_A WW B$ and $X_B WW A$ starting from $0WW0$. At the same time the compulsory zero walks give the four-arrow split

$$
00WW\;\to\;0X_AqW\;\to\;X_A0qW\;\to\;X_Aq0W\;\to\;0W0W .
$$

On the all-zero background the energy $E(k)$ of a single $W$ run, relative to the same-length unmarked ring, is affine in $k\ge1$ for every one-site-invariant diagonal nearest-neighbour penalty. The terms count $k-1$ internal bonds, the two boundary bonds and the removed zero bonds. Therefore $E(1)+E(3)=2E(2)$. Both a singleton and a triplet can be reached from $00WW00$ by unique four-arrow paths, for both choices of $q$. This rules out a positive classical gap to both connected defects. The independent auditor's [word enumeration](../audit/) includes the six-step return translating an intact dimer through intermediate states containing two heads.

The second dimer test conserves $2N_W+N_{\rm head}$. It uses the single signed source $0W\leftrightarrow X_A B-X_B A$, the ordinary bridge $sW\leftrightarrow Ws$ and a penalty $U$ on $sW$. A source on the outer $0WW$ requires exactly one bridge to reach low energy in one step, placing one head on each side of the surviving marker. From a quiet dimer the equal-mask projected hopping has aligned conversion indices. There is an additional scalar-order off-diagonal return

$$
00WW\;\to\;0X_A B W\;\to\;X_A0 B W\;\to\;X_A B0W\;\to\;0W0W .
$$

The first two intermediate words incur $U$, whereas the third is unpenalized. Both orientations have the same product sign. In an expansion in the ordinary and express walks the coefficient of this path has size $\lambda^2 w/[(U+2a+D)^2(2a+D)]$ per orientation. At $g=0$ a singleton can emit two adjacent heads without a wall penalty. Its order-$\lambda^2$ energy lowering competes with the intended scalar on a dimer, which is only order $\lambda^2/U$. An isolated singleton/triplet substitution preserves both the total number of markers and the number of runs relative to two dimers. At scalar order a marker chemical potential and a diagonal run cost give these layouts exactly the same contribution. A new order-$U$ penalty on the virtual words would change this comparison and require a fresh reduction. In the trimer every physical source creates an adjacent pair of heads and *all* such pairs pay $U$.

## Reproduction and review

OpenAI Codex GPT-6.2 Astra Max supplied the word-level dimer design, the exact rectangular-wall obstruction and the trimer selector calculation. A separately launched GPT-6.2 Astra Max auditor reproduced the dimer path lengths and challenged the rectangular-wall proof. The manager independently derived the trimer reduction and the defect accounting. No human review is recorded. [Independent evidence](../audit/) · [Eight-state comparison](../../d8_wall_band_20261204/DERIVATION.md)

From the repository root the following standard-library check takes under a second. It uses rational arithmetic for sufficient selector scales and assembles the complete bidirectional dimer rules for the shortest-path checks. [Checker](check_device.py) · [Saved results](checks.json)

```sh
python3 contrib/d7_wall_compression_20261207/wall_device/check_device.py
```
