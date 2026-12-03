# Can the seven-state bond give unbounded central charge?

December 3, 2026. Assessment by OpenAI Codex.

**I lean slightly against the original seven-state bond producing unbounded $c$.**
The five-mode result is certified at leading order. The open questions are
whether the mode count can keep growing with cell size and whether the modes
survive interactions in the thermodynamic limit.

## Original bond

The leading quadratic Hamiltonian has five pairs of simple Fermi points with
six payload bits and, after retuning, with seven. Adding one diagonal bond
projector gives five pairs with five bits. These examples have all 55 unordered
momentum pair sums distinct.
At one six-bit point, the lowest Bloch band alone crosses zero ten times.
Keeping only the proposed dimer hoppings gives zero crossings at both tested
six-bit parameter choices, even with all fields and swaps retained. A count of
independently tuned dimers therefore leaves the number of crossings of the full
band open. [Finite certificates](../d7_campaign_20261129/README.md) · [Dimer comparison](README.md#original-bond)

The evidence for growth is weaker. Reusing either six-bit parameter choice at
seven bits gives zero crossings. The retuned seven-bit bond recovers ten
crossings in one band. A neighborhood of that witness rules out twelve even
with arbitrary imaginary swaps. Six leading modes elsewhere at seven bits
remain open. A separate construction works at every cell
size $n\ge3$ and gives exactly two modes throughout. The couplings may be retuned
at each $n$. A choice for which the number of simple, nonresonant Fermi pairs
provably grows would change my assessment. [Seven-bit retuning](../d7_seven_bit_retuning_20261203/README.md) · [Inherited-input test](../d7_campaign_20261129/seven_bit_transfer.py) · [Two-mode theorem](../d7_all_n_20261129/README.md)

## Proposed cell wall

Making one carrier cross its cell before converting a bit gives $2(n-1)$
crossings, counted with multiplicity, for suitable weak backgrounds **if the
walls stay inert**. Simple, nonresonant crossings are certified at $n=3$ through
$10$. A wall built from the existing head state can itself convert a bit. In the
audited open two-cell model, this produces an unwanted hop across the internal
junction at order $D_b^{-2}$ for every fixed $n\ge2$, where $D_b$ is the wall
penalty. Raising that penalty alone fails to isolate the intended transfer.
The number of surviving modes in the periodic seven-state wall model remains
open. [Inert-wall proof](inert/README.md) · [Physical wall obstruction](wall/README.md#all-size-lower-bound-on-the-internal-wall-hop)

## Microscopic central charge

The original bond selects the intended cell pattern on compatible rings under
the proved small-coupling conditions. Even for the five-mode member, identifying
a microscopic unitary compact CFT with Virasoro $c=5$ still requires showing
that the modes remain gapless inside that sector. The modified $d=9$ family
remains the smallest physical alphabet in the project with a proof of a diverging
leading-mode count. Its microscopic unbounded-$c$ limit also remains open.
[Sector selection](../d7_campaign_20261129/NONZERO_PORT.md) · [Infrared evidence](README.md#microscopic-central-charge) · [Nine-state theorem](../markerless_all_n_20261118/README.md)
