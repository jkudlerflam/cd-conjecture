# Seven- and eight-state Hamiltonians, December 7

Five continuing project chats are working on the seven-state bond. Three new
chats are testing independent hypotheses of the eight-state construction.
All eight managers were dispatched with GPT-6.2 Astra and Max reasoning.
Each team has an independent auditor. The starting GitHub revision was
`0ae45296`.

At dispatch the seven-state record was five nonresonant leading modes at
seven payload bits. The December 4 eight-state proof gives a diverging
number of simple Fermi pairs in its prescribed periodic wall sector.
Nine modes at eleven bits have 171 distinct momentum-pair sums.
The physical on-site dimensions include walls and express states.
[Seven-bit certificate](../d7_seven_bit_retuning_20261203/README.md) ·
[Eight-state theorem and its remaining hypotheses](../d8_wall_band_20261204/README.md)

| Team | December 7 assignment | Chat ID |
|---|---|---|
| A | Retune the original seven-state bond at seven and eight bits, targeting a sixth pair. | `01a22488-5fd9-74f3-8795-02ff66ebf9a1` |
| B | Test whether an invariant seven-state wall and carrier rule can retain the growing eight-state transfer. | `01a22488-7cec-7f02-8f79-0452124a9efc` |
| C | Extend the single diagonal WR1 readout to six or seven bits. | `01a22488-87d2-7fc2-a5c7-c798d075bacb` |
| D | Calculate forward scattering and weak-coupling flow of the reciprocal five-mode example. | `01a22488-9e2a-7c71-8de5-5277844d3678` |
| E | Simplify the seven-bit five-mode point and measure the required coefficient precision. | `01a22488-aa25-78d2-b776-ed6975d3a937` |
| F | Test pair-sum nonresonance on an unbounded sequence of eight-state bands. | `01a25266-db0d-7102-a9da-a10861ae093c` |
| G | Seek a ring-length-independent comparison that selects the eight-state wall spacing at fixed couplings. | `01a25266-c360-7d11-b1fd-f1629dddf175` |
| H | Match the eight-state microscopic Hamiltonian to a logical interaction uniformly in ring length and identify the remaining infrared input. | `01a25273-a9a4-7391-b8d2-7da88966fa77` |

The eight-state band now has a simultaneous theorem. At each size the
physical field and imaginary exchange can be chosen in the fixed ratio
$\chi/u=\pi/3$ so that all unordered momentum pairs are nonresonant and
$\liminf F_n/n\ge0.4780724542\ldots$, where $F_n$ counts right-movers.
The proof first rules out an identically vanishing discriminant, then
chooses the field in the small-field region that guarantees actual
crossings. The field magnitude, carrier controls and angular margins
can depend on the cell size. [All-size proof](../d8_arbitrary_chirality_20261207/analytic.md)

The eight-state scalar wall comparison admits an express penalty $D=8M$ for
every target interval of $M$ bulk sites. This includes equal ordinary
and express walks. At eleven bits the sufficient inequality already
holds at $D=41$ for walk $1/2$. The band has its own dependence on the
penalty. [Proof and direct junction checks](SCALAR_COST.md)

At eleven bits, nine modes and all 171 distinct pair sums persist when
the express penalty drops from $2^{30}$ to $2^{14}$. The transfer
entry $|T_{00}|$ rises from $5.1\times10^{-240}$ to
$8.6\times10^{-115}$ in $\lambda^2g^2$ units. With both walks equal to
one, $D=64$ gives five modes and $D=4096$ gives seven in the same
eleven-bit cell. The weak field and current have equal amplitude in
all three examples. Their absolute scales and the smallest velocities
remain small. [Coefficients, velocities and pair margins](bands.json) ·
[Physical rational transfer and interval verifier](check_bands.py)

The original seven-state bond now has five-mode members at eight bits.
A different bond on the same seven letters, with a single added diagonal
projector, gives six modes at both six and seven bits. At each size all
12 crossings are simple and all 78 momentum pairs separate.
[Original bond](../d7_eight_bit_20261207/INTERFACE.md) ·
[One-projector result](../d7_readout_growth_20261207/README.md)

The microscopic interacting Virasoro central charge is open for both
families. Reproducible results and the completed GitHub checkpoints will be
recorded here as they arrive.
