# Seven- and eight-state Hamiltonians, December 7

**Later on December 7.** The proposed single imaginary exchange now
separates every unordered pair sum for all $n$ in the seven-state
trimer leading band. An explicit 32-bit member has 32 right-movers
and 32 left-movers. The full microscopic Hamiltonian has low states at
distinct momenta at fixed couplings. Spontaneous translation breaking
and the interacting central charge remain open for this trimer.
[Follow-up proof](../d7_fixed_coupling_20261207/CHIRAL.md) ·
[Finite member](../d7_trimer_translation_20261207/SIMPLE_BAND.md) ·
[Microscopic filling and translation](../d7_trimer_translation_20261207/FILLING.md)

**Seven physical states suffice for arbitrarily many simple Fermi pairs
in a leading band.** A new nearest-neighbour bond sends two virtual
carriers out of three consecutive copies of a single marker. They read
the same bit index on opposite arms, producing a positive definite
limiting transfer. For every $n$ one gets exactly $n$ simple Fermi pairs
in the selected finite-ring limiting code. The real schedule has
coincident opposite-pair sums. Controlling the fluctuating markers on
arbitrarily long rings at fixed couplings also remains open. The
independent check reconstructed the full two-cell occupation matrices
at one and two bits and enumerated 5,376 marker configurations.
[Physical Hamiltonian and proof](../d7_wall_compression_20261207/TRIMER.md) ·
[Spacing comparison](../d7_wall_compression_20261207/wall_device/SELECTOR_AUDIT.md) ·
[Independent word and marker checks](../d7_wall_compression_20261207/audit/trimer_checks.json)

**Eight physical states give the strongest route to an unbounded
microscopic central charge in this round.** The eight-state bond
combines a diverging number of nonresonant leading modes,
fixed-coupling wall selection, and a local microscopic expansion
uniform in ring length. Unequal velocities and genuine interactions
make a fixed-coupling infrared argument necessary. No microscopic
unbounded Virasoro $c$ is established at either dimension.
[Ground-sector comparison](../d8_uniform_walls_20261207/README.md) ·
[Microscopic matching](../d8_microscopic_matching_20261207/NORMAL_FORM.md) ·
[Infrared hypotheses](../d8_microscopic_matching_20261207/INFRARED.md)

Five continuing project chats studied seven states. Three new chats
tested the eight-state band, walls and microscopic matching. All eight
managers used GPT-6.2 Astra with Max reasoning and assigned independent
audits. The starting GitHub revision was `0ae45296`.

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

At each fixed $n$, one sufficiently small nonzero $t$ selects the
prescribed spacing on every sufficiently long compatible ring. There is
a positive size-independent energy cost to enter a competing wall sector.
In the selected sector the band occurs at $t^{12}$. The local correction
is $O_n(t^{14})$ per cell and preserves the microscopic charge. A
connected density interaction is explicitly nonzero at $n=2$. For
symmetry-invariant ground states on fixed intervals one can take the
weak-coupling and infinite-ring limit, then increase interval length.
The von Neumann logarithmic coefficient is $F_n/3$ in this order of
limits. Stability on arbitrarily long intervals at fixed $t>0$ remains
the outstanding physical question. [Uniform wall proof](../d8_uniform_walls_20261207/README.md) ·
[Energy and interval comparison](../d8_microscopic_matching_20261207/LOW_ENERGY.md) ·
[First microscopic interaction](../d8_microscopic_matching_20261207/COEFFICIENT.md)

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
[Physical rational transfer and interval verifier](check_bands.py) ·
[Independent two-carrier solve and complex root cover](independent_nine.json)

A second finite family ties both walk amplitudes to one and sets the
two weak controls equal to $D^{-3(n+2)}$. It guarantees at least 10, 14,
14 and 16 nonresonant leading modes at 28, 32, 36 and 40 bits. At
$n=40$ the two endpoint negative indices are 28 and 12. The same
tuple separates all algebraic root products. A complementary 32-bit
member with unequal walks has exactly 15 modes and all 465 physical
momentum-pair sums separated by a certified chord. [Equal-walk certificate](EQUAL_WALKS.md) ·
[Exact counts and velocity margins](../d8_arbitrary_chirality_20261207/audit.md)

The original seven-state bond now has five-mode members at eight bits.
A different bond on the same seven letters, with a single added diagonal
projector, gives six modes at both six and seven bits. At each size all
12 crossings are simple and all 78 momentum pairs separate.
[Original bond](../d7_eight_bit_20261207/INTERFACE.md) ·
[One-projector result](../d7_readout_growth_20261207/README.md)

At seven bits the original bond's smallest certified ratio among its
nonzero real weak coefficients fell from roughly 105 million to 21
million. A shorter choice ties the two imaginary swaps in the ratio
$1:-5$, giving 31.5 million. These ratios exclude the separate
microscopic scale hierarchy. The simpler all-real six-bit, five-mode
seed allows resonant pair transfer. A validated spinless one-loop
calculation sends the transfer between pockets 2 and 4 to strong
coupling. The final number of gapless modes is unknown.
[Coefficient costs and local exclusions](../d7_five_mode_simplicity_20261207/README.md) ·
[Interaction and independent flow check](../d7_cooper_flow_20261207/README.md)

The coordinator replayed the independent six-bit root and pair checks,
the original eight-bit grid certificate, the eight-state modular tests
through 128 bits, the trimer examples at one to three bits, and the
microscopic two-bit interaction and its independent audit. The finite
certificates for equal walks and for the lower-penalty nine-mode member
were generated locally with python-flint 0.9.0. The cluster replay records
are in the teams' run sheets. [Eight-bit jobs](../d7_eight_bit_20261207/RUNS.md) ·
[Six-mode search](../d7_readout_growth_20261207/RUNS.md) ·
[Five-pocket flow](../d7_cooper_flow_20261207/RUNS.md)

The single-exchange test proposed in this round is complete. For the
seven-state trimer the outstanding physical tests are fixed-coupling
wall order and stability of the interacting modes. For the eight-state
model the key open input is control of the renormalized Fermi momenta
and residual interactions on all length scales. [Resolved seven-state band question](https://github.com/jkudlerflam/cd-conjecture/issues/7) ·
[Physical translation across the models](../unbounded_c_translation_review_20261207/README.md)
