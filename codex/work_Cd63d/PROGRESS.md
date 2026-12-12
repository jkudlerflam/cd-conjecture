# Cd63d

Completed (T2). The statement of P and the outcome are in [RESULT.md](RESULT.md). The [proof](PROOF.md) gives an exact space and imaginary time reduction in sections 4 through 8, and the conditional spectrum in section 11. The remaining input is a fermionic torus theorem. There is no unconditional microscopic CFT claim.

## Work record

Read the status entry, the modified bond and matching notes, and the original construction and referee report. Work is confined to this directory and offline.

The finite order remainder is small per cell. This gives no error estimate on the scale of a Casimir term. I am testing an exact imaginary time elimination of the auxiliary states and tracking the spin seam and the finite size filling offsets separately. The latter matter even for the free reference.

The natural free ring variables are the midpoints at the filled edges. Even particle number uses half-integer momenta, odd particle number uses integer momenta. The union of allowed chiral zero modes is an integral even-sum lattice plus one half-integral coset. The distance of M times the vector of signed Fermi angles to this lattice enters at order 1/M. I am formulating a torus partition function statement that retains these offsets.

The proposed elimination uses the local rotation only to second order, then a fixed imaginary time step and a convergent expansion of the excited vertical bonds. The goal is a fermion-only action with retarded interactions and explicit spatial and temporal boundary conditions.

A fixed time step in logical units looks possible. On the long microscopic slab of duration tau/W, events linked by excited vertical lines have integrable relative times. A component that misses both slab boundaries must start by leaving the code. After the second order rotation that event costs O(lambda^3), so even its free time integral is small. Components touching a boundary have a pinned time integral. The remaining expansion is local on the spatial intervals of one transfer step.

For the torus signs I am using one binary parity decoration on each excited vertical link. Each neutral connected history admits a decoration for which every transfer tile is even. Contracting these bits leaves ordinary Grassmann polynomials of the logical fermions, with the two spatial seam signs and the parity projection.

The slab estimate can be done directly in continuous time. I will expand in projected interval events, use one tree of excited time propagators per connected component and another tree for overlaps of their spatial supports. This avoids a microscopic time mesh. With g going to zero and lambda = g^4, the reference on a slab is the projected free transfer at fixed tau. This is a parameter choice for proving smallness. Both couplings are then held fixed as the ring grows.

Checked the gauge on the two-cell source. Up to one common phase the two components are minus the parity of the left cell and the identity. The cross terms give the Jordan-Wigner hopping sign. I will include the calculation and the finite band argument so the microscopic inputs are checkable locally.

Sections 1 through 4 of PROOF.md now cover the physical bond, selector, full Fock signs, all-n delay and splitting argument, and local rotation. I am writing the tree estimates for the long slab. The excited-to-excited interaction is O(lambda) and will be estimated against the clock gap, while the small error in the vacuum block will be estimated against W.

The norm proof for one step is in sections 5 and 6. It bounds the difference from the projected free transfer, including all excited inputs and outputs, in a connected interval expansion. A free factor of tau/W is paid only by a vacuum insertion or by the first vertex of an internal excursion. Next are the cyclic trace, its signs, and the connected logarithm.

Sections 7 and 8 remove the auxiliary labels and establish the torus action in equation (15). The physical trace is the parity sum in (11). All remaining interactions are neutral data polynomials, local in space and discrete imaginary time. Winding terms enter exponentially small changes of the action, retained in the equality. This is the point where a fermionic infrared theorem can start.

Sections 9 through 11 state P only for lattice Grassmann actions and derive its spectral consequences via finite-aspect heat traces. The free calculation gives the Casimir term and the two glued parity cosets. Both the free reference and, conditionally, the selected interacting model have distinct limits of the 1/L coefficient along recurrent cell counts and their successors. The oscillator count is unchanged. I will check this mechanism and the torus signs independently in Python.

The proofs, momentum budgets, scope of the instantaneous route, and offline literature assessment are drafted. Checking the two separate margins at the supplied n = 2 point by a fresh carrier calculation. Testing the spin zero-mode correction by direct free filling and the parity decoration by finite exterior algebra.

Both check scripts pass. The n = 2 calculation uses a fresh determinant quartic at two precisions and gives delta_2 = 0.0053241660292611 and delta_4 = 2.9770754782543e-7. The one-band ring has distinct limits on 6l and 6l+1, and the two-band free tests use a single joint parity projection. The first seam test run passed the contraction checks but failed its coverage assertion on two disconnected spatial components. The assertion demanded odd spatial winding there. With a fixed split, each continued site occurs on both ends of each occupied link, so that case always has even spatial winding. Corrected the coverage expectation and kept the two-component test on two time rows. All three sign enumerations now pass.

Final audit. Added explicit constants for the two tree summations and the marked difference in the connected logarithm. The interaction bound is \(O(g^2)\) for \(\lambda=g^4\) at fixed band parameters and fixed logical time step. Re-ran both Python scripts successfully and checked local links and math delimiters. Literature references are marked for verification. No network operations or changes outside this directory.

