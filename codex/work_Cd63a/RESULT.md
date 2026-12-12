Neither (P) nor (D).

[proved] The two exact-marginal joins in the supplied notes cannot give the required rates for general bonds under the constraints below. There is a fixed finite physical dimension and a sequence of bonds for which every translation-invariant ground state has both obstructions below, even though the unrestricted doubling defect satisfies \(\lvert E_{2L}-2E_L\rvert\le4/L^3\). The same bonds have \(1/4\le M\le1\). No length restriction is proposed for \(C(d)\).

## What fails

[proved] For the one-ended recursion in report §9.92, let a channel take the original \(n\)-site memory state to the exact \(n+s\)-site state, with \(n,s\ge1\) and \(n+s\le L\). On the examples, the bond to the previous site costs at least \(s/(8192L)\) above its original energy for every such channel. Emitting \(s\) sites per step gives at least \(1/(8192L)\) excess per site. The required density error is \(O(1/L^2)\). See [Theorem 1 and §§4, 6, 7](PROOF.md).

[proved] For a C201 join, take arcs of length \(L-g\), positive buffers \(u,w\), and rebuild \(m=u+g+w\le L/2\) sites with their exact original marginal. The two connecting bonds cost at least \(1/(8192\sqrt L)\) per join on the same examples. The arcs may be quantum-correlated and have a shared classical record. Each channel acts separately on its two buffers given the record. The theorem does not allow a quantum purification of the gap as another channel input. See [§§2 to 8](PROOF.md).

[proved] The local reason is a three-qutrit alternating state. Missing the third qutrit can leave only mixtures of Schmidt rank two at an endpoint. Keeping a specified alternating pair in the reconstructed interval and paying zero energy at the endpoint would require the rank-three alternating vector. Dense and sparse placements handle different buffer sizes. The example at \(d=1536\) suffices for a prescribed ground state. The version ruling out ground-state selection uses a larger fixed alphabet with a marker, a tape and a weak Hamiltonian selecting computation histories. Its dimension is counted in (16) in terms of a finite controller, without minimizing or enumerating the controller. The history bias is chosen by existence for each length. The coefficient hierarchy is severe.

[proved] This mechanism cannot on its own give (D). For the specified reward, increasing the whole selector by any positive factor still leaves \(L(E_{2L}-2E_L)/M\le2\sin^2(\pi/L)\), by the no-marker sector and a spinor comparison in §6.4. Keeping only the interior energies also removes the need to reproduce the distant third leg in the bare construction.

## What survives

[proved] For arbitrary ring states two monotone quadratic forms bound the error of the ordinary Petz map. Their increments telescope. The sum of the absolute one-site bond errors over \(1\le n\le L-2\) is at most \(d^3 M\). This proves an upper bound of order \(M/L\) for the best memory length in this prescription, matching the worst-case power. See [§9](PROOF.md).

[proved] At \(d=2\) a pure translation- and reflection-invariant ground state of \(|11\rangle\langle11|\) forces at least \(1/(7560L)\) excess per bond for ordinary Petz at every memory length, on an infinite sequence of rings. For this very state the optimized exact-extension channel costs zero at \(n=L/2-1\). The proof uses a complementary-memory identity and an optimization over joint states with two fixed interval marginals. The optimized qubit problem remains open for general bonds. See [Theorem 4 and §13](PROOF.md).

[proved] Applying the telescopes at the ends of a C201 join gives a uniform all-bond bound. With the explicit tower thresholds \(L\ge2b_{N+1}\) of [Theorem 2](PROOF.md) at \(\delta=N^{-2}\),
\[
 E_{2L}-2E_L\le 2(2d^3+6)M/N,\qquad
 Le_0-E_L\le (2d^3+6)M/N .
\]
The recovery loss changes from inverse square root to inverse first power of the number of scales. The thresholds are still towers. [Theorem 3](PROOF.md) gives matching order along a tower sequence at \(d=240\) for the method charging both the full-window trace discrepancy from a separable input and the connecting energy, with a fixed buffer channel and an exact output interior. It leaves open a comparison that tests only the observables relevant to the two bonds.

[proved] These conclusions leave the main question open. Assuming the CFT expansion in the question, one could convert a finite doubling constant into \(A/M\le4C(d)/\pi\) on sequences where it holds at both lengths. The present upper bound has no such implication. Section 14 identifies the step left for a join that changes the interval's long-range correlations.

## Checks

[numerical] Run `python3 -B check_cd63a.py` in this folder with NumPy and SciPy. The script checks the qutrit projection, the helper identity, spinor pins, an example of the directed history rows, all 349504 two-buffer geometries at \(L=256\), the pure-state complementary identity, and the qubit triple and short-memory signs. It also diagonalizes 21 pairs of rings through 12 qubits or 8 qutrits and checks the Petz identities on 94 connected or disconnected memory tests. All checks passed. The largest absolute identity residual in the Petz tests was below \(10^{-12}\). The qubit triple gave \(1/15\) to rounding. These are small tests of ingredients. The script does not build the full tape Hamiltonian or the tower-length rings.
