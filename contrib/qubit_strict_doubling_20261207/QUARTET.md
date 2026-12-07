# Can the commensurate quartet produce a period-two liquid on qubits?

**Status.** The symmetric two-valley model gives a concrete candidate for a period-two phase with one massless boson. The two-body calculation below identifies a dilute limit in which the proposed relative-mode stability inequalities have a parametric margin at the level of binary collisions. Thermodynamic vacuum selection, a nonzero microscopic quartet coupling in this limit, and the full many-body matching remain open.

## Microscopic candidate and a path from critical Ising

Use Pauli matrices on each physical qubit, with uniform couplings on a periodic ring,

\[
H_*=\sum_j[J_xX_jX_{j+1}+J_yY_jY_{j+1}
 +D(X_jY_{j+1}-Y_jX_{j+1})+J_z Z_jZ_{j+1}+h_z Z_j].
\]

The collaborators' symmetric reference has \(J_x=-J_y=1/2,\ D=1/160,\ J_z=10,\ h_z=-19.976047251\). Strictly nearest-neighbour paths to this point exist. For instance set \(H(s)=(1-s)H_I+sH_*\), with \(H_I=-\sum_j(X_jX_{j+1}+Z_j)\). At \(s=0\) the critical Ising vacuum is translation invariant with \(c=1/2\). At \(s=1\) the following mechanism predicts \(c=1\) and two translated pure phases under its infrared hypotheses. The interpolation specifies the Hamiltonian at every \(s\). Neither the phases at intermediate \(s\) nor a direct critical transition have been established. [Collaborators' microscopic couplings](../collaborator_notes/qubit_c2/notes_qubit_c2.tex#L45)

With \(V=4J_z,\ \Delta=J_x-J_y,\ \epsilon=\Delta/V\), virtual pair creation generates a hop \(t_2=-\Delta^2/(2V)\). Write \(u=|2D/t_2|\). The leading effective gas has nearest-neighbour exclusion, direct hop \(2iD\), and attractions \(V_2=2t_2,\ V_3=2t_2/3\). Number conservation is approximate in the microscopic chain. For \(0<u<4\) the symmetric dispersion has two minima at \(k_0,\pi-k_0\) up to momentum convention. In a symmetric, valley-balanced liquid the inter-valley pair \(P\) carries momentum \(\pi\). [Leading Hamiltonian and dispersion](../collaborator_notes/qubit_c2/notes_qubit_c2.tex#L76)

In the two-boson description \(P\propto e^{i\sqrt2\theta_c}\). Translation takes \(P\) to \(-P\). A nonzero resonant coupling \(g_4(P^2+\mathrm{h.c.})\) has dimension \(2/K_c\). When relevant, it pins the phase of \(P\), yielding two choices of opposite sign for a staggered pair quadrature. A ring can have translation eigenstates formed from both choices. A finite nonzero order parameter requires a pure thermodynamic phase. If relative backscattering \(\cos(\sqrt8\phi_s)\), of dimension \(2K_s\), stays in the gapless basin and no other vertex pins the relative mode, each vacuum carries \(c=1\). The locking removes one mode from the two-valley liquid. Relative-mode survival supplies the increase over the separate Ising endpoint.

At \(u=1,\ n\simeq0.19\), numerical exponents give \(K_c\simeq1.6\) and \(K_s\simeq1.2\)–\(1.5\) in the leading model. On the qubit chain the inferred quartet dimension is about \(1.27\)–\(1.29\). A calibrated anomalous correlator gives an estimated symmetric-line locking length of roughly \(6{,}200\)–\(16{,}000\) sites across estimators and spin parities. The microscopic open chains reach \(L=512\). These results leave the staggered order and the surviving mode unverified at asymptotic distances. The detuned phase-\(1.53\) candidate has a momentum mismatch and its locking test has a different conclusion. [Measured exponents](../collaborator_notes/qubit_c2/notes_qubit_c2.tex#L166) · [Quartet estimate and scope](../quartet_lock_bound_20261125/README.md#L194)

## A controlled two-body limit and the remaining many-body question

At any fixed \(0<u<4\), the leading gas has a two-body bound state below the opposite-valley threshold. For \(u=1\) its binding energy is \(0.01952653|t_2|\). Thus a dilute expansion about *unbound* atoms at fixed \(u\) already misses a lower threshold. A pair liquid whose relative mode is gapped would lose its remaining boson if the quartet locked. As \(u\to0\), the binding energy is only \(|t_2|u^4/32+o(u^4)\) and the large opposite-valley scattering length is \(16/u^2+O(1)\). This leaves a distinct joint limit. [Exact pair spectrum](../cusp_scattering_20261109/README.md) · [Small-\(u\) binding](../../codex/work_C175/PROOF.md#L64)

**[Derived, two-body]** Work in units \(|t_2|=1\) in the real-hop gauge with minima \(\pm Q,\ \cos Q=-u/4\). For total momentum \(K\), the relative coordinate \(r\ge2\) has hops \(A=2u\cos(K/2)\), \(B=2\cos K\) through distances one and two. The residuals of the first two boundary equations on \(z^r\) form the column

\[
F(z)=(-Az-B-2z^2,\;-Bz-\tfrac23z^3).
\]

For a like-valley pair at \(K=2Q\), \(A=-u^2/2,\ B=-2+u^2/4\). At threshold the closed-channel root is \(z=-e^{-\kappa}\), with \(\cosh\kappa=1+u^2/(8-u^2)\). Inserting \(f(r)=r-a+Cz^r\) in the two boundary equations gives \(C=2/u+O(1)\), \(a=-2/u+O(1)\). The first equation has leading terms \(-4+2uC\); the second gives \(a=-C+O(1)\). For relative momentum \(q\ll u\), expansion of the same boundary determinant in \(q/\kappa\) gives the scattering phase relative to a fermion, \(\delta_{\parallel}\sim2q/u>0\).

For an unlike pair at \(K=0\), take \(\cos p_\pm=-u/4\pm s\) with \(s=\sin q\), so \(p_\pm\) are equienergetic. The incoming, reflected and transmitted columns are \(F(e^{ip_+}),F(e^{ip_-}),F(e^{-ip_+})\). Upon removing a common factor \(-2z\) from each column one obtains \((u+2\cos p,1+z^2/3)\). The magnitude of the determinant of the incoming and transmitted columns after this rescaling is \(\tfrac23|(u/2+2s)\sin2p_+|\). The magnitude of the reflected/transmitted determinant is asymptotic to \(8s/3\) when \(u^2\ll s\ll u\). The reflection flux factor \(\sqrt{\sin p_-/\sin p_+}\) tends to one. Hence

\[
 |r_\perp|\sim\frac{u^2}{16q},\qquad t_\perp\longrightarrow+1
 \quad (u^2\ll q\ll u).
\]

The transmitted sign here uses the ordered-particle boson convention. The closed channel in the like-valley problem is explicitly retained. The [standalone check](check_quartet_scattering.py) evaluates the boundary equations with the Python standard library and checks flux conservation. For \(n=u^{1.3},\ q=\pi n/2,\ u=2^{-18}\), it gives \(\delta_\parallel/(2q/u)=1.00093\), \(|r_\perp|/(u^2/16q)=0.97784\), and \(\arg t_\perp=6.27\times10^{-6}\). Run \(\texttt{python3 -B contrib/qubit_strict_doubling_20261207/check_quartet_scattering.py}\) from the repository root. An optional cross-check used the existing [flux-normalized lattice solver](../../codex/work_C191/scat191.py) at Fermi points satisfying equal single-particle energies.

**[Conditional many-body inference]** Choose \(u^{3/2}\ll n\ll u\). In the independent near-Tonks expansion at density \(n/2\) per valley, a scattering length \(a\) gives \(K=1-an+o(an)\). The negative \(a\) found above supplies a positive shift \(2n/u\). Binary inter-valley backscattering at the Fermi points is of order \(u^2/n=o(n/u)\). Power counting therefore puts the relative-sector sine-Gordon coupling below the BKT separatrix and \(2/K_c<2\) **if** the two-body matching controls the finite-density parameters to \(o(n/u)\). The assumptions include bounds on forward scattering in the medium, higher-body and band-elimination corrections, and stability against lower-energy clustered phases. The absence of a derivative-free local three-fermion contact for two species by the Pauli principle does not bound all induced higher-body terms uniformly as \(u\to0\).

The remaining microscopic issue is a nonzero **connected** quartet coefficient. Two off-resonant pair sources, by themselves, can produce disconnected four-leg responses even in a quadratic model. A symmetry-allowed vertex has no guaranteed nonzero coefficient. At finite \(\epsilon\) one must match the connected coupling and suppress competing sources relative to momentum mismatches, which also shrink with \(u\). Sending \(\epsilon\) to zero first sets the number-changing coupling to zero in the leading effective Hamiltonian. Even conditional on locking for small finite \(\epsilon\), the growing distance needed to observe it places substantial demands on numerics. [Four-leg matching and counterexample](../qubit_detuned_quartet_20261118/README.md#L30) · [Microscopic crossover estimate](../collaborator_notes/qubit_c2/notes_qubit_c2.tex#L199)

OpenAI Codex (GPT-6 family) derived the two-body asymptotics and ran the numerical checks. There was no independent human verification.
