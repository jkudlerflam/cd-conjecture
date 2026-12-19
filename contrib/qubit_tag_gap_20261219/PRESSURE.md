# Low-temperature pressure for overlapping encodings

## Statement

**[Proved]** Impose the [three local hypotheses](README.md) and
assume that the exact restriction to each aligned space on $L=bN$
qubits is the periodic parent Hamiltonian on $N$ sites. Include any
known constant shift in that parent. Let $f(T)$ and $f_{\rm par}(T)$
be the unrestricted qubit and parent free energies per respective
physical site. At all sufficiently small $\kappa$ and $T>0$ there
are constants $a,c,C>0$, independent of both parameters, with
$$
 0\le f_{\rm par}(T)/b-f(T)\le C(\kappa+T)e^{-a/T}.                 \tag{1}
$$
The estimate holds after taking the thermodynamic limit first.
In addition, on all sufficiently long compatible rings with
$L\le e^{a/T}$, the **full** partition functions satisfy
$$
 \left|{Z_L\over Z^{\rm par}_N}-b\right|\le C e^{-c/T}.              \tag{2}
$$
The exponent $a$ can be reduced in both statements. In particular
both conclusions apply to the [seven-state trimer](SEVEN.md) and
the [eight-state wall chain](WALL.md), with $b=5$ and $\kappa=\lambda$.
A fixed rescaling of energy units in their proofs changes the
constants only.

The point of (1) is that a length-independent spectral gap by
itself permits a large density of states above it. Here local
decoding estimates control free energies on lengths exponential
in inverse temperature. This suffices for pressure transfer even
when the encoding has no unique high-energy alignment.

## 1. Local estimates for mixed states

Put $\eta=\kappa+T$ and
$\mathcal F(\rho)=\operatorname{Tr} H\rho-T S(\rho)$ with entropy
in nats. Use the corresponding open Hamiltonian where indicated.
At fixed couplings the two thermodynamic limits exist by finite
range. The local cost inequality, the dimension bound and a product
of low words give $|f(T)|\le C\eta$. Also $f(T)\le f_{\rm par}(T)/b$
by using one aligned space.

We record the changes to the [gap proof](README.md). For a real
diagonal partition $\sum f_i^2=1$ with $k$ outcomes, let $q_i$ and
$\rho_i$ be the probabilities and normalized output states from
$f_i\rho f_i$. The isometry with components $f_i$, followed by
pinching its outcome register, gives
$$
              S(\rho)\le H(q)+\sum_i q_i S(\rho_i).
$$
Hence the weighted sum of the output free energies is bounded above
by the original free energy plus the energy localization error and
$T\log k$. For a fixed-window test costing $O(\eta)$ on a minimizer,
conditioning on a specified outcome of probability bounded below
costs $O(\eta)$ in free energy, since all other outcomes are bounded
below by the minimum. On a state within $O(\eta)$ of the infimum
the same conclusion holds. Tracing out $q$ sites loses at most
$q\log2$ in entropy by subadditivity.

Write $A_m(T)$ for the open minimum, retaining centers at distance
at least $s$ from the ends. Uniformly in length,
$$
                  |A_m(T)-mf(T)|\le C\eta .                       \tag{3}
$$
For the lower bound take record minima of $A_m(T)-mf(T)$ as in
Section 1 of the gap proof. The sum of expected costs on the first
or last $q$ retained centers is bounded by
$A_m(T)-A_{m-q}(T)+q(A\kappa+T\log2)\le C\eta q$ there.
Choose two low cuts near the ends, condition at cost $O(\eta)$
and trim at those cuts. Repeating independent copies of the retained
interval adds entropies exactly and costs $O(\eta)$ per join. The
thermodynamic limit proves the lower bound, including lengths that
are not records. For the upper bound restrict a translation-invariant
Gibbs state on a ring of $Km$ sites to one block of $m$ sites.
The block entropy is at least $1/K$ of the total entropy. Dropping
the fixed number of boundary terms per block costs at most
$C\kappa$ by their lower bounds. Let $K$ increase.

For any normalized ring state put $F=\mathcal F(\rho)-Lf(T)$.
The same exterior comparison as in the gap proof now gives
$$
                 \sum_{j\in I}\langle p_j\rangle
                     \le F+C\eta(|I|+1)                           \tag{4}
$$
on every interval, including the full ring. Use entropy subadditivity
between $I$ and its exterior, bounding the former by $|I|\log 2$.
The open lower bound also gives $F\ge-C\eta$ on all long rings.

## 2. The cost of decoding failures in free energy

On the complement of the legal span,
$$
                           F\ge c_0-C_0 T\log(L+1) .               \tag{5}
$$
To see this, use the same depth functions, three children per interval
and final cover of the circle as in Section 2 of the gap proof.
All partitions there are diagonal and preserve each support event.
The energy localization error extends to mixed states by linearity
and (4). At scale $R$ it is bounded by
$C R^{-2}(F+C'\eta(R+1))$. The entropy charge is at most $T\log 4$
at a binary scale and $T\log 9$ at the final cover.

At the fixed starting length $R_0$ a deep failure costs at least
$1-C\eta(R_0+1)\ge 1/2$. A disagreement branch with two phases on
an overlap costs at least one for large enough $R_0$ and small enough
$\eta$ by (4). Thus a valid next lower bound in the induction is
$$
              {c_{j-1}-C\eta/R-T\log4\over 1+C/R^2}.
$$
The product losses and the $\eta/R$ losses are summable. The
entropy losses add at most $C_0T\log(L+1)$ over the scales and last
cover. This proves (5). In particular choose $a>0$ small enough
that the cost is at least a constant $g>0$ for all long
$L\le 2e^{a/T}$.

## 3. An exponentially long parent trial

Let $n=\lfloor e^{a/T}\rfloor$. The open Gibbs state of length
$n$ has expected total cost $O(\eta)$ near each end, by dropping
a fixed number of sites and using both sides of (3). Condition on
specified low cut phases near both ends and trim at the resulting
word boundaries. Close the retained interval into a ring. The two
phases need not match in the original coordinates. The new seam
joins whole low words and all changed terms cost $O(\eta)$ as
before. Its length $m$ is between $n-C$ and $n$, and
$$
                 -T\log Z_m \le mf(T)+C\eta .
$$
For small parameters this forces $b\mid m$, since otherwise (5)
applies to the entire ring. The trace on the invariant complement
is at most $\exp(-(mf(T)+g)/T)$, so the legal trace is at least
half the total. Since it is at most the sum of the $b$ aligned
traces, one aligned parent Gibbs state has qubit free energy
at most $mf(T)+C'\eta$.

That state is invariant under translation by $b$ sites. By (4),
each fixed neighbourhood has expected cost $O(\eta)$, using the
full-ring bound and periodicity. Condition that a buffer at one
fixed word boundary has zero costs. This event has probability
$1-O(\eta)$, stays in the aligned sector and costs $O(\eta)$ in
free energy. The known phase supplies low words at the cut.
Concatenate arbitrarily many independent copies there. The resulting
ring is in one aligned space, the entropies add, and all seam costs
are $O(\eta)$ per copy by the absolute form bound. Consequently
$$
                 f_{\rm par}(T)/b\le f(T)+ C\eta/m,
$$
which proves (1) with a uniform constant, even if individual parent
matrix entries grow as $\kappa$ decreases.

## 4. Multiplicity on finite rings

For $L=bN$ in the range of (2), the aligned Gibbs minimum satisfies
$$
                  -T\log Z^{\rm par}_N\le L f(T)+C\eta .           \tag{6}
$$
Indeed take a very long aligned Gibbs state on $K L$ qubits,
invariant by whole words. The total expected cost per qubit is
$O(\eta)$ for large $K$, by (4), (1) and convergence of the parent
free energy. Every fixed window thus has expected cost $O(\eta)$
by word periodicity. Restrict to one aligned block of $L$ sites.
As for the upper bound of (3), its open free energy is at most
$L f_{\rm par}(T)/b+C\kappa+o_K(1)$, hence at most
$L f(T)+C'\eta+o_K(1)$ by (1) and the length cutoff.

Test that a fixed number of whole words at both ends are low.
The success probability is $1-O(\eta)$ by using the zero-cost
test in a slightly larger window of the original long state and
the known phase. Pinching costs $O(\eta)$ in energy, applying the
absolute entry bound to the affected open terms in that same long
state. Equation (3) bounds the other branch from below. Condition
on success and close the ring, with the retained low buffers longer
than all seam supports. This costs $O(\eta)$, yielding (6) as
$K\to\infty$.

All aligned projections commute with one another and with $H$.
On an intersection of two distinct ones, every interval of $B$
sites carries a cost by hypothesis 3, since both phases are valid
in its middle. Equation (4) bounds the free energy of each such
intersection below by $Lf(T)+c_1 L$ for long $L$ and small $\eta$.
Thus the trace on the union is bounded above by $b Z^{\rm par}_N$
and below by this quantity minus the sum of at most $\binom b2$
intersection traces. Combine (6), the intersection costs and
(5) on the complement. Taking $C\eta$ smaller than $g/2$ proves
(2). The estimate permits overlaps, so the finite-ring ratio can
approach $b$ from either side.

Any fixed-coupling power law in the parent's free-energy drop
therefore transfers with weight $1/b$ per qubit, including the
coefficient of a putative $T^2$ term. No such power law or infrared
identification is assumed in the proof.

## Verification

Analytic argument by Codex GPT-6, 2026-12-19. The only entropy
cost that grows with the ring length in (5) is the number of scales
times the fixed register cost. All uses of conditioning concern
a bounded number of windows. The finite-ring partition function
estimate uses the thermodynamic comparison, which was proved first
without invoking (6). No independent review.
