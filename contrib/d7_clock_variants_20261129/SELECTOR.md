# Which frozen length patterns compete when the ports and RL swap are on

November 29, 2026. **[Proved for the stated finite compatible rings,
independently checked.]** The new physical RL exchange crosses frozen
boundaries and preserves the microscopic charge. This permits the same
variational replacement used in the campaign selector with a changed
cut cost. We give the changed hypotheses, including a biased neutral
clock and a fixed positive active endpoint shift. Within the winning
pattern, active heads and payload interactions remain in the Hamiltonian.
[Original seven-state selector](../d7_campaign_20261129/NONZERO_PORT.md)

Use the [literal bond](PHYSICAL_BOND.md) with K≥0 and real overall λ,g.
Let b=n+1 be the target cell length. One allowed bit-independent W clock
is the flat unit walk. A second uses 0<q_W≤1/4 and the physical left
endpoint bias b₀=1 alone. A shared active bias b_A≥0 is allowed in
either case. Bound all weak onsite fields and internal swaps by
ε per physical site. For instance one may add the maximum absolute
weak onsite energy across the seven projectors and
max(|t_LL|,|t_RR|). The uniform Q/2 field has norm |h_Q| per site.
Each such background has zero expectation in an isolated all-zero
W-clock trial. A weak local diagonal that kills this trial and is
nonzero only inside a live cell can also be included in ε.

With backgrounds and intercell couplings off, let the excess of an
isolated wrong cell of length b′ above b′ times the target density e*
be F. It suffices to prove

    F ≥ σ,     F ≥ b′ γ,      σ,γ>0.

For the flat unit W walk set a_b=2[1−cos(π/(b+1))],
d_b=(b+1)a_b−b a_(b+1) and

    ν=2−(d_(b−1)+d_b)/2,          e*=(ν−2+a_b)/b,
    σ=(a_(b−1)−2a_b+a_(b+1))/2,  γ=σ/(b+1).

Convexity in the length gives both excess bounds for all other lengths
and for headless intervals, as in the original comparison. The charged
walk after the parity gauge has energy −2w cos(π/(b′+1)) before Δ.
The new conversion has norm at most |g|(|r|+|l|), the sum of the norms
of two literal matchings. Therefore w≤1 and Δ>|g|(|r|+|l|) suffice for
the same bare W lower bound, including both rungs.

For the left-biased W clock write e_W(m)=−1−q_W²+E_m for m bits. The
path bidiagonal factorization in the
[nine-state clock calculation](../markerless_all_n_20261118/DERIVATION.md)
applies to the identical tridiagonal W matrix, including m=0. In
particular (1−q_W²)² q_W^(2m+2)≤E_m≤q_W^(2m+2), hence
E_(m+1)/E_m≤r₀=q_W²/(1−q_W²)²≤16/225. Choose

    ν=1+q_W²−(n+2)E_n,  e*=−E_n,  σ=E_(n+1),  γ=σ/(n+2).

The bare W excess is E_m+(m−n−1)E_n. For m<n this is at least
[r₀^(−(n−m))−(n−m+1)]E_n≥E_n. At m=n+1 it is σ. For m≥n+2 it is at
least (m−n−1)E_n. Dividing each bound by m+1 gives the required density
bound, using E_n/(n+3)≥σ/(n+2) for the last range. A headless length
b′ costs at least b′ E_n. If Δ−2w−|g|(|r|+|l|)≥−1, the bare active
cell energy is at least the W energy because e_W(m)≤−1 for every m.
The optional nonnegative active bias only raises this lower bound.
Endpoint biases are one-cell terms in each frozen pattern, including
when the physical projector overlaps a boundary. Their values there
are fixed by the neighbouring site's orientation class.

Suppose ε<γ. Every isolated wrong cell, with the weak internal terms
restored, costs at least σ(1−ε/γ) above b′ e*. On a ring of length M b,
cut every intercell term touching such a cell. For r_wrong wrong cells
the lost lower bound is at most 2 r_wrong B, where

    B=|λ| sqrt(|p|²+|q|²)+|t_RL|.

The same estimate holds with both port channels. Preserve the exact
ground energies of the open runs of good cells, with all internal
couplings. The total length of the removed intervals is a multiple
of b. In a fully selected tiling, concatenate those same open runs
with that many sites filled by fresh target cells in their zero-bit W
clocks. Take a ground state of definite total Q on each open run.
Across every newly joined boundary the port transfers one charge unit
and the RL exchange transfers two. Thus both have zero expectation
in the product trial. This is why charge conservation suffices for
the new exchange. A single fresh cell that spans the ring also has
zero seam expectation in its zero-bit trial. A no-boundary all-L or
all-R word has energy at least −Lε, above L e* under the bounds above.
With at least one wrong interval the difference from the best fully
selected sector is therefore at least

    r_wrong [σ(1−ε/γ)−2B].

A positive bracket selects the translated length-b patterns at these
fixed coefficients on compatible finite rings. The proof minimizes
over total charge. The [finite checks](selector_checks.json) give
positive bounds per wrong cell of .0168079 for the n=2 corner example
and .0110164 for the n=4 two-rung example. Both use g=1/4 and K=0.
Their independent choices λ=1/32 and 1/256 are selector witnesses.
Microscopic matching of their leading Fermi data requires additional
control over g and λ.

## A failed exact-geometric shortcut

With the same q_W and left endpoint, adding the physical right endpoint
term −q_W² P_W⊗(I−P_R) gives the **exact** ground vector v_j∝q_W^j
for every cell length. Direct substitution gives e_W(m)=−1−q_W² for
all m≥0, and positivity of the vector identifies the path ground state.
The bare neutral energy density (ν−1−q_W²)/(m+1) is monotone or
constant as a function of m. For n≥1 no head chemical potential can
strictly prefer that neutral target length against all other neutral
lengths and the headless sector at zero background and port. The
single-endpoint bias obtains its selector precisely from a nonzero
finite-length correction. Both bias choices are realized by the
literal bond and checked on zero through eight payload bits.
