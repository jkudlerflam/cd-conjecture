# A simultaneous mass and weak-control interval at four flavours

**[Proved for the leading symbol, independently checked.]** Around
the mass-two point in `audit/input_n4_first.json`, the following
closed seven-dimensional box retains eight simple roots and a pair-product
chord greater than 0.0113003. The initial estimate below allows each of the six controls μ, η and the real
and imaginary parts of κL and κR to vary by **5.38861e−15** in tau
units. Simultaneously, the carrier mass may vary by **7.01642e−17** in
walk units. These are sufficient widths. The sharper entrywise calculation at the end allows 10⁻¹⁴ per weak control
and 10⁻¹³ in mass. The matrix error itself can be compared with the spectral guard.

Write q=tan(k/2). Approximate each of the eight isolating interval
midpoints by a rational centre of denominator at most a million. Rotate
that centre by the angles ±2 arctan(1/1024). The exact checker verifies
that the two rational endpoints strictly enclose the isolating interval.
Their determinant signs alternate across each arc. At each endpoint
the least absolute physical eigenvalue exceeds a rational lower bound

    G(q) = |det D| / [(1+q²) max_i sum_j (|Re adj(D)_ij| + |Im adj(D)_ij|)],
    D = (1+q²) h(k).

This follows by bounding the norm of the Hermitian inverse by its maximum
absolute row sum. The minimum over the 16 endpoints is greater than
**1.07772336e−13** in normalized physical energy units. Any continuous
Hermitian correction with operator norm below this budget at the endpoints
keeps one sign-changing zero in each arc. For the literal profiles under
consideration the Cayley polynomial has degree at most eight. The eight
disjoint arcs therefore contain one simple root apiece and exhaust the
real momentum circle. Root-disc radii of 2/1024 give a lower chord of
0.553369 between roots and 0.0113003 between any two of the 36 root
products, throughout the box. For a general momentum-dependent correction,
the degree bound requires separate verification.

For simultaneous control errors of size e, the diagonal row bound is
2e. The off-diagonal row bound is at most 2√2 e, since ell_i+r_i≤1.
Thus ||δM||≤5e. For δa in the displayed mass interval, a−√3>1/4, so
the two-head resolvent R=(2a I−Adj)⁻¹ satisfies ||R||≤2. Its derivative
is −2R². The columns of U and V are the disjoint row and column
projections of R times the port corner vector, respectively. Therefore
both have norm at most ||R||, and their derivatives have norm at most
2||R||². Differentiating T=−2 Uᵀ R V gives ||T′||≤12||R||⁴. The
two Bloch terms together contribute at most 384 |δa|. The exact widths
G_min/20 and G_min/1536 spend half of the endpoint budget in total.

The manager's rational cofactor computation and the auditor's independent
8×8 realified inverse and inertia calculation agree at all 16 endpoints.
Both the arcs and the parameter widths concern the normalized leading
symbol. They can be compared with a separately bounded microscopic
self-energy in the same units.
[Exact endpoints and guards](algebra/robust_box.json) · [Manager checker](algebra/robust_box.py) · [Independent verification](audit/box_check.py)

A tighter entrywise estimate permits simultaneous widths **10⁻¹⁴**
in each weak control and **10⁻¹³** in carrier mass. In the gapped
domain R has nonnegative entries and alternating derivative signs by
its convergent adjacency expansion. Each −T_ij is a sum of products
of three such entries with nonnegative coefficients, so T′_ij≥0
and T′_ij decreases with a. The exact entrywise secant from a=1.998
to 1.999 bounds T′ throughout the stated interval. The row sum of
that secant plus its transpose is below .514. The actual three clock
profiles give the weak norm bound (91/24)e. Together these yield a
perturbation upper bound 8.923e−14, below the same endpoint guard.
[Independent exact secant and field bounds](audit/box_check.json)
