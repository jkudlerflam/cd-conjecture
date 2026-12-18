# Exact minimum span for swapping adjacent residue labels

## Result

**[Proved]** In the [first kinetic space](../qubit_graph_20261218/README.md)
of the period-$m$ nearest-neighbour qubit parent, take an open
chain or a local window of a sufficiently long compatible ring.
Labels are occupied positions modulo $m$, in particle order.
Suppose the final and initial words have the same population,
and the ordered labels differ by transposing neighboring
distinct letters of separation $\pm k$ modulo $m$,
$1\le k\le\lfloor m/2\rfloor$. Any number of other particles
can be involved inside the window.

Put $D=2^{\lceil\log_2m\rceil}$ and $s=D-m$. The least possible
number of consecutive physical qubits in the window is
$$
 \ell_k=2m+1+
 \begin{cases}
       0 & s<k,\\
       k & k\le s<m-k,\\
       m & m-k\le s.
 \end{cases}
$$
In particular the shortest direct range implementing all
differences (as allowed matrix elements) is $m+D+1$ for
$2s<m$ and $3m+1$ otherwise. This strengthens the lower bound
and removes the period and particle-count qualifications in
the [midrange scaling analysis](../qubit_midrange_labels_20261211/mscale/MSCALE.md).

## Proof

Cut outside the proposed window. Ranks outside it are unchanged
because its population is preserved. Both swapped ranks must
therefore lie inside in both configurations. Translate the
initial pair to $0,a$ and denote the new one by $x,x+b$.
Interchange the roles of the two words if necessary to
take $a=k\bmod m$. Then $b=-k\bmod m$ and $x=k\bmod m$.
Both gaps exceed $D$ by the all-period pair constraints.
For any fixed shift $x$, shortening either gap to its
smallest possible representative only decreases the required
span. These representatives are
$$
     g=m+k+m\,1_{k\le s},\qquad
     h=2m-k+m\,1_{m-k\le s}.
$$
For $x\ge0$ use $x=k$, and for $x<0$ use $x=k-m$,
by monotonicity on each side. Thus the lower bound is
$$
   1+\min\big\{\max(g,k+h),\ \max(g+m-k,h)\big\},
$$
which simplifies to the displayed answer. Each minimizing
two-particle pair can be used alone with long empty margins,
proving attainment. Extra spectators cannot improve the
rank argument. The maximum over $k$ gives the second claim.

## Consequences and limits

Two windows of range $R$ with at least one site of overlap
cover at most $2R-1$ sites. Any two-insertion process whose
entire change is confined to such windows therefore needs
$R\ge\lceil(\ell_k+1)/2\rceil\ge m+1$. More generally
$p$ windows connected by overlaps need
$p(R-1)\ge\ell_k-1$. This is conditional on that support
property. Propagation through other virtual moves can evade
it. It gives no bound on a microscopic CFT charge.
The [range-eight construction](../qubit_range8_exchange_20261218/README.md)
uses two windows to go below the direct period-four range of nine.

## Reproduction and provenance

Codex (GPT-6), 2026-12-18. Analytic argument. Run
`python3 check.py` here (standard library, under a second)
to cross-check gap representatives, both alignments, the
piecewise answer and maximum by enumeration through period
64. No independent review is claimed.
