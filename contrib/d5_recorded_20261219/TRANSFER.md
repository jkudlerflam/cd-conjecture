# Exact cross transfer at a specified rational read strength

**[Proved, algorithm for the leading operator.]** The
[interchanged edge return](../edge_readout_20261219/README.md)
of the five-state model can be evaluated with polynomial
degrees at most $4(n+1)$ for each leg. The two-tape heat
integrals use integer polynomial remainders. In particular
the calculation does not require building $2^n$-dimensional
data matrices.

**[Computer-assisted.]** At each even $2\le n\le20$ the
choice $t=2^{-8n-12}$ passes exact definiteness. With
[the given price](BAND.md#marker-spacing) the leading
chiral Virasoro charges are therefore $c_L=c_R=n/2$,
including $10$ at $n=20$. For these finite examples the
read is larger than the sufficient all-size [analytic
window](CUTOFF.md). The comparison of layouts in that
proof still applies since $t\le1/32$ and
$(3n+19)t<10^{-2n-1}/8$ at each listed pair.
The latter follows, for example, from $10^{2n}\le 2^{7n}$
and $80(3n+19)<2^{n+12}$ for $n\ge2$. The ring bound (2)
there suffices. All large penalty limits and microscopic
caveats of [the construction](README.md) remain in force.

## Terminal numerators

Write $t=p/q$ with $0<p<q$ integers. Multiply the two
interchanged leg operators by $q$, so the scalar diagonal
is $4q$ plus endpoint prices, the two hopping strengths
are $q,p$ and the far turn has strength $p$. Work at
one of the two signs of the commuting far turn.
Start at the far end with $d_0=z+4q+p\pm p$ on
either leg. Append edges in order toward the near
end. Use $d_i=z+4q$ in the interior and add $2p$ at
the near end on the left leg only.

Put $A=q^2+p^2,\ B=q^2-p^2,\ C=2pq$.
Start the shifted resolvent at $D_0=1,D_1=d_0^2$,
$a_1=d_0,v_1=()$. At edge $j$ iterate
$$
 \begin{aligned}
 D_{j+1}&=d_j^2D_j-2d_j A a_j+B^2D_{j-1},\\
 a_{j+1}&=d_jD_j-Aa_j,\qquad
 v_{j+1}=(Bv_j,-C a_j).
 \end{aligned}                                                     \tag{1}
$$
The terminal inverse is $(a+v\cdot\Gamma)/D$, with
the vector indexed by the order of the edges.
This is the massless [Clifford recursion](../d4_domain_reader_20261219/SPECTRUM.md)
with arbitrary scalar diagonals. Directly, the old vector
anticommutes with the next edge generator. Sandwiching
by the edge multiplies that vector by $B$ and sends
the scalar to $a_j(A-C\Gamma_j)$. Reflection in the
vector part when inverting gives (1), using
$a_j^2-\|v_j\|^2=D_jD_{j-1}$ as a polynomial identity
with the sum of squares. This proves by induction that
$D_{n+1}$ is monic of degree $2(n+1)$.

Use $Q=D_+D_-$, take scalar numerator $a_+D_-+a_-D_+$
and vector numerator $v_+D_--v_-D_+$ at the terminal.
Both require division by two. Reverse the vector list
on the right leg to recover physical order. This is
exactly the even scalar and odd vector combination
in the [edge proof](../edge_readout_20261219/README.md#exact-form-and-duality).
After pairing the two legs multiply by $q/4$ to undo
both factors of two and the energy rescaling.
Only the vector-vector matrix receives the additional
weight $(1-t^2)^2/(1+6t^2+t^4)$. The final physical
interchange uses the sign $(-1)^{n-1+i+j}$ in entry
$i,j$. The scalar pair gives the normalized positive
inverse gain before taking the negative of the return.

## Exact heat pairing

For real strictly proper transforms $V/Q,W/S$ with
monic denominators and poles confined to the negative
half-plane, the product integral in heat time is
$$
  [z^{d-1}]\left(V(z)W(-z)S(-z)^{-1}\bmod Q(z)\right),
                    \qquad d=\deg Q.                             \tag{2}
$$
Here we take denominators with all roots in the left
half-plane, as follows from the positive path matrices.
By Plancherel the integral is the vertical complex
integral of $V(z)W(-z)/(Q(z)S(-z))$ divided by $2\pi i$.
Closing left includes only roots of $Q$.
Replace the numerator over $Q$ by the reduced remainder
in (2). Their difference divided by $Q$ is regular
there because $S(-z)$ is coprime to $Q$. The residues
of the remainder over $Q$ sum to its coefficient of
$1/z$ at infinity, proving (2) also at multiple roots.

The [implementation](transfer.py) computes this linear
functional on monomials through degree $2d-2$ once by
an extended gcd and monic reductions. The two legs have
the same denominator degree. Two rectangular coefficient
matrices and the Hankel matrix of monomial values now
give all pairings with a single positive denominator.
For definiteness just its integer numerator matrix $T$
is needed. The final diagnostic rows use fraction-free
symmetric elimination on $T+T^\mathsf T$ and count
consecutive positive leading pivots. A nonpositive pivot
only rejects this sufficient test.

For the longer list the script first divides the symmetric
integer matrix by a common power of two and rounds every
entry down, keeping at least 1,024 leading bits of the
maximum entry of $T$ when available. Entry errors of
magnitude at most one cost at most $n$ in operator norm.
It proves positivity after subtracting $nI$ from the
rounded matrix, which certifies the original. This
keeps the final pivot computation small even at the
largest integer sizes.

## Reproduction

Codex GPT-6, 2026-12-19. No independent review. Install
[the requirements](requirements.txt) and run here
`python3 transfer.py --max-n 20`. The [output](transfer.txt)
checks the full physical inverses at three small points
in both hop orders before the exact tests. The column
`matrix_bits` gives the bit length of the first diagonal
numerator. The last six lines also compare two adjacent
dyadic choices for each indicated size. No monotonicity
in the read parameter is assumed. These final sign
probes alone do not certify layout selection. The full
run takes several minutes locally using python-flint 0.9.
Omitting the option stops the first table at 12.
