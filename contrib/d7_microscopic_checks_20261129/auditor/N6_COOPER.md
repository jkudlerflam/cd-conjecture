# Reciprocal six-flavour Cooper transfer

**[Checked at order \(\lambda^2g^4\).]** All ten off-diagonal transfers
among the five opposite-momentum pairs are strictly positive in the
convention below. The smallest lower bound is \(1.7267784659394\times
10^{-5}\), and the greatest upper bound is \(1.6260016543544\times
10^{-4}\), multiplying \(g^2t_0=\lambda^2g^4v_0^4\). This uses
the **real**, reciprocal seed with \(a=2.036580773717873\), physical
\(d=7\), and a seven-site cell. The five positive momenta pair with
their negatives at total cell momentum zero. The signs, rank and
flow of the interacting infrared modes remain separate questions.
[Physical input](../../d7_larger_n_20261129/audit/input_n6_pilot.json) ·
[Rational vertex bounds](../data/cooper_bounds/cooper_n6_interval.json)

## Symmetry and normalization

Reality gives \(h(-k)=\overline{h(k)}=h(k)^T\). Each certified zero
is a simple eigenvalue. Choose \(u_{-k}=\overline{u_k}\) with
\(\|u_k\|=1\). Define \(w_k=(u_k,e^{ik}u_k)\), the amplitudes on two
consecutive cells after removing the Bloch normalization. For pairs
ordered \((+k,-k)\) in increasing \(k>0\), the canonical occupation
coefficient on \(i<j\) is

\[
 (w_k\wedge\overline{w_k})_{ij}
   =2i\,\operatorname{Im}\!\left(w_{k,i}\overline{w_{k,j}}\right).
\]

This expression is invariant under \(u_k\mapsto e^{i\phi}u_k\) with
the conjugate choice at \(-k\). Time reversal exchanges the two
creation operators, introducing one common minus sign. Each bare
matrix element is therefore real. Changing the creation order of an
individual channel multiplies its row and column by minus one. The
canonical two-particle basis uses \(c_i^\dagger c_j^\dagger|0\rangle\)
for \(i<j\), so its coefficient above has no extra square-root factor.
On a ring with \(M=L/7\) cells, each normalized one-particle wave has
a factor \(M^{-1/2}\). A momentum-conserving two-particle matrix
element sums over \(M\) interfaces and equals \(g^2t_0\Gamma_{ab}/M\)
when the momenta are allowed. The recorded \(\Gamma\) is the intensive
vertex.

The bare clock Green matrix is invariant under
\((r,s)\mapsto(n-s,n-r)\), which fixes the intercell endpoint
\((n,0)\). On the auxiliary coefficient table with both indices
running through \(0,\ldots,n\), this yields
\(\widetilde T_{ij}=\widetilde T_{n-j,n-i}\). Physical conversion
vertices run only through \(0,\ldots,n-1\), so this reflection closes
on the physical submatrix with indices \(1,\ldots,n-1\).
Reciprocity of the Bloch symbol follows directly from its real
coefficients. It applies with the distinct physical LL and RR swaps
in this seed.

## Direct physical check

I used the independent clock sine-product Green function and 65-digit
Hermitian diagonalization at the certified tangent/cotangent root-box
centers. The computed positive-\(k\) slopes have signs
\(-,+,-,+,-\), with magnitudes from \(1.80876972\times10^{-16}\) to
\(2.04322796\times10^{-16}\) in \(t_0\) per cell-momentum unit. Every
other band is separated by at least 0.04508 at these roots. The largest
crossing eigenvalue residual was \(7.59\times10^{-41}\). Roots at this
scale require the certified input coordinate. [Root certificate](../../d7_larger_n_20261129/audit/certificate_n6_pilot.json)

The physical two-active-clock charge blocks have dimensions 686, 4459
and 17836 at global charges 0, 2 and 4. With unit port vector \(S\),
bare Green \(R\), and right-bit conversion \(C\), the fourth
conversion coefficient is
\(-[CRCRS]^\dagger R[CRCRS]\). I propagated the vacuum, all twelve
single-payload vectors and only the five contracted opposite-momentum
wedges at two payloads. In that last block, no \(66\)-square quartic
matrix is required. For the real antisymmetric matrix \(D_a\) with
\((D_a)_{ij}=(w_a\wedge\overline{w_a})_{ij}/i\), the one-body
subtraction is \(\operatorname{tr}(D_a^T K_4^{(1)}D_b)\). Adding
\(K_4^{(0)}\langle D_a,D_b\rangle_{i<j}\) gives the connected
quartic matrix element. The distinct one-body contribution on a
restricted spatial pair must be subtracted even when the external
momenta differ.

The direct-source result agrees with the separate literal quartic
projection within \(1.99\times10^{-16}\). All 25 raw signed entries
lie inside the rational error intervals, within \(1.46\times10^{-16}\)
of their centers. IAS job 17809552 completed with exit 0:0, one CPU
and 2 GB in one second. The numerical driver took 0.313 seconds.
[Source](cooper_audit.py) · [Fetched result](../data/cooper_audit/n6_cooper_audit.json) ·
[Cross-comparison](verification.json)

I also checked the interval proof. Its rounded Hermitian inverse has
error bounded by the exact left/right residual norm divided by a
positive lower bound on the physical two-active gap. Telescoping the
five inverse factors bounds the \(K_4\) error by
\(160\|R\|_{\rm upper}^4 e_R\), using \(\|C\|\le2\) and
\(\|S\|^2=2\). A sixfold allowance for vacuum and one-body subtraction
bounds the quartic error. The true root interval, the gap to all
other bands and the adjugate spinor residual control each
time-reversed wedge. This proves strict nonzero amplitudes at the
leading Fermi points. The signs of the two very small channel
eigenvalues, a microscopic gap, and the central charge remain open.
[Interval proof](../finite/cooper_n6.py)
