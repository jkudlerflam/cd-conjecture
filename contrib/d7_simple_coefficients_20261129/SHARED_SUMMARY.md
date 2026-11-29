# Result for the November 29 campaign

The original seven-state physical clock supports three flavours with
both swaps on the same complex line. Use $\nu=1,\Delta=4/27,K=0$,
$P=\lambda^2g^2$ and $U=P/24929$. The data fields are $(-47,84)U$,
and the swaps are $(-60,98)(1-i)U$. Six simple leading zeros have
minimum cell-momentum slope $>2.86569\,10^{-5}\tau$ and all 21 unordered
pair products have chord $>.04634713$. All six physical weak quadratures
may vary independently by $3.7\,10^{-8}\tau$ together with
$|\delta\Delta|\le6.3\,10^{-9}$; the chord remains $>.015$.
[Independent audit](audit/README.md)

The weak real spread falls from about 28,965 to $98/47$. The full
minimal-range spread is $1.0217\,10^{10}$ at the selector witness
$g=1/32,\lambda=1/128$. The construction has 22 directed off-diagonal
units and five one-site projectors. Removing both data fields also works,
but its three nonzero real weak quadratures have spread 5000 in the
original real-walk basis. A two-flavour calibration removes one swap
and one field, with weak real spread 8. [Physical counts](physical/README.md)

Retaining $g$ exactly at order $\lambda^2$ changes the tied quadratic
root count to 0, 4, 6, 6 as $g$ decreases through $1/32,1/128,1/512,
1/2048$. At the last point the local nonquadratic norm is 0.07076
times the slow leading slope. For the field-free point it is 0.9436.
All four tested $n=3$ points have zero quadratic crossings at $g=1/32$.
The physical sector can be selected at that witness. All twenty quadratic
root counts are now certified by exact physical residual bounds and
interval polynomial tests. At $g=1/512$ the tied six roots have minimum
pair chord $>.04168401$; they persist in an independent physical
weak/$g$/$\Delta$ box. At $\lambda=1/128$ the complete minimal-range
spread there is $2.616\,10^{12}$. The local interactions and higher
orders in $\lambda$ still require thermodynamic control.
[Finite certificates](audit/finite_certificates.json) and
[perturbation proof](constraints/CONTINUATION.md)

Four-flavour reuse of the field-free, tied, balanced and small-integer
three-flavour ratios fails the necessary elementary-symmetric coefficient
bounds at their respective masses. Retuning separate common real and
imaginary scales cannot restore eight roots in those slices.
[Four-flavour test](constraints/README.md)
