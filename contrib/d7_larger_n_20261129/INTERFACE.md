# Physical inputs and peer-team interface

The unbiased four-flavour clock has probabilities
`w=(1/12,1/4,1/3,1/4,1/12)`. With positions indexed from zero, the source
is `(n,0)`. The available physical control profiles are

```
p = (11/12,2/3,1/3,1/12)
ell = (2/3,1/3,1/12)
r = (1/12,1/3,2/3)
M_ii = mu + eta p_i
M_(i,i+1) = kappaL ell_i + kappaR r_i
```

The lower diagonal is the complex conjugate. All more distant entries
vanish. The carrier has common mass `a=Delta+2cos(pi/(n+2))`, with
`Delta>0` and sufficiently small conversion. Its pair resolvent uses
`H=aI−Adj(path_(n+1))`. The orthonormal leading symbol is
`M+T exp(ik)+T^T exp(-ik)` in units `tau=lambda² g² w_0²`. At n=4,
`tau=lambda²g²/144`. Physical eigenvalue slopes below use cell momentum.

The independent-swaps bond has seven physical states and eleven
Hermitian off-diagonal transition supports. The audited finite members below use precisely these control profiles.

## Eight-crossing n=4 candidate for immediate reproduction

`candidate4_initial.json` fixes mass 2 and all six physical couplings
as terminating decimals. Its weak energy unit is lambda²g²/144. The physical masses are Delta=2−sqrt(3) and a=2.

For n=5, exact control weights belong to Q(t), with
`t=2cos(2pi/7)` the positive root of `t³+t²−2t−1`. Set `C0=2,C1=t`
and `C_(j+1)=t C_j−C_(j−1)`. Then `w_j=(2−C_(j+1))/14`.

**Independent exact result now available.** `audit/certificate_n4_first.json`
certifies the tuple in `candidate4_initial.json`. Its degree-eight
polynomial has Sturm variations 8 and 0 at negative and positive infinity,
with a constant final remainder. There is no root at k=π. Minimum root
chord exceeds 0.5572754, all 36 pair products have chord separation
above 0.01911280, and every physical slope has magnitude above 7.16444e-11
in tau per unit cell momentum. The literal bond signs and weak-field
map are recorded in README.md for the microscopic team.


## Eight crossings at n=5

[audit/input_n5_eight.json](audit/input_n5_eight.json) is the literal physical
source at carrier mass two. In the same order as the n=4 table, the six
controls are (0.0862148640648242, −0.117860153306345, 0.0493212754671494,
0.0000000107744638318496, 0.010883557778131, −0.00000000603369974583578).
The normalized energy unit is lambda²g²w₀² for the six-site cell.
The [independent cubic-clock certificate](audit/certificate_n5_eight.json)
proves exactly eight simple real crossings. The remaining two roots of
the degree-ten polynomial are nonreal in the Cayley chart. The minimum
root chord exceeds 0.5711870, all 36 pair products are separated by
more than 0.010069355, and each normalized absolute physical slope
exceeds 7.3319505e-10. The weak complex-amplitude and real-quadrature
spreads are 7.92 and 1.43e7. A separate [mass-1.89 tuple](audit/input_n5_partial.json)
has exactly six crossings, with pair chord above 0.04389005 and minimum
absolute slope above 1.314461e-8.
