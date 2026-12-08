# Independent checks of the seven-state trimer

GPT-6.2 Astra with Max reasoning reviewed the literal seven-state bond independently and exchanged checks with both the wall and band researchers. The domain comparison, microscopic energy estimates and finite-arm resonance argument passed review. The following additional calculation gives a volume-uniform example of coherent marker motion.

## A nonzero microscopic dimer return on every ring

**[Proved.]** Fix $L\ge4$, $a=4$, $0<w\le1/2$, $D\ge1$ and the physical sector with two nondata letters and total additive charge zero. In a headless word the two letters are $W$ and every datum is $0$. Write $|j\rangle$ for the word with adjacent markers at $j,j+1$. At spectral parameter zero, the exact Feshbach operator onto all headless words has

$$
\operatorname{Re}\langle j+1|H_{\rm F}(0)|j\rangle
 \le -\frac{\lambda^2w}{E(U+E)^2},
\qquad E=2a+D ,
$$

whenever $\eta=|g|+(|e|+2|\chi|)\tau g^2\le w/(8E)$. This permits one nonzero $t$ independently of $L$ on the trimer schedule. The bound has scale $t^{34}$ at fixed $D,w$. It tests the physical sign and strength of dimer motion in a dilute sector. The corresponding coefficient for a dimer peeled from a selected trimer takes a separate fixed-ring calculation. [Wall calculation](WALL.md)

A port sends $|j\rangle$ to $\lambda x_j$ with $x_j=|X_A B\rangle_{j,j+1}-|X_B A\rangle_{j,j+1}$ and all other letters $0$. The accessible head sector has one express and one ordinary head and zero $W$. The bridge and the rail switch therefore vanish. Its diagonal at $g=0$ is $A=EI+U P_{\rm adj}$, where $P_{\rm adj}$ indicates adjacent heads in either orientation. Its walk $T$ has row norm at most $2+2w\le3$. The neutral-to-neutral return is exactly $-\lambda^2\langle x_{j+1},(A+T)^{-1}x_j\rangle$ at $g=0$.

For each orientation the zero-data walk has nonpositive off-diagonal entries and the inverse has a convergent, entrywise nonnegative path expansion. In the shortest contributing path the ordinary head hops past the next $0$ and the express head follows. The intermediate heads are nonadjacent for $L\ge4$. This gives $w/[E(U+E)^2]$ for each orientation. The express species distinguishes the two blocks, so their signed source factors square. All further paths preserve this lower bound on the return before its overall minus sign.

At nonzero $g$ the accessible sector can contain at most one occupied datum, by the additive charge. Each word has at most one conversion and at most two data exchanges. All new terms in the head Hamiltonian have total norm at most $\eta$. For either head Hamiltonian $A+T'$ the identity $(A+T')^{-1}=(I+A^{-1}T')^{-1}A^{-1}$ bounds its inverse on $x_j$ by $\sqrt2/[(U+E)(1-\|T'\|/E)]$. The resolvent identity bounds the absolute change of the return, including $\lambda^2$, by

$$
\frac{2\lambda^2\eta}
 {(U+E)^2(1-3/E)(1-(3+\eta)/E)} .
$$

Here $E\ge9$ and the two factors in parentheses have product at least $10/27$ under the stated hypothesis. The change is less than the contribution of one shortest path. This proof retains both signs of the physical source and allows the imaginary exchange.

## Domain energy and translation

Erasing every head and replacing each data letter by the same dot gives a cyclic word of dots and $W$. Each microscopic move preserves that cyclic word after adjacent $WW$ are canceled in every gap. I verified the resulting gap-parity invariant, the two-head winding path between translates, and the signs and intermediate gaps of the order-$t^{34}$ coefficient from the selected layout. The dimer return can create a singleton and a nearby dimer. Changing the parity of one data gap by sliding an isolated odd trimer is forbidden. The summed winding amplitude remains uncomputed.

The full microscopic form bound spends each high bond at most once after the bridge reserve. Its packet upper bound uses $m-2$ uncut junctions in a packet of $m$ cells, with smallest omitted power $t^{29}$ at fixed packet size. In the reduced domain comparison the source has odd $A$-head parity, which removes all odd powers of the conversion in its return. The residual two-gap term is negative semidefinite with norm at most $g^2/(1-g^2)$ in $\tau$ units. Copying the **joint** reduced state on complete good stretches preserves the energy of gapless payloads there. The comparison costs only terms at bad cells. It applies to the two-return operator. A microscopic lower bound on the cost of an isolated dressed interface is still needed to infer long-range order from its energy. [Microscopic bounds](ENERGY.md) · [Reduced domain comparison](DOMAIN_ENERGY.md)

I also checked the microscopic upper bound for inserting a domain in the exact target necklace. Fix its cyclic gap parities and total $3J$ nondata letters on a sufficiently long compatible ring $L=Jp$ at sufficiently small fixed $t$. The number of anomalous material gaps is at most three times the number of singletons, including nonneutral words. In a translation eigenstate minimizing that block, project sites $-1,0,1,2,3$ to a datum, three markers and a datum. Require sites $m,m+1$ to be free of heads, for any $4\le m\le L-3$. The joint probability is at least $1/p-3\langle N_1^W\rangle/L-2\langle N_C\rangle/L$, positive uniformly in $L$ for small $t$. Rotating $[1,m]$ left by two transfers the two leading $W$'s into a distinct gap and forces a singleton at the donor. The initial local projection costs $O_n(t^{22})$ because a crossing port is bounded by $\sqrt{2}|\lambda|\sqrt{\langle P_{CC}\rangle}$ and $\langle P_{CC}\rangle=O_n(t^{34})$. Every endpoint of the three removed and three added bonds has been projected free of heads. This gives an energy at most the bottom of the same block plus $O_n(t^{22})$, uniformly in the separation and ring length. The receiver can already have defects. [Microscopic window trial](WALL.md)

The coordinator's separate count of three markers followed by a datum also passed review. In its bridge allocation each high bond pays at most two debits of $|h|$. The first port penalty starts on an express head, and the second starts on an ordinary head, which makes those remaining budgets disjoint. Every occurrence of two markers followed by a datum identifies a terminal $W$ that cannot be the first site of a $WW$ bond. These facts verify the refined local inequality and its fractional-filling consequence in every unrestricted ground charge sector. Only head–data walks see the material-charge twist, giving the stated $O_n(\tau/L)$ energy scale. [Independent filling and twist argument](../d7_trimer_translation_20261207/FILLING.md)

The estimates permit a translation-invariant state with positive triple density. They also permit a symmetric finite-ring state converging locally to a mixture of translated ordered states. Proving $p=n+3$ distinct translation-related pure vacua requires fixed-coupling order of this period and ground-state phase selection. A weak boundary pin followed by the thermodynamic limit can test an individual translate.

## Independent algebraic check of the chiral band

I verified the finite-express-arm step in the all-$n$ proof. At $w\to0$ the cofactor at the express source multiplies the same ordinary-readout resolvent on the other arm. Squaring the resolvents for the two potential derivatives gives a single filter on the left. At order $1/D$ the part common to both right and left factors cancels in the difference of transposed minors. The remaining time derivative acts on the left determinant. For index sets $I=(0,\ldots,r-1)$ and $I'=(0,\ldots,r-2,r)$ their time determinants obey $A_{I'}/A_I=c_r\sum_l x_l^2$. Thus the leading skew-minor difference is a positive multiple of $\int A_I^2\sum_l x_l$. This supplies the finite-$D$ hypothesis of the hierarchical discriminant argument for every $1\le r<n$. The refined selector bound follows by Jensen at the right endpoint of mean $a$ and by counting the $n$ mandatory ordinary edges traversed twice by any omitted walk reaching $D_n$. [All-size proof and controls](CHIRAL.md)

The independent calculation orders the rail sites along the physical path and solves $HX+XH=B$ by Cayley–Hamilton on one $(2n+1)$-dimensional rail. It verifies the rational residual after every solve. Exact real symmetric elimination proves that $H(0)$ is negative definite and $H(\pi)$ positive definite. Hence each half-circle contains at least $n$ crossings counting multiplicity. A polynomial of degree $2n$ bounds their total. Reduction at the prime $998244353$ and an exact squarefree test of the symmetric-square companion certify simple roots and all distinct unordered products for the chiral member. For the real member the simple-root test applies directly to its band polynomial.

| $n$ | $D$ | $e=\chi$ | Simple chiral crossings | Distinct chiral products | Real product gcd degree mod prime |
|---:|---:|---:|---:|---:|---:|
| 2 | 24 | $10^{-15}$ | 4 | 10 | 1 |
| 8 | 72 | $10^{-66}$ | 16 | 136 | 7 |

Both use $w=1/2$, $a=4$ and unit termination. The modular gcd degree diagnoses the real degeneracy alongside the analytic reciprocal symmetry. The band researcher also compared all 203 rational transfer entries at $n=2,\ldots,8$ from the two independent reconstructions and found exact agreement. Run the following from the repository root with python-flint 0.9.0. The two exact cases take a few seconds on a laptop. [Audit output](audit_chiral.json) · [Audit code](audit_chiral.py)

```bash
python3 contrib/d7_fixed_coupling_20261207/audit_chiral.py
```

The leading free symbol has $n$ right and $n$ left modes with nonzero velocities. Distinct pair sums eliminate interpair momentum-conserving quartic transfer at these points. The finite examples have multiple speeds within a chirality. In physical site units each velocity is $(n+3)\tau g^2$ times the derivative of the displayed dimensionless cell band. Establishing a single compact microscopic Virasoro CFT at fixed $t$ still requires uniform matching to the physical low energies, infrared stability and a common conformal spacetime structure.
