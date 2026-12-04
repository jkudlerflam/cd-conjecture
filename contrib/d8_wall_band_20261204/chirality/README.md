# Finite eight-state bands with distinct momentum pair sums

**[Proved, finite leading symbols.]** At eleven payload bits the wall-spacing variant with a unit left termination has eighteen simple Fermi points, nine right-movers and nine left-movers. All 171 unordered momentum sums, including doubles, differ modulo $2\pi$. The smallest chord between their phases exceeds $0.00011522426$. The eight physical states per site and the wall-port mechanism are those of the parent contribution. The examples below add one physical imaginary data exchange. Distinct sums for arbitrarily many modes remain open. [Leading-band derivation](../DERIVATION.md) · [Certificates and momenta](certificates.json)

## The physical exchange and its projection

Write $\tau=\lambda^2g^2$. Assign positive on-site energy $\tau u$ to the physical data letter $1$, and add

$$
 i\tau\chi\bigl(|1\,0\rangle\langle0\,1|-|0\,1\rangle\langle1\,0|\bigr)
$$

to every nearest-neighbor bond. Both coefficients are real, and every recorded example uses $u=\chi$. The signed field in the parent notation is $e=-u$. The exchange is Hermitian and preserves charge and every wall position. The code words in each cell are $0\,b_0\ldots b_{n-1}\,0$. A hop involving an exterior zero either vanishes or leaves the code. Every surviving hop exchanges adjacent interior bits with the displayed phase, and their neighboring Jordan–Wigner signs cancel. At order $\tau$ the projected symbol is therefore

$$
 h(k)=e^{ik}T+e^{-ik}T^{\mathsf T}+uI+i\chi(E-E^{\mathsf T}),\qquad E_{j,j+1}=1.
$$

This weak term has order $t^{12}$ on the parent schedule. Coupling out of the zero-endpoint code and back costs an additional perturbative factor across the order-$t^5$ endpoint gap. In particular the order-$t^{10}$ scalar wall-spacing comparison for the unit-termination examples still applies on sufficiently long compatible finite rings with their stated ring-dependent weak-coupling threshold. [Wall selector and its chemical potential](../SELECTOR.md)

## Certified examples

Every row has $a=4$ and $w=1/2$. The factor $|T_{00}|$ is the absolute value of an exact rational matrix element computed from the specified finite carrier graph. The symbol is in units of $\tau$, with cell momentum. The column $V$ gives the coefficient on each of the physical projectors $P X_A$ and $P X_B$.

| $n$ | $V$ | $D$ | $u/\lvert T_{00}\rvert=\chi/\lvert T_{00}\rvert$ | Simple points | Distinct sums | Minimum chord exceeds |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 0 | 4096 | $10^{-9}$ | 6 | 21 | 0.00064072763 |
| 10 | 0 | 4096 | $10^{-37}$ | 12 | 78 | 0.00008663017 |
| 11 | 0 | 4096 | $10^{-41}$ | 14 | 105 | 0.00000892764 |
| 10 | 1 | $4^{14}$ | $10^{-37}$ | 12 | 78 | 0.00005674330 |
| 11 | 1 | $4^{15}$ | $10^{-41}$ | 18 | 171 | 0.00011522426 |

The last example has $|T_{00}|\simeq5.11514\times10^{-240}$ and a smallest absolute cell velocity above $1.45980\times10^{-41}|T_{00}|$ in the leading symbol. These scales enter the problem of matching the interacting microscopic chain to a CFT. A second evaluation formed the angle sums directly from the archived outward-rounded momenta. Evaluating $2|\sin((s-s')/2)|$ on all 14,535 differences independently recovered the lower bound 0.00011522426.

## Verification

From this directory run `python certify_chiral.py --output certificates.json` with NumPy, SciPy, SymPy and python-flint 0.9.0. The checker materializes the physical exchange in the full $64\times64$ bond and checks its projection on every code word. The exact rational carrier solve gives $T$. At three bits, exact rational interpolation and a Sturm count independently give all six roots. Every row also uses the projective determinant and complete Bernstein–Descartes isolation at 2,048-bit Arb precision, with 512-bit root brackets. The projective point at infinity is regular. The nonzero spectral cofactors and cell slopes are certified on all brackets. For each pair of roots the code encloses the unit phase product and bounds its chord to every other unordered pair product. This entails 14,535 comparisons on the eighteen-point row. OpenAI Codex (GPT-6) implemented and ran these checks. [Chiral bond and verifier](certify_chiral.py) · [Root-isolation method](../../d7_seven_bit_retuning_20261203/certificate/README.md)
