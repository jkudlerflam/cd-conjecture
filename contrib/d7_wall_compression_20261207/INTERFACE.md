# Seven-state wall compression, December 7

**Literal shared-rail obstruction.** Keep $P,Q,0,1,A,B,X$, identify $X_A=X_B=X$, retain both left-end switches of strength $-1$, and let $X$ walk with either parity convention. The four wall rules are $0P\leftrightarrow XQ$, $XP\leftrightarrow0Q$ with a minus sign, $P0\leftrightarrow QA$, and $PB\leftrightarrow Q0$. All other signs are those of the [eight-state table](../d8_wall_band_20261204/DERIVATION.md). After eliminating $Q$, the two-head source is $X\otimes(A-B)$. An explicit number-changing process is

~~~
0 P 0 0  →  X P B 0  →  X P A 1  →  0 P 0 1 .
~~~

The first and last arrows are effective ports, each obtained from two physical wall flips. The middle arrow is the original conversion. Thus the process has four physical wall flips and one conversion, contributing at $\lambda^2g$. The independent auditor also bounded the full two-junction coefficient away from zero in the original mass and hopping regime. Details and a literal finite check are being prepared.

**Two-site wall obstruction.** The quiet word $WW$ can mediate a signed pair source through $qW\leftrightarrow Wq$, where $q=B$ or $X_B$ shares an existing walkable bulk species. With outer rules $0W\leftrightarrow X_A q$, $X_BW\leftrightarrow0q$ (minus), $W0\leftrightarrow qA$, and $WB\leftrightarrow q0$, two wall ports and two forced walks also give

~~~
0 0 W W  →  0 XA q W  →  XA 0 q W  →  XA q 0 W  →  0 W 0 W .
~~~

There is no conversion or internal bridge in this process. An energy penalty can detune the split configuration. The literal fixed-dimer span already leaks.

**Alternative under study.** Keep both wall levels and both active species. Use a mobile seventh symbol $Z$ as a separate companion, one per interval. It passes only binary data, so a head emitted to its right stays on its right and a head to its left stays on its left. A bound left-emitted pair $Zs$ shields a conversion reading the datum immediately to the left of $s$. This retains both species during transit. The remaining test is whether the emitted measure and the weighted geometry resolvent localize the readout at the intended end with negligible bypass terms.
