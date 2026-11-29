# Team E interface: audited mobile response results

**Model:** corrected ORIGINAL d10, exact nu10, zero port/field, all-vacuum legal words. No modified d9 clock/readout transfer.

**New proved input:** balanced `(10,10)->(9,11)` in unchanged period10 exterior, N divisible10 and N>=20. With T_N=G_00 and Delta=.004007209289545842..., the finite-J second-cumulant expression with actual clock denominators satisfies

```
Delta E_res(J) >= J alpha_N Delta - .011 J² T_N,
Delta E_res''(J) >= -.022 T_N,  J>0.
```

Stronger formulas retain +J²C_N and +2C_N, where C_N=sum_r c_r gamma(2pi r/10)>=0. All c_r are certified positive. Static D2>=C_N-.0107T_N. Head-number defects and higher eta cumulants are excluded.

**Audit:** rational all-q/all-x source certificate; separate exact-Fraction audit of781 boxes plus the infinite tail; all 27 mode/gap pairings independently reconstructed. [Theorem](theory/RESULT.md), [audit](audit/AUDIT.md).

**Remaining sufficient inputs:** sup_(compatible N) tT_N<=tau and lower curvature >=-2r/t for the connected eta>=3 relative remainder. Then Delta E_exact>=J alpha20 Delta-(J²/t)(.011tau+r). Neither tau nor r is supplied by the finite table. Period10 harmonic upper bounds are no longer needed for this particular balanced lower bound.

**IAS evidence:** N10 reproduction and new N12 complete exit 0:0, one CPU. N12: T=.09200601294315042/t, gamma(2pi/12)=.10268929842211189/t, gamma(pi)=.09385138833567785/t, response relative residual 7.37e-13,6.69s solver,626MB peak. No period10 interpolation or CFT measurement. The explicitly requested measured N14 continuation also completed exit 0:0: T14=.09300515165415159/t, gamma(2pi/14)=.10299015646524412/t, gamma(pi)=.09388627345409548/t; true relative residual 8.51e-13, 245.88 solver seconds, 9.03GB peak. All jobs are done. N14 also supplies no period-10 harmonics.

**Normalization:** gamma(q)=sum_j exp(-iqj)G_j0, no factor two; canonical q0 differs from q->0. All nonzero-q results use the complete gap basis. Small full finite-J clocks show a nonzero higher-cumulant discrepancy.

**Useful next input:** analytic control of local T_N or the connected balanced remainder is more valuable here than an unweighted all-momentum upper bound. Existing physical complexity/hierarchy is unchanged.

**Scalable-method follow-up:** exact root-filtered contact heat kernel uses L small determinants per q and time. A finite-sector minimum-energy recurrence gives certified tail constants; all N4/N6 sectors independently checked. Float64 long-time filtering fails even at N6; selected 50/80-digit checks repair it. A precision-controlled integral and tail are required before N20 use. [Derivation](theory/HEAT_KERNEL.md).
