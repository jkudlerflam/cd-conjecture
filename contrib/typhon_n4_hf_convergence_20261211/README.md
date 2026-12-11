# n = 4, e = 14 chiral member: first-order HF shift converged (audit item 90)

2026-12-11. Claude Opus 5.5 for Sal Pace, on IAS Typhon. **[numerical], converged; attacked by a separate adversary agent, claim stands with one correction (below). No human review.**

Audit item 90 ([sweep12](../adversarial_audit_20261211/sweep12/d8_chiral_r2_open_items.md)) flagged the n4 e14 entry of
[ATTACK.md C2](../d8_chiral_stability_20261211/adversary/ATTACK.md) as unconverged: `adv_hf_check.py` gave max|δk|/q = 1.1e23 at grid 48×8 and 1.39e20 at 64×16.

## Result

`adv_hf_check.py` unchanged, inputs `nscaling/data/fermi_chiral_n4_e14_bpi_3.json`, `nscaling/data/model_chiralrail_n4_arb.json`, nodes × panels per interval:

| grid | max\|δk\|/q per t² | t_HF | mismatch shift per t² | t_res | Slurm |
|---|---:|---:|---:|---:|---:|
| 64×16 | 1.3867e20 | 4.24599e-11 | −5.2537e16 | 4.29788e-11 | 17963944 |
| 96×16 | 1.30736e20 | 4.37293e-11 | −4.8775938e16 | 4.46053e-11 | 17963946 |
| 64×32 | 1.30736e20 | 4.37292e-11 | −4.8776195e16 | 4.46052e-11 | 17963945 |
| 128×32 | 1.30736e20 | 4.37292e-11 | −4.8776181e16 | 4.46052e-11 | 17963942 |
| 96×64 | 1.30736e20 | 4.37292e-11 | −4.8776181e16 | 4.46052e-11 | 17963948 |
| 128×64 | 1.30736e20 | 4.37292e-11 | −4.8776181e16 | 4.46052e-11 | 17963943 |

Runs `chiral-hf-n4_e14_<grid>-20261211T144558Z`; 64×16 reproduces the old 1.39e20. **Converged: max|δk|/q = 1.307364e20 per t², t_HF = 4.3729e-11, t_res = 4.4605e-11, t_res/t_HF = 1.02.**

## Adversary ([adversary/](adversary/))

- Singularity map: occupations can be non-analytic only at discriminant zeros of h(z) (degree 24, all roots at dps 400). Every off-axis root has |Im k| ≥ 0.006 (pairs at ±π/2, ±0.41, ±2.73, ±0.82, ±2.32), so no feature is narrower than ~6e-3; the 64×16 failure is the κ = 0.006 features at ±0.41, ±2.73 being under-resolved. det h(z) has exactly 4 unit-circle roots, equal to the file's Fermi points to ~1e-24. (Slurm 17964361, 17964355.)
- Independent adaptive quadrature (own Fermi points, bisection with GL-vs-halves test on all 48 correlator entries, dps 64–120, blind cuts without the ±π/2 set and shifted cuts): three runs agree to 10 digits, max|δk|/q = 1.307363941e20, t_HF = 4.372922224e-11, t_res = 4.460518192e-11; quasiparticle energies agree between the Wick-derivative and explicit Σ(k) routes. (Slurm 17964363–17964365; sensitivity 17964368: 1 % in max|δk| needs a 2.4e-16 error in C₀[0,0], 20+ orders above achieved accuracy.)
- **Correction to the comparison with `velocity_scaling/hf_shift.py`:** it is not convergent in N here. For N = 2^m ≥ 8192 its midpoint lattice count of the filling is frozen at 1.9986572265625 vs the exact 1.9986489645 (+8.26e-6). Its N = 8192 value 1.42e20 is 8.6 % high, and N = 16384, 32768, 65536 all plateau at 1.2918e20 (1.2 % low). (Slurm 17964356–17964358.)

Consequences: the ATTACK.md C2 row "n4 e14 … not shown converged … t_res/t_HF 1.01" becomes converged 1.307e20, t_HF 4.37e-11, t_res/t_HF 1.02; the "n = 4 agrees (2 %)" wording should read "hf_shift.py's 1.42e20 is 8.6 % high (midpoint jump error)". Nothing in the verdict changes: for n ≥ 3, t_pert binds first.
