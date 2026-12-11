# Sweep 3 / c: search_su2 NOTES and constructions_wires Sp(4) line (skeptic agent; scripts in scripts_c/)

Summary: every ED number checked reproduces to machine precision, but the p4top "c≈3" point sits where 2311.08099
reports stripe-Q/tetramer phases, the ±0.1 error is understated (±0.3), item 21 is not propagated, and the team's
lit/SURVEY.md c=2 for the Sp(4) integrable point is contradicted by c≈3 numerics.

* ED reproduces p4top E0(8)=−5.794280848529, E0(12)=−8.647491325493 (k0=π), c_half=3.000; SU(4) 3.053.
* "c=3.0±0.1 across the period-4 region": gap. c_half pairs ℓ≡0 mod 4 at L=8 with ℓ≡2 mod 4 at L=12, so the period-4
  term does not cancel. Other size-difference estimators from the same data: SU(4) 3.05/2.86/3.37/1.75; p4top
  3.00/2.76/3.49/1.21; p4b 2.99/2.75/3.45/1.37; so_p4a 3.13/2.92/3.52/1.76. L≤12 resolves ±0.3. Open DMRG L=32 χ=160:
  period-4 oscillation 0.228 at p4top vs 0.099 at SU(4).
* p4top as SU(4)_1-like: gap with literature flag. In Chen–Hu–Pan–Wang (arXiv:2311.08099) angles p4top is θ/π=0.014,
  φ/π=0.45, next to their stripe-Q and tetramer phases (criticality of tetramer unclear). 12 levels within 0.06–0.19 at
  L=8, L·gap≈0.47. p4b (θ/π=0.045, φ/π=0.78) near the AF SU(4) point is more plausible.
* "Nothing above c=3": survives as a statement of what was seen at L≤12 (iDMRG unconverged, 2.70 at SU(4)).
* Item 21 (Δ≤−1 ferromagnet) not propagated: search_clock/NOTES.md:126, :177 and README.md:4 still say c=3 line for
  Δ<1; NOTES:187 says Δ=0 L=12 "running" (finished, c_cas 3.07).
* Sp(4) line: φ=0.397584π is tanφ=3, the integrable SO(5) spin-3/2 point (arXiv:0907.1233 Eq. 12); φ=π/4 is SU(4).
  Own ED: E0(8)=−6.436452742981, E0(12)=−9.540594670339, c_half=3.001; at φ=π/2 2.978.
* lit/SURVEY.md row "Sp(4) integrable point c=2 (Martins cond-mat/0012159)": contradicted. All estimators give ≈3, consistent
  with Wu (cond-mat/0409247, cond-mat/0608690): for J2≥J0>0 one gapless phase containing SU(4). Martins paper not checked.
* data/sp4_*.json Casimir c rises 3.18→10.69 for φ/π 0.25→0.8: artefact of slowest-mode velocity (v(12) 0.55→0.10);
  entanglement flat ≈3. No README claims it yet. No SO(5)_1 c=5/2 point seen.
