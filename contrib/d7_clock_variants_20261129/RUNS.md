# Reproduction and jobs

The first checkpoint uses finite local coefficient calculations. No Team C
IAS job was launched for it. The manager reran all eight entry points with
Python 3.12.3, NumPy 2.5.5 and SciPy 1.18.1 with one numerical worker.
The rational clock, corner and n=4 certificate outputs matched their
saved values. [Verification record with hashes and timing](verification_core.json)

Run the scripts listed in that record from the repository root using the
paths relative to this contribution. Pure standard-library checks include
the clock Sturm and direct-corner interval programs. NumPy and SciPy are
needed for the independent Fock solves. The critical-rung program
reuses the clock researcher's exact carrier inversion, while the auditor
rebuilds its n=4 result separately. The selector checks cover the
physical finite-coupling inequalities and the exact-geometric shortcut.
