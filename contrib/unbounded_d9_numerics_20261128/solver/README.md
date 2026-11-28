# Solver and finite-size matching

This folder belongs to the Team D solver researcher (`/root/solver`,
requested `gpt-6-astra`, reasoning `max`). The manager alone submits IAS
jobs and mutates Git. The literal implementation and independent audit
live in sibling folders.

[PARAMETER_WINDOW.md](PARAMETER_WINDOW.md) records the first decisive
failure of the old moderate point and the distinct candidate for a
resolvable finite-coupling comparison. The exact microscopic dimension
remains nine; a logical cell is not counted as a physical site.

`port2_mp.py` independently reconstructs the literal charged one-cell
Hamiltonian and diagonalizes its exact charge blocks (at most 18 states
for n=2). Its tensor spectral sum gives the full two-cell resolvent
without constructing a large high-precision inverse. It evaluates the
coefficient exactly in g and to second order in lambda, and performs
scalar/quadratic/quartic subtraction before conversion to double.

`effective_chain.py` embeds the resulting complete finite-g
port-second-order Fock operator in periodic chains of at least three cells.
It retains every interaction matrix element, reports one-body symbols
separately, and resolves charge-sector spectra. It is an effective-model
calculation, not the microscopic chain and not a central-charge fit.
The companion literal script supplies the exact finite-coupling
comparison. Output files are written only on explicit invocation. The
auditor independently derived the even-N antiperiodic / odd-N periodic
fermion boundary convention used by the discrete-mode control and
checked the high-precision single-cell rules and pair-source formula.

The scripts were syntax-checked locally. The manager runs numerical
validation on IAS, including 60/80-digit agreement and a direct comparison
with the literal pair coefficient. The local Python environments lack
mpmath; no unreported local many-body run was used to populate results.
