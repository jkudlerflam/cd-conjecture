"""Order-t^14 two-cell junction H4 for the chiral-family rails (a=4, w=1/2, termination 1, D=4^(n+4)) using
d8_fragility vertices/{junction,extract}.py unchanged (members added at run time; output redirected here).
Usage: python3 extract_chiral.py n [--prec=BITS]   -> data/model_chiralrail_n{n}.json
H4 does not depend on (u, chi): the controls fields in the output file are placeholders (ignore them)."""
import sys
from pathlib import Path
from flint import fmpq
HERE = Path(__file__).resolve().parent
V = HERE.parents[1] / "d8_fragility_20261211" / "vertices"
sys.path.insert(0, str(V))
import junction, extract  # noqa: E402

n = int(sys.argv[1])
prec = None
for a in sys.argv[2:]:
    if a.startswith("--prec="):
        prec = int(a.split("=")[1])
name = f"chiralrail_n{n}"
junction.MEMBERS[name] = dict(n=n, a=4, D=4 ** (n + 4), walk=fmpq(1, 2), termination=1)
extract.MEMBERS[name] = junction.MEMBERS[name]
extract.HERE = HERE / "data"
extract.main(name, check=(prec is None), prec=prec)
