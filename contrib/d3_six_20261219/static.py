"""Static gap and price verification for the six-crossing qutrit."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"d3_flat_wall_20261219"))
from axial import check
from flint import arb

if __name__=="__main__":
    check(arb(3)/4,arb(7)/25,[(4,"-0.481","-0.477")],500)
