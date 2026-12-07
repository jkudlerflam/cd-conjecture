"""Summarize the open-chain order, entropy, and parity splitting from pin.py."""

import json
import math
import sys
from pathlib import Path
from statistics import mean


def central_quarter(length):
    return range((3 * length + 7) // 8, (5 * length) // 8 + 1)


def chord(length):
    return mean(math.log(2 * length / math.pi * math.sin(math.pi * cut / length)) / 6
                for cut in central_quarter(length))


def central_entropy(row, length):
    return mean(row["entropy_profile"][cut - 1] for cut in central_quarter(length))


def summarize(states):
    pairs = {(state["L"], state["parity"], row["chi"]): row for state in states for row in state["stages"]}
    for chi in sorted({key[2] for key in pairs}):
        previous = None
        for length in sorted({key[0] for key in pairs}):
            if (length, 0, chi) not in pairs:
                continue
            even = pairs[length, 0, chi]
            odd = pairs.get((length, 1, chi))
            splitting = f"{odd['energy']-even['energy']:+.9f}" if odd else "unmeasured"
            sbar = central_entropy(even, length)
            print(f"chi={chi:3d} L={length:2d} even E={even['energy']:.10f} "
                  f"Eodd-Eeven={splitting} left q={even['order_profile'][0]:.6f} "
                  f"middle q={even['q_mid']:.6f} five-middle q={even['q_central5']:.6f} "
                  f"middle S={even['entropy_mid']:.6f} mean central S={sbar:.6f}")
            if previous:
                left, earlier = previous
                print(f"  {left}->{length} mean central entropy slope={(sbar-earlier)/(chord(length)-chord(left)):.4f}")
            previous = length, sbar
    for state in states:
        length = state["L"]
        last = state["stages"][-1]
        print(f"L={length} parity={state['parity']} chi={last['chi']} E={last['energy']:.12f} "
              f"Sbar={central_entropy(last, length):.6f} qmid={last['q_mid']:.6f} "
              f"last dE={last['last_sweep_dE']:.2g} last dSmean={last['last_sweep_dSmean']:.2g} "
              f"discarded={last['last_sweep_max_trunc']:.2g} sweeps={last['sweeps']}")


if __name__ == "__main__":
    location = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("boundary_results.json")
    if location.is_dir():
        records = [json.loads(p.read_text()) for p in sorted(location.glob("L*_p*.json"))]
    else:
        records = json.loads(location.read_text())["states"]
    for eta in sorted({state["eta"] for state in records}):
        print(f"End-field strength {eta}")
        summarize([state for state in records if state["eta"] == eta])
