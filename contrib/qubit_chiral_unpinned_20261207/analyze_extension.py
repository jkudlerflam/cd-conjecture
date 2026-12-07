"""Reconstruct the reported cut-entropy slopes and energy and chirality comparisons."""
import json
import math
from pathlib import Path
from statistics import mean
import sys


def mean_log_chord(length):
    cuts = range(3 * length // 8, 5 * length // 8 + 1)
    return mean(math.log((2 * length / math.pi) * math.sin(math.pi * cut / length)) / 6
                for cut in cuts)


def summarize(folder):
    records = [json.loads(path.read_text()) for path in sorted(folder.glob("L*_P*.json"))]
    stages = {(row["L"], row["parity"], stage["chi"]): stage
              for row in records for stage in row["stages"]}
    lengths = sorted({row["L"] for row in records})
    for chi in (32, 64, 96, 128):
        print(f"chi={chi}")
        previous = None
        for length in lengths:
            if not all((length, p, chi) in stages for p in (0, 1)):
                continue
            pair = [stages[length, p, chi] for p in (0, 1)]
            even, odd = pair
            parity = int(odd["energy"] < even["energy"])
            lower = pair[parity]
            tail = lower["corr"][-1]["C"]
            fixed = mean(point["C"] for point in lower["corr"] if 16 <= point["r"] <= 24)
            print(f"  L={length} lower P={parity} E={lower['energy']:.10f}"
                  f"  Eodd-Eeven={odd['energy'] - even['energy']:.4g}"
                  f"  Sbar={lower['Sbar']:.6f} C(L/2)={tail:.6f} mean_C(16..24)={fixed:.6f}")
            if previous is not None:
                earlier, state = previous
                slope = (lower["Sbar"] - state["Sbar"]) / (mean_log_chord(length) - mean_log_chord(earlier))
                energy_secant = (lower["energy"] - state["energy"]) / (length - earlier)
                print(f"    {earlier}->{length}: entropy slope={slope:.4f}, energy/site secant={energy_secant:.9f}")
            previous = length, lower
    for row in records:
        stage = row["stages"][-1]
        last = stage["history"][-1]
        print(f"L={row['L']} P={row['parity']} chi={stage['chi']} sweeps={len(stage['history'])}"
              f" E={stage['energy']:.10f} C(L/2)={stage['corr'][-1]['C']:.6f} Sbar={stage['Sbar']:.6f}"
              f" settled={last['settled']} dE={last['dE']:.2g} dS={last['dS']:.2g} dC={last['dC']:.2g}"
              f" discarded={last['discarded']:.2g} local_residual={last['max_local_residual']:.2g}"
              f" var/L={stage['variance'] / row['L']:.2g}")
    for parity in (0, 1):
        for earlier, later in zip(lengths, lengths[1:]):
            a, b = stages[earlier, parity, 128], stages[later, parity, 128]
            slope = (b["Sbar"] - a["Sbar"]) / (mean_log_chord(later) - mean_log_chord(earlier))
            print(f"chi=128 P={parity} {earlier}->{later}: entropy slope={slope:.4f}")


if __name__ == "__main__":
    folder = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("extension")
    summarize(folder)
