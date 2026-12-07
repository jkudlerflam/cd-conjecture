"""Eight-bit control tests from the two published seven-bit inputs."""
import json
from pathlib import Path

from rational_check import check


if __name__ == "__main__":
    prior = Path(__file__).resolve().parents[2] / "d7_seven_bit_retuning_20261203"
    rows = []
    for source, mass in (("witnesses/five_modes.json", "1.90892"), ("chiral/input_four.json", None)):
        point = json.loads((prior / source).read_text())
        if mass:
            point["mass"] = mass
        point["n"] = 8
        certificate = check(point, 384, 65, True)
        rows.append({"seven_bit_source":source, **{key:certificate[key] for key in
                     ("input","real_simple_roots","right_movers","minimum_abs_cell_speed_lower",
                      "minimum_pair_chord_lower","two_chart_cover")}})
    print(json.dumps(rows,indent=2))
