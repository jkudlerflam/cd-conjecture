"""Launcher: python3 md8_launch.py product|seeded '<json>' out.json"""
import sys, json
if sys.argv[1] == "product":
    import run_dmrg as m
else:
    import seeded_dmrg as m
m.main(json.loads(sys.argv[2]), sys.argv[3])
