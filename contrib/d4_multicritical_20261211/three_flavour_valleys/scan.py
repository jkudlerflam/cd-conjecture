"""Coarse hz scan at fixed small chi: densities, S, xi.  python scan.py J dl hz1,hz2,... chi"""
import sys, json, subprocess
J, dl, hzs, chi = sys.argv[1], sys.argv[2], sys.argv[3].split(','), sys.argv[4]
for hz in hzs:
    out = subprocess.run(['python', 'fes.py', 'tfv', f'J={J}', f'dl={dl}', f'hz={hz}', f'chis={chi}'], capture_output=True, text=True).stdout
    r = json.loads(out.splitlines()[0])
    print(json.dumps(dict(J=float(J), dl=float(dl), hz=float(hz), chi=int(chi), E=r['E'], Smean=r['Smean'], xi=r['xi'], dens=r['dens'])), flush=True)
