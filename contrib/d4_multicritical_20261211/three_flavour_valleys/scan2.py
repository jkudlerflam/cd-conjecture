"""Coarse hz scan, 4-site cell, chi=32: python scan2.py J dl V hz1,hz2,..  (V = ZZ coefficient Vzz)"""
import sys, json, subprocess
J, dl, V, hzs = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4].split(',')
for hz in hzs:
    out = subprocess.run(['python', 'fes.py', 'tfv', f'J={J}', f'dl={dl}', f'V={V}', f'hz={hz}', 'init=0,0,0,0', 'chis=32'],
                         capture_output=True, text=True).stdout
    r = json.loads(out.splitlines()[0])
    print(json.dumps(dict(J=float(J), dl=float(dl), V=float(V), hz=float(hz), E=r['E'], Smean=r['Smean'], xi=r['xi'], dens=r['dens'], t=r['t'])), flush=True)
