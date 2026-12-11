import sys,json
for line in sys.stdin:
    try: r=json.loads(line)
    except: print(line, end=''); continue
    print(r['d'],r['L'],r['bond'],'herm',r['herm_err'],'legdim',r['legal_dim'],'pen0<=>legal',r['zero_pen_iff_legal'],'coup',r.get('legal_illegal_coupling'),'spec',r.get('legal_vs_parent'),'gap/spread vs Lam/spread',{round(float(k)/r['spread'],2):round(v/r['spread'],3) for k,v in r['lowest_illegal_minus_E0'].items()})
