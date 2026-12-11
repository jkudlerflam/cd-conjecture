import numpy as np
from r2_cfree_window import window
print("uniform vs delta:")
for dl in [0.08,0.1,0.125,0.15,0.1875,0.22,0.25,0.3]:
    print(dl, round(window((dl,dl,1,-1,1,1),nm=300,nk=1500)[0],3), flush=True)
print("D=0 period-2 surface, finer around best, dl=3/16:")
dl=3/16
for Je in [1.25,1.5,1.75,2.0,2.5]:
  row=[]
  for pe in [-2.5,-2.0,-1.8,-1.6,-1.4]:
    de=-pe*dl/Je
    row.append(round(window((dl,de,1,pe,1,Je),nm=300,nk=1500)[0],3))
  print(Je,row,flush=True)
