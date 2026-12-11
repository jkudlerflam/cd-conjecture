import sys; sys.path.insert(0,'/home/user/cd-conjecture/contrib/d4_multicritical_20261211/constructions_species')
import numpy as np
from species import inchworm, species
p=[0.733,-0.223,-0.783,-0.201,-1.0,-0.007,-2.004,-0.075,-0.185,-0.917,-0.994,1.392,0.425,0.064,-0.075,0.392]
h=inchworm(p)
for L in (12,14,16,18):
    o,E,C=species(h,L,4)
    E1min=E[1].min()
    print(L,[(r['n'],r['K'],round(r['e'],4),r['bound'],round(r['gap'],4)) for r in o])
    print('   E3(pi)=%.4f E3min=%.4f C3min=%.4f 3*E1min=%.4f  E4min-E3(pi)-E1min=%.4f'%(E[3][L//2],E[3].min(),C[3].min(),3*E1min,E[4].min()-E[3][L//2]-E1min))
