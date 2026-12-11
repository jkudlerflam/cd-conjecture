import json
rows=json.load(open('/home/user/cd-conjecture/contrib/d4_nn_unbounded_20261211/nogo/faces4.json'))
print('classes',len(rows),'max n_species',max(r['n_species'] for r in rows))
# composite label carriers: two looped colours a,b with a->b and b->a edges (free binary words), plus an unlooped wall species
ex=[]
for r in rows:
    E=set(r['edges']); Lam=r['looped']
    pairs=[(a,b) for a in Lam for b in Lam if a<b and f'{a}{b}' in E and f'{b}{a}' in E]
    if pairs and r['n_species']>=1 and r['rho']<4:
        ex.append((r['rho'],r['edges'],r['species'],pairs))
print('faces with free binary payload + wall species:',len(ex))
ex.sort()
for e in ex[:3]: print(e)
tgt=sorted(['00','01','10','11','02','20','12','21'])
for r in rows:
    pass
import itertools
perm_hits=[r for r in rows if len(r['edges'])==8 and r['n_species']>=1 and len(r['looped'])==2 and len(r['sccs'])==1]
print('8-edge single-SCC faces, 2 looped + species:',len(perm_hits))
for r in perm_hits[:4]: print(r['edges'],r['species'],r['rho'],r['entropy'])
