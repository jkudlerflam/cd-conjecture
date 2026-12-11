import json,numpy as np
d=json.load(open('/home/user/cd-conjecture/contrib/d4_starting_points_search_20261211/search_su2/data/ent_8_12.json'))
ch=lambda L,l: np.log(L/np.pi*np.sin(np.pi*l/L))
for k,r in d.items():
    S8=[0]+r['S8']; S12=[0]+r['S12']
    est=lambda L1,l1,L2,l2: 3*((S12 if L2==12 else S8)[l2]-(S8 if L1==8 else S12)[l1])/(ch(L2,l2)-ch(L1,l1))
    print(k, 'half(8:4->12:6)=%.3f'%est(8,4,12,6), ' mod4-matched 8:4->12:4 = %.3f'%est(8,4,12,4), ' 8:2->12:6=%.3f'%est(8,2,12,6),' 8:2->12:2=%.3f'%est(8,2,12,2))
