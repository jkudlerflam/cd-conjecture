import json,numpy as np,sys
D='/home/user/cd-conjecture/contrib/d4_starting_points_search_20261211/ladder_scoring/ladder_fd/data/'
for f in ['ent_m3_L24_004','ent_m3_L36_006','ent_m3_L36_004','ent_m3_L24_022','ent_m3_L36_033','ent_m3_L36_022']:
    d=json.load(open(D+f+'.json'));L=d['L'];S=d['S']
    ls=np.array(sorted(int(k) for k in S));Sv=np.array([S[str(l)]['S'] for l in ls])
    x=np.log(2*L/np.pi*np.sin(np.pi*ls/L))/6
    out=[]
    for off in range(3):
        sel=(ls>=L/6)&(ls%3==off)
        if sel.sum()>=2: out.append(round(np.polyfit(x[sel],Sv[sel],1)[0],3))
    print(f,'c per residue class l mod 3:',out)
# cross-size c_mid on single-label rho=1/6 and mixed rho=1/6
def Smid(f):
    d=json.load(open(D+f+'.json'));return d['S'][str(d['L']//2)]['S']
for a,b in [('ent_m3_L24_004','ent_m3_L36_006'),('ent_m3_L24_022','ent_m3_L36_033')]:
    c=6*(Smid(b)-Smid(a))/np.log(36/24)
    print('c_mid',a,b,round(c,3))
