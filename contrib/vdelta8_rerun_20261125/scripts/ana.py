"""Central-quarter estimator of REPORT 9.212 (ana_obc.py), on C190-format json output (S profile) -- for tuning and production.
Sbar = mean S(l), |l - L/2| <= L/8 ; X = (1/6) ln[(2L/pi) sin(pi l/L)] same mean; c = dSbar/dX."""
import json,glob,sys,os,re
import numpy as np
def Xl(L):
    l=np.arange(1,L); return l,np.log(2*L/np.pi*np.sin(np.pi*l/L))/6
def sbar(S,L,win=0.125):
    l,X=Xl(L); m=np.abs(l-L/2)<=win*L; return np.asarray(S)[m].mean(), X[m].mean()
def slope(S1,L1,S2,L2):
    a,x=sbar(S1,L1); b,y=sbar(S2,L2); return (b-a)/(y-x)
def prof(S,L):
    l,X=Xl(L); s=(l>=L/8)&(l<=7*L/8); return np.polyfit(X[s],np.asarray(S)[s],1)[0]
def ladder(fn):
    """per chi: last sweep at that chi -> (E_phys, Sprof, trunc, dE, dSmid (last two sweeps at this chi), n_mid)"""
    j=json.load(open(fn)); h=[x for x in j['hist'] if 'Sprof' in x]; out={}
    L=j['cfg']['L']
    for k,x in enumerate(h):
        prev=h[k-1] if k and h[k-1]['chi']==x['chi'] else None
        out[x['chi']]=dict(E=x['E_phys'],S=np.array(x['Sprof']),tr=x['trunc'],res=x['res_max'],n=x['n_mid'],
             dE=abs(x['E']-prev['E']) if prev else np.nan, dS=abs(x['Sprof'][L//2-1]-prev['Sprof'][L//2-1]) if prev else np.nan, nsw=sum(1 for y in h if y['chi']==x['chi']))
    return j,L,out
