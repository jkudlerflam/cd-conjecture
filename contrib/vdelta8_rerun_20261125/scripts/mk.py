import json,sys
def hz_lo(r,mueff):
    t2=1/(2*r); mu=mueff*t2+3/r
    return (mu-r)/2
def cfg(tag,model,hz,L,P,sched,final,init='rand:1',var=False,gauge='stag'):
    d=dict(tag=tag,model=model,gauge=gauge,hz=hz,L=L,P=P,init=init,gwin=32 if L<=64 else 48,variance=var,maxit=60,mmax=32,sched=sched,final=final)
    json.dump(d,open('cfg/%s.json'%tag,'w'))
if __name__=='__main__':
    for me in (-2.35,-2.25,-2.17,-2.09):
        cfg('t64_fam8_%g'%me,'fam8',hz_lo(8,me),64,0,
            [[32,1e-3,1e-5,2,30],[64,1e-4,1e-6,2,30],[128,1e-5,1e-7,2,30]],
            dict(chi=192,res_tol=1e-7,min_sweeps=2,max_sweeps=4,tolE=1e-8,tolS=1e-3,maxit=40))
        print(me,hz_lo(8,me))
