import numpy as np, sw2
dl=3/16
for name,par in [("uniform",dict(d=(dl,dl),p=(1.0,-1.0),J=(1.,1.))),
                 ("p_e=-0.8",dict(d=(dl,dl),p=(1.0,-0.8),J=(1.,1.))),
                 ("d_e=0.1",dict(d=(dl,0.1),p=(1.0,-1.0),J=(1.,1.))),
                 ("J_e=1.2",dict(d=(dl,dl),p=(1.0,-1.0),J=(1.,1.2))),
                 ("p_e=-i",dict(d=(dl,dl),p=(1.0,-1j),J=(1.,1.))),
                 ("p_e=+1",dict(d=(dl,dl),p=(1.0,1.0),J=(1.,1.)))]:
    co=sw2.bulk(8,par)
    print(name, {k:np.round(v,4) for k,v in co.items() if abs(v)>1e-12})
