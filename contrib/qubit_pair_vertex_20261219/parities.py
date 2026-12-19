"""One ratio per probe across the 256-site even and odd states."""
from predict import read,fit,groups,predict,mixed,bound

tabs=[read("spans_"+name+"256.csv") for name in ("even","odd")]


def shared(orders,counts=None):
    rows=[((j,k),v) for j,tab in enumerate(tabs)
          for k,v in groups(tab,orders,counts)]
    lo,hi,r,s,active=fit(rows)
    print(orders,counts,len(rows),f"{lo:.10f} {hi:.10f} {r:.10g} {s:.10g}",active)
    return r,s


if __name__=="__main__":
    r=shared([2],[0])[0]
    s=shared([2],[2])[1]
    for a in [[2],[4],[2,4],[1,2,3,4]]:
        shared(a)
    for i,tab in enumerate(tabs):
        print("predict parity",i,"shared pairs")
        predict(tab,r,s)
        v=tabs[1-i]
        p=fit(list(groups(v,[2],[0])))[2]
        q=fit(list(groups(v,[2],[2])))[3]
        print("predict parity",i,"other pairs")
        predict(tab,p,q)
    ratio=round(r/s,8)
    rows=[z for tab in tabs for z in mixed(tab,ratio)]
    t,u,_=bound(rows)
    print("mixed",len(rows),"axis %.8f t %.10f lambda %.10f"%(ratio,t,u))
