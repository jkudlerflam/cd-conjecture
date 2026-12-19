"""Recompute both response matrices in the real symmetry basis."""
from ring_real import PAIRS, NAMES, R, DELTA, block, reflect, partner, run
from pathlib import Path
import argparse
import csv
from tempfile import TemporaryDirectory
import numpy as np

HERE = Path(__file__).resolve().parent


def check_blocks():
    for L in (8,10,12):
        o = R.Orbits(L)
        reflection = reflect(o)
        for p in (0,1):
            b = R.Bonds(o,p,DELTA,1.783)
            for m in range(L):
                r,U,ids = block(b,reflection,m)
                h,index = b.block(m)
                assert np.array_equal(ids,index)
                assert np.max(abs((h@U-U@r).data),initial=0.)<1.e-11
                assert np.linalg.norm((U.getH()@U).toarray()-np.eye(len(ids)))<1.e-11
                other = b.block(partner(L,p,m))[0]
                np.testing.assert_allclose(np.linalg.eigvalsh(r.toarray()),
                                           np.linalg.eigvalsh(other.toarray()),atol=1.e-10,rtol=0.)
        print("length",L,"every parity and momentum transformation and partner spectrum checked")


def check_partners(currents,L):
    signs = [1,1,1,-1,-1]
    for (p,m,n,_),a in currents.items():
        b = currents[p,str(partner(L,int(p),int(m))),str(-int(n)),None]
        for i,j in PAIRS:
            key = NAMES[i]+"_"+NAMES[j]+"_"
            u = complex(float(a[key+"re"]),float(a[key+"im"]))
            v = complex(float(b[key+"re"]),float(b[key+"im"]))
            np.testing.assert_allclose(u,signs[i]*signs[j]*v.conjugate(),
                                       rtol=1.e-7,atol=1.e-7)


def test_data(path,L,tables=("stress","currents")):
    for h in (1772,1783):
        for name in tables:
            file = f"{name}_{L}_{h}.csv"
            def read(base):
                with (base/file).open() as f:
                    return {(r["parity"],r["m0"],r["n"],r.get("vmax")):r
                            for r in csv.DictReader(f)}
            old = read(HERE/name)
            new = read(path)
            if name=="currents":
                check_partners(old,L)
                check_partners(new,L)
            assert old.keys()==new.keys()
            for key,r in old.items():
                assert float(new[key]["residual"])<1.e-8
                columns = [a for a in r if a not in ("residual","edge")]
                ref = np.array([float(r[a]) for a in columns])
                now = np.array([float(new[key][a]) for a in columns])
                np.testing.assert_allclose(now,ref,rtol=1.e-7,atol=1.e-7)
    if len(tables)==2:
        print("length",L,"both fields, partner signs, all Gram entries, channel counts and energies agree")
    else:
        print("length",L,tables[0],"both fields, all available entries, labels and energies agree")


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--files",type=Path)
    parser.add_argument("--through",type=int,default=20)
    args = parser.parse_args()
    check_blocks()
    with TemporaryDirectory() as tmp:
        for L in range(8,args.through+1,2):
            if not args.files:
                for h in [1.772,1.783]:
                    run(L,h,20,Path(tmp),map)
            test_data(args.files or Path(tmp),L)
