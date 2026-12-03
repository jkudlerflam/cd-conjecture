"""Convergence of the bulk blocks in segment length K and in Db.  [numerical]

For n with finite-Db block files for K = 3 and K = 4 (finite_blocks.py), compare the
middle-cell blocks M = eps[1,1], T_1 = eps[1,2] (relative to max|T_1|), the mirror pair
eps[1,2] vs eps[2,3] (K = 4), and report T_2 = eps[1,3] (K = 4).  For every available
(n, K, Db) also compare Db^2 x blocks with the leading coefficient of blocks_leading.
Usage: python3 convergence.py n
"""
import json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def eps(n, K, Db):
    fn = os.path.join(HERE, "data", "blocks_n%d_K%d_Db%g.json" % (n, K, Db))
    if not os.path.exists(fn):
        return None
    return np.array(json.load(open(fn))["eps"])


def main(n):
    blk = lambda e, a, b: e[a * n:(a + 1) * n, b * n:(b + 1) * n]
    lead = os.path.join(HERE, "data", "blocks_n%d_K3_leading.json" % n)
    lead = json.load(open(lead)) if os.path.exists(lead) else None
    rows = []
    for Db in (3200.0, 800.0, 200.0, 50.0):
        row = dict(n=n, Db=Db)
        e3, e4 = eps(n, 3, Db), eps(n, 4, Db)
        if e3 is not None:
            u = abs(blk(e3, 1, 2)).max()
            row["K3_T01_vs_T12"] = float(abs(blk(e3, 0, 1) - blk(e3, 1, 2)).max() / u)
            if lead is not None:
                ML, TL = np.array(lead["M"]), np.array(lead["T"][0])
                uL = abs(TL).max()
                row["Db2_M_minus_leading"] = float(abs(Db ** 2 * blk(e3, 1, 1) - ML).max() / uL)
                row["Db2_T1_minus_leading"] = float(abs(Db ** 2 * blk(e3, 1, 2) - TL).max() / uL)
            row["T1_last_column"] = float(abs(blk(e3, 1, 2)[:, -1]).max() / u)
        if e3 is not None and e4 is not None:
            u = abs(blk(e3, 1, 2)).max()
            row["K3_vs_K4_M11"] = float(abs(blk(e3, 1, 1) - blk(e4, 1, 1)).max() / u)
            row["K3_vs_K4_T12"] = float(abs(blk(e3, 1, 2) - blk(e4, 1, 2)).max() / u)
            row["K4_T12_vs_T23"] = float(abs(blk(e4, 1, 2) - blk(e4, 2, 3)).max() / u)
            row["K4_M11_vs_M22"] = float(abs(blk(e4, 1, 1) - blk(e4, 2, 2)).max() / u)
            row["K4_T2_over_T1"] = float(abs(blk(e4, 1, 3)).max() / u)
            row["K4_T2_last_col_zero"] = float(abs(blk(e4, 1, 3)[:, -1]).max() / u)
        rows.append(row)
        print(json.dumps(row))
    json.dump(rows, open(os.path.join(HERE, "data", "convergence_n%d.json" % n), "w"), indent=1)


if __name__ == "__main__":
    main(int(sys.argv[1]))
