"""Variant of lanes_search.py with labels k in {2, 3, 4} (no single-particle objects), cap 20000 states.
Reports joint statistics of (mobile k=2..4, exchange of every pair reachable, protection of every pair)."""
import itertools, json
import lanes_search as m

if __name__ == '__main__':
    INF = m.INF; stats = {}; hits = []; protect_mobile = []
    for vals in itertools.product(m.VALS, repeat=m.NO - 1):
        e = (0,) + vals
        if e[m.ORB[(0, 1)]] >= INF or e[m.ORB[(1, 1)]] >= INF: continue
        for mv in itertools.product((0, 1), repeat=3):
            if not mv[1] and not mv[2]: continue
            r = m.test(e, mv, pairs=((2, 3), (2, 4), (3, 4)), K=(2, 3, 4))
            if r is None: continue
            mob = r['mobile2'] and r['mobile3'] and r['mobile4']
            pas = r['pass23'] and r['pass24'] and r['pass34']
            pro = r['protect23'] and r['protect24'] and r['protect34']
            key = str((mob, pas, pro)); stats[key] = stats.get(key, 0) + 1
            if pas and pro:
                hits.append(dict(e=e, mv=mv, res=r)); print('HIT', e, mv, r, flush=True)
            if mob and pro:
                protect_mobile.append(dict(e=e, mv=mv, res=r)); print('MOBILE+PROTECTED', e, mv, r, flush=True)
    print('stats (mobile234, exchange all pairs, protect all pairs):', stats)
    json.dump(dict(stats=stats, hits=hits, protect_mobile=protect_mobile), open('data_lanes_search2.json', 'w'), indent=1)
