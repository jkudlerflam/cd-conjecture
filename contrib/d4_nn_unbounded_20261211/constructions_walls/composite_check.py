"""Can a composite of carrier letters traverse data without reading, at d=4?  (see D4_PORT.md, Lemma 2)

Alphabet {0,1,A,B}; data 0,1 frozen (no data-data off-diagonal term); reading = the conversion
A1 <-> B0 (carrier immediately left of the datum), the minimal charge-conserving reading of the
eight- and seven-state bonds.  Optionally also the mirror conversion 1A <-> 0B.
A composite word c_1..c_k over {A,B} crosses one datum b by k nearest-neighbour swaps (the only
way, since data never swap with data).  For every intermediate configuration we list conversion
opportunities, and ask whether the conversion product contains a nearest-neighbour pair that occurs
in none of the configurations needed for the composite's own motion or for ordinary single-carrier
operation ("fresh" pair).  Only a fresh pair can be given a large diagonal penalty that suppresses
the reading without suppressing the traversal itself.
Output: for each composite (k<=4), each direction, each datum: list of readings and whether ALL
readings have a fresh pair.  A composite is an energetic express candidate iff that holds for both
data values.
"""
import itertools, json, os
CONV = {('A', '1'): ('B', '0'), ('B', '0'): ('A', '1')}
CONV_MIRROR = {('1', 'A'): ('0', 'B'), ('0', 'B'): ('1', 'A')}

def pairs(word):
    return {(word[i], word[i+1]) for i in range(len(word)-1)}

def analyse(comp, mirror=False):
    conv = dict(CONV); conv.update(CONV_MIRROR if mirror else {})
    k = len(comp)
    # 'ordinary' pairs: single carriers passing data, ordinary reading products, composite internals
    ordinary = set()
    for s in 'AB':
        for b in '01':
            ordinary |= {(s, b), (b, s)}
    for b1 in '01':
        for b2 in '01':
            ordinary.add((b1, b2))
    ordinary |= pairs(comp)
    result = {}
    for b in '01':
        # leftward crossing: start  b c1..ck ; after j swaps: c1..cj b c(j+1)..ck
        confs = [comp[:j] + b + comp[j:] for j in range(k+1)]
        motion = set()
        for cf in confs:
            motion |= pairs(cf)
        reads = []
        for cf in confs:
            for i in range(len(cf)-1):
                pr = (cf[i], cf[i+1])
                if pr in conv:
                    new = cf[:i] + ''.join(conv[pr]) + cf[i+2:]
                    fresh = pairs(new) - motion - ordinary
                    reads.append((cf, new, sorted(fresh)))
        result[b] = reads
    ok = all(all(r[2] for r in result[b]) for b in '01')
    return ok, result

out = {}
for mirror in [False, True]:
    for k in range(1, 5):
        for comp in itertools.product('AB', repeat=k):
            comp = ''.join(comp)
            ok, res = analyse(comp, mirror)
            out[f"{'mirror+' if mirror else ''}{comp}"] = {'energetic_express_possible': ok,
                'readings': {b: [list(map(str, r[:2]))+[r[2]] for r in v] for b, v in res.items()}}
n_ok = sum(v['energetic_express_possible'] for v in out.values())
print('composites tested:', len(out), ' energetic-express candidates:', n_ok)
for key in ['AB', 'BA', 'AA', 'ABA']:
    print(key, out[key]['energetic_express_possible'], out[key]['readings'])
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'composite_checks.json'), 'w'), indent=0)
