import sys; sys.path.insert(0,'/tmp/audit/sweep2/c')
from mychk import gate_set, conditions
b = lambda xs: [int(x, 2) for x in xs]
cases = [
 ('d3 thermo r9', 4, (0,1,2,3), {}, b(['0001','0011','0111']), 0, 9),
 ('d4 thermo r11', 5, (0,1,2,3,4), {}, b(['00001','00011','00111','01111']), 0, 11),
 ('d5 r12', 5, (0,1,2), {3:0,4:1}, b(['000','010','011','100','110']), -2, 10),
 ('d6 r12', 5, (0,1,2), {3:0,4:1}, None, -2, 10),
 ('d7 r13 known', 6, (0,1,2), {3:0,4:0,5:1}, [a for a in range(8) if a != 1], -1, 12),
 ('d8 r14 known', 6, (0,1,2,3), {4:0,5:1}, b(['0000','0100','0110','0111','1000','1010','1100','1110']), -2, 12),
 ('d8 r14 sanity-found', 6, (0,1,2,3), {4:0,5:1}, b(['0000','0001','0011','1000','1001','1100','1101','1110']), -2, 12),
 ('d8 r13 known alph, window cut left', 6, (0,1,2,3), {4:0,5:1}, b(['0000','0100','0110','0111','1000','1010','1100','1110']), -1, 12),
 ('d8 r13 known alph, window cut right', 6, (0,1,2,3), {4:0,5:1}, b(['0000','0100','0110','0111','1000','1010','1100','1110']), -2, 11),
]
import json
d6 = json.load(open('/home/user/cd-conjecture/contrib/qubit_range3_20261210/compiler/designs.json'))
for x in d6:
    if x['d'] == 6: cases[3] = ('d6 r12', 5, (0,1,2), {3:0,4:1}, b(x['alphabet']), -2, 10); print('d6 alph', x['alphabet'], x['pattern'])
for name, l, D, cst, A, s, e in cases:
    T = gate_set(l, list(D), cst, A, s, e); res = conditions(l, list(D), e - s, s, T)
    print(name, 'r=%d' % (e - s), {k: v for k, v in res.items()})
