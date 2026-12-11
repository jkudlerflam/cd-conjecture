"""Designs (Theorem B of ../lowerbound): words = data(3 bits) . sync; gate window = word k + data bits of word k+1."""
D7 = dict(name='d7', d=7, l=6, nd=3, rd=9,
          W=['000001', '010001', '011001', '100001', '101001', '110001', '111001'])
D8 = dict(name='d8', d=8, l=7, nd=3, rd=10,
          W=['0000001', '0010001', '0100001', '0110001', '1000001', '1010001', '1100001', '1110001'])
# small calibration designs from the same table (data bits = first nd bits)
D3 = dict(name='d3', d=3, l=4, nd=2, rd=6, W=['0001', '1001', '1101'])
D4 = dict(name='d4', d=4, l=5, nd=2, rd=7, W=['00001', '01001', '10001', '11001'])
D5 = dict(name='d5', d=5, l=5, nd=3, rd=8, W=['00001', '00101', '01101', '10001', '11001'])
D6 = dict(name='d6', d=6, l=5, nd=3, rd=8, W=['00001', '00101', '01101', '10001', '11001', '11101'])
DESIGNS = {x['name']: x for x in (D3, D4, D5, D6, D7, D8)}
