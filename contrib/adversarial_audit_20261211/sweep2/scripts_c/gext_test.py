# validation: gext with g forced to G0 only must agree with mychk on minimal gate; and known r=9 d=3 hit must be SAT.
import sys; sys.path.insert(0,'/tmp/audit/sweep2/c')
from gext import gext
print(gext(4,(0,1),{2:0,3:1},[0b00,0b10,0b11],-2,7,True))   # thermometer d=3 r=9 hit from myenum
print(gext(4,(0,1),{2:0,3:1},[0b00,0b10,0b11],-2,6,False))  # r=8 pair-SAT frame from cons_probe
