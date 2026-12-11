import sys, json
from collections import deque
cls=json.loads(sys.argv[1]); a=sys.argv[2]; b=sys.argv[3]; L=int(sys.argv[4]); cap=int(sys.argv[5])
nb={}
for c in cls:
    for x in c: nb[x]=[y for y in c if y!=x]
def bfs(s):
    s=s.ljust(L,'0'); seen={s}; dq=deque([s])
    while dq:
        u=dq.popleft()
        for i in range(L-1):
            for q in nb.get(u[i:i+2],()):
                t=u[:i]+q+u[i+2:]
                if t not in seen:
                    seen.add(t); dq.append(t)
                    if len(seen)>cap: return seen,False
    return seen,True
A,fa=bfs(a); B,fb=bfs(b)
print('sizes',len(A),fa,len(B),fb,'intersect',bool(A&B))
