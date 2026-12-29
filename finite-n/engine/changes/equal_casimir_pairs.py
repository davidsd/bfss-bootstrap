# equal-quadratic-Casimir pairs among irreps allowed by dominance (a superset of what occurs in the open contents)
from fractions import Fraction as Q
from itertools import product, combinations
def su(N, n):
    # dominant weights <= n*theta: partitions-like l (sum 0) with partial sums <= n, integral (root lattice)
    out=[]
    def rec(p, last, s):
        if len(p)==N-1:
            x=-s
            if x<=last: out.append(tuple(p)+(x,))
            return
        for v in range(last, -n-1, -1):
            if s+v<=n and s+v>=0: rec(p+[v], v, s+v)
    rec([], n, 0)
    return out
def su_c2(l):
    N=len(l); return sum(Q(x)*(x+N+1-2*(i+1)) for i,x in enumerate(l))
def su_c3(l):
    N=len(l); return sum((Q(x)+Q(N+1-2*(i+1),2))**3 for i,x in enumerate(l))
dyn=lambda l: tuple(int(l[i]-l[i+1]) for i in range(len(l)-1))
for N in (2,3,4):
    seen=False
    for n in range(1,9):
        d={}
        for l in su(N,n):
            if any(sum(l[:k])<0 for k in range(1,N)): continue
            d.setdefault(su_c2(l),[]).append(l)
        P=[(dyn(a),dyn(b), 'cubic^2 differs' if su_c3(a)**2!=su_c3(b)**2 else 'CUBIC^2 EQUAL') for v in d.values() for a,b in combinations(v,2) if dyn(a)!=dyn(b)[::-1]]
        print('SU(%d) n=%d adjoint letters (block level %d, L=%d..%d):'%(N,n,n,2*n,2*n+1), len(P), P[:6])
# Spin(9): orthogonal coordinates in halves; rho=(7,5,3,1)/2
rho=[Q(7,2),Q(5,2),Q(3,2),Q(1,2)]
def b4(nv,ns):
    b=[Q(nv)+Q(ns,2), Q(nv)+Q(ns), Q(nv)+Q(3*ns,2), Q(nv)+2*Q(ns)]
    off=Q(ns%2,2); out=[]
    m=int(b[0]*2)+2
    vals=[off+k for k in range(0,m)]
    for a in vals:
        if a>b[0]: break
        for c in vals:
            if c>a or a+c>b[1]: break
            for e in vals:
                if e>c or a+c+e>b[2]: break
                for g in vals:
                    if g>e or a+c+e+g>b[3]: break
                    out.append((a,c,e,g))
    return out
bd=lambda l:(int(l[0]-l[1]),int(l[1]-l[2]),int(l[2]-l[3]),int(2*l[3]))
found={}
for nv in range(0,9):
    for ns in range(0,6):
        h=Q(nv)+Q(3*ns,2)
        if h>8: continue
        d={}
        for l in b4(nv,ns): d.setdefault(sum(x*(x+2*r) for x,r in zip(l,rho)),[]).append(l)
        for v in d.values():
            for a,b in combinations(v,2):
                k=tuple(sorted((bd(a),bd(b))))
                if k not in found or h<found[k][0]: found[k]=(h,nv,ns)
print('Spin(9): pairs by lowest open level (L = 2 x that), content (vectors, spinors)')
for k,(h,nv,ns) in sorted(found.items(), key=lambda t:(t[1],t[0])): print('  L>=%s'%(2*h), k, 'V^%d S^%d'%(nv,ns))
