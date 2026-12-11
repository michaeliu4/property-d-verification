"""Separate finite verification of the compatibility lemma. No imports of the certificate.
Run python3 audit.py. Tested only in Python 3.12. No reliance on assert."""
from collections import Counter
from itertools import combinations,product
from functools import cache

def check(v,*data):
    if not v:
        raise RuntimeError(data)

def one(p,k,tail):
    def pt(*xy): return tuple(v%p for v in xy)
    def mod(P): return frozenset(pt(*x) for x in P)
    B=mod([(0,0),(1,0),(2,0),(1,1),(0,1),tail])
    inv={x:pow(x,-1,p) for x in range(1,p)}
    @cache
    def slope(a,b):
        x,y=(a[0]-b[0])%p,(a[1]-b[1])%p
        return y*inv[x]%p if x else p
    def pairs(F):
        return {pt(x+u,y+v) for (x,y),(u,v) in combinations(F,2)}
    @cache
    def info(F):
        D=set()
        for x in F:
            for s,num in Counter(slope(x,y) for y in F if y!=x).items():
                if num>=2:
                    D.add(s)
        for s in D:
            vals={x if s==p else (y-s*x)%p for x,y in F}
            if len(vals)<=2:
                return -1, None
        n=len(pairs(F))
        return (n, frozenset(D))
    def swap(F,x,y):return F-{x}|{y}
    @cache
    def small(F):
        return info(F)[0] in (11,12)
    def compatible(F,G):
        for x in F-G:
            for y in G-F:
                i=info(swap(F,x,y))[0]
                j=info(swap(G,y,x))[0]
                if min(i,j)>=0 and max(i,j)>=13:
                    return False
        return True
    def dim(F):
        # moment rank jump by column elimination on evaluations
        D=sorted(pairs(F))
        span={}
        for d in range(5):
            if d==4:rank=len(span)
            for j in range(d+1):
                a=[pow(x,j,p)*pow(y,d-j,p)%p for x,y in D]
                for i in range(len(a)):
                    if not a[i]:continue
                    if i in span:
                        z=a[i]
                        a=[(r-z*s)%p for r,s in zip(a,span[i])]
                    else:
                        span[i]=[r*inv[a[i]]%p for r in a]
                        break
        return len(span)-rank
    # Direct full plane extension search, no computed Q needed
    V=set(B)
    for x in set(product(range(p),repeat=2))-B:
        edits=[info(swap(B,y,x))[0] for y in B]
        check(max(edits)>=13,p,k,x,edits)
        if any(0<=n<=12 for n in edits):
            V.add(x)
    # Full subset search with pair count filter
    pool=[B]
    for t in combinations(sorted(V),6):
        F=frozenset(t)
        if F==B or len(pairs(F))>=13 or info(F)[0]<0:
            continue
        check(small(F),F)
        if compatible(B,F):pool.append(F)
    def signature(F):
        n,D=info(F)
        check(dim(F)==n-10,p,k,F)
        return {(11,2):'E',(12,0):'A',(12,1):'R',(12,2):'D',(12,3):'C'}[n,len(D)]
    T=list(map(signature,pool))
    check(T[0]==k)
    # independent graph using bit masks
    N=len(pool)
    edge=[0]*N
    for i,j in combinations(range(N),2):
        if compatible(pool[i],pool[j]):
            edge[i]|=1<<j
            edge[j]|=1<<i
    check(edge[0]==(1<<N)-2)
    if k=='C':check('A' not in T)
    else:
        z=pt(2,-1) if k=='D' else pt(-1,2)
        check(T.count('A')==1 and pool[T.index('A')]==swap(B,(1,0),z))
        R={(2,1),(3,1),(1,-1)} if k=='D' else {(1,2),(-1,0)}
        X={(0,0),(1,2)} if k=='D' else {(1,-1),(2,0)}
        r={pool.index(swap(B,(1,0),x)) for x in mod(R)}
        h={pool.index(swap(B,x,z)) for x in mod(X)}
        check(edge[T.index('A')]==1+sum(1<<i for i in r|h))
        check(all(T[i]=='R' and T[j] in 'DE' and not edge[i] & (1<<j) for i in r for j in h))
    # generate cliques by intersecting neighbour masks
    dirs=[sum(1<<d for d in info(F)[1]) for F in pool]
    hist=[0,0,0]
    axes=1+(1<<p)
    def dfs(avail,meet,join,R,axesOK):
        if meet:hist[0]+=1
        elif R:
            check(axesOK and join==axes)
            hist[1]+=1
        else:
            check(join.bit_count()==3)
            hist[2]+=1
        while avail:
            j=avail.bit_length()-1
            avail^=1<<j
            dfs(avail & edge[j],meet & dirs[j],join | dirs[j],R or T[j]=='R',
                axesOK and (T[j]=='R' or dirs[j]==axes))
    dfs(sum(1<<j for j in range(1,N) if T[j]!='A'),dirs[0],dirs[0],False,dirs[0]==axes)
    print(p,k,len(V),*(T[1:].count(c) for c in 'ARCDE'),*hist,flush=True)
if __name__=='__main__':
    print('p seed |V| A R C D E common split_R triangle')
    for p in [11,13,17,19,23,29,31,37]:
        for k,tail in zip('CDE',[(0,2),(1,2),(1,-1)]):
            one(p,k,tail)
