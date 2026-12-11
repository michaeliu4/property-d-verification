"""Exact bounded check of the local statements in proof.md. Python 3.9+."""
from itertools import combinations, permutations
from collections import Counter
from functools import lru_cache

def check(ok,*info):
    if not ok:
        raise ArithmeticError(info)

O=(0,0)
M=(1,0)
T={k:frozenset([O,M,(2,0),(0,1),(1,1),w])
   for k,w in [('C',(0,2)),('D',(1,2)),('E',(1,-1))]}

def sub(a,b):
    return a[0]-b[0],a[1]-b[1]

def add(a,b):
    return a[0]+b[0],a[1]+b[1]

def width(B):
    return max(max(a[i] for a in B)-min(a[i] for a in B) for i in (0,1))

def det(a,b,c):
    return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])

@lru_cache(None)
def size(B):
    return len({add(a,b) for a,b in combinations(B,2)})

def edit(B,y,x):
    return (B-{y})|{x}

def main(p,k):
    B=T[k]
    check(all(size(B-{y})>=8 for y in B))
    Q={sub(add(a,b),c) for a,b,c in permutations(B,3)}-B
    @lru_cache(None)
    def prop(C):
        check(len(C)==6)
        # Only called on subsets of sets certified of width <=4 below.
        # Z is two-row, G is certified good, all other symbols are candidates.
        for a,b in combinations(C,2):
            if len({det(a,b,c)%p for c in C})<=2:
                return 'Z'
        n=size(C)
        if n>=13: return 'G'
        q=sum(1 for a,b,c in combinations(C,3) if det(a,b,c)%p==0)
        if (n,q)==(11,2): return 'E'
        check(n==12 and 0<=q<=3,p,C,n,q)
        return 'ARDC'[q]
    @lru_cache(None)
    def dirs(C):
        # Slopes of triple lines. Use p as the symbol for infinity.
        def slope(a,b):
            u,v=sub(a,b)
            return v*pow(u,-1,p)%p if u else p
        return frozenset(slope(a,b) for a,b,c in combinations(C,3)
                         if det(a,b,c)%p==0)
    V=set(B)
    for x in Q:
        check(width(B|{x})<=4)
        types={prop(edit(B,y,x)) for y in B}
        check('G' in types,p,k,x,types)
        if types-set('GZ'):
            V.add(x)
    check(width(V)<=4)
    check(prop(B)==k)
    @lru_cache(None)
    def compatible(C,D):
        for x in C-D:
            for y in D-C:
                a=prop(edit(C,x,y))
                if a=='Z': continue
                b=prop(edit(D,y,x))
                if b!='Z' and 'G' in (a,b):
                    return False
        return True
    pool=[]
    for s in combinations(sorted(V),6):
        C=frozenset(s)
        if C!=B and size(C)<=12 and prop(C)!='Z' and compatible(B,C):
            pool.append(C)
    A=[C for C in pool if prop(C)=='A']
    if k=='C':
        check(not A)
    else:
        z=(2,-1) if k=='D' else (-1,2)
        check(A==[edit(B,M,z)],p,k,A)
        # A clique containing the seed and an arc lies in one of the two groups.
        rs=[(2,1),(3,1),(1,-1)] if k=='D' else [(1,2),(-1,0)]
        ys=[O,(1,2)] if k=='D' else [(1,-1),(2,0)]
        R={edit(B,M,r) for r in rs}
        H={edit(B,y,z) for y in ys}
        G={C for C in pool if C!=A[0] and compatible(C,A[0])}
        check(G==R|H)
        check(all(prop(C)=='R' for C in R))
        check(all(prop(C) in 'DE' for C in H))
        check(all(not compatible(C,D) for C in R for D in H))
    counts=Counter()
    def test(L):
        common=frozenset.intersection(*(dirs(C) for C in L))
        union=frozenset.union(*(dirs(C) for C in L))
        if common:
            counts['common']+=1
        elif any(prop(C)=='R' for C in L):
            # All non-R members have both directions, and each R has one.
            check(union=={0,p},p,k,L)
            check(all(dirs(C)==union for C in L if prop(C)!='R'),p,k,L)
            counts['R']+=1
        else:
            check(len(union)==3,p,k,L,union)
            counts['triangle']+=1
    def cliques(L,remaining):
        test(L)
        for j,C in enumerate(remaining):
            cliques(L+[C],[D for D in remaining[j+1:] if compatible(C,D)])
    cliques([B],[C for C in pool if prop(C)!='A'])
    print(p,k,len(Q),len(V),*[sum(prop(C)==a for C in pool) for a in 'ARCDE'],
          *[counts[a] for a in ['common','R','triangle']],flush=True)
    prop.cache_clear()
    compatible.cache_clear()
    dirs.cache_clear()

if __name__=='__main__':
    print("p seed |Q| |V| A R C D E common split_R triangle")
    for p in [11,13,17,19,23,29,31,37]:
        for k in T:
            main(p,k)
    print("All local checks passed.")
