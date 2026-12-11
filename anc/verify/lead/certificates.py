"""All-prime symbol witnesses and the two-centres audit. No external packages."""
from itertools import combinations,product
from math import comb
def require(t,*args):
    if not t:
        raise ValueError(args)
def add(a,b):
    return a[0]+b[0],a[1]+b[1]
def sums(B):
    return sorted({add(a,b) for a,b in combinations(B,2)})
def edit(B,a,b):
    return (B-{a})|{b}
O=(0,0)
M=(1,0)
J={O,M,(2,0),(0,1),(1,1)}
C,D,E=[J|{x} for x in [(0,2),(1,2),(1,-1)]]
def cube(base,V):
    return {tuple(base[j]+sum(bit*v[j] for v,bit in zip(V,bits)) for j in (0,1))
       for bits in product((0,1),repeat=4)}
def centres():
    a=M
    b=(0,1)
    c=(1,-1)
    for B,base,V,C2 in [(E,(1,-1),[a,a,b,b],(4,0)),(D,(1,0),[a,a,b,b],(4,2)),
                        (C,b,[a,b,b,c],(2,3)),(C,b,[a,a,b,c],(3,2))]:
        A=cube(base,V)
        require(A<=set(sums(B)),A-set(sums(B)))
        require(tuple(2*base[j]+sum(v[j] for v in V) for j in (0,1))==C2)
        if B!=C:require((C2[0]//2,C2[1]//2) in A)
    print('All four subset sum inclusions and doubled centres verified over Z.')
def checks(name,B,W,F,m):
    T=sums(B)
    require(len(W)==len(T))
    for i in range(4):
        for j in range(4-i):
            require(sum(w*x**i*y**j for (x,y),w in zip(T,W))==0,name,i,j)
    H=[comb(4,i)*sum(w*x**(4-i)*y**i for (x,y),w in zip(T,W)) for i in range(5)]
    require(H==[24*m*f for f in F],name,H,F,m)
    print(name,'symbols',F,'scalar',m,'weights',W)
def targets():
    z=(2,-1)
    yield 'D0',D,[0,0,1,-1,0]
    yield 'D1',edit(D,O,z),[0,0,1,-1,0]
    yield 'D2',edit(D,(1,2),z),[1,-2,1,0,0]
    yield 'DA',edit(D,M,z),[0,0,4,-4,1]
    z=(-1,2)
    yield 'E0',E,[0,0,1,0,0]
    yield 'E1',edit(E,(1,-1),z),[0,1,-2,1,0]
    yield 'E2',edit(E,(2,0),z),[0,1,-2,1,0]
    yield 'EA',edit(E,M,z),[1,0,-2,0,1]
witnesses={
'D0' : ([0, 0, 1, -2, 1, -1, 1, 1, -1, 1, -2, 1], 1) ,
'D1' : ([1, -2, 1, -1, 1, 1, -1, 0, 1, -2, 1, 0], 1) ,
'D2' : ([1, -2, -2, 0, 1, 4, 1, -2, -2, 0, 1], 1) ,
'DA' : ([0, 4, -8, 4, 1, -8, 10, -3, 4, -8, 4, 0], 1) ,
'E0' : ([0, 1, -2, 1, 0, -2, 4, -2, 1, -2, 1], 1) ,
'E1' : ([1, -1, -2, 1, 1, 1, 1, -2, -1, 1, 0, 0], 1) ,
'E2' : ([1, -1, -2, 1, 1, 0, 1, 1, -2, 0, -1, 1], 1) ,
'EA' : ([4, -3, -8, 4, 0, 4, 10, -8, -8, 4, 1, 0], 1) ,
}
if __name__=='__main__':
    centres()
    for name,B,F in targets():
        W,m=witnesses[name]
        require(1<=m<11)
        checks(name,B,W,F,m)
