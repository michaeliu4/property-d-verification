"""Exact auxiliary arithmetic. Run with python3 check.py, with assertions enabled."""
from itertools import combinations, product
import sympy as s
from math import comb
u,v,X,Y,x,y=s.symbols('u v X Y x y')
A=u*(u*u-1);B=v*(v*v-1)
F=[u*A,4*v*A,6*u*v*(u*v+1),4*u*B,v*B]
R=[A,-2*A,-3*u*v*(u+v),-2*B,B]
mids=[(1,0),(0,1),(1,1)]
z=[v,u,-u-v]
# The falling factorials of total degree 3 or 4 vanish at the six reference points.
for d in (3,4):
    for i in range(d+1):
        def q(a,b):
            return comb(d,i)*s.ff(a,d-i)*s.ff(b,i)
        O=[];D=[]
        for a,b in mids:
            l=q(a+u,b+v);r=q(a-u,b-v)
            O.append((l-r)/2)
            D.append((l+r)/2-q(a,b))
        assert s.expand(sum(k*w for k,w in zip(z,O))+sum(D)+(F[i] if d==4 else 0))==0
        assert s.expand(sum(k*w for k,w in zip(z,D))+sum(O)-(2*R[i] if d==4 else 0))==0
print('Cubic and quartic moment table verified over Q[u,v].')
f=F[::-1];r=R[::-1]
D=s.Matrix(4,4,lambda i,j:sum(f[i+j+1-l]*r[l]-f[l]*r[i+j+1-l]
    for l in range(min(i,j)+1) if i+j+1-l<=4))
assert s.expand(D.det(method='domain-ge')-729*u**4*v**4*(u**2-1)**2*(v**2-1)**2*(u+v)**4*((u+v)**2-1)**2)==0
print('Bezout determinant (4) verified over Q[u,v].')
def change(c):
    form=s.expand(sum(t.subs({u:-u/v,v:1/v},simultaneous=True)*X**(4-i)*(u*X+v*Y)**i for i,t in enumerate(c)))
    return [s.cancel(form.coeff(X,4-i).coeff(Y,i)) for i in range(5)]
M=s.Matrix([F,R,change(F),change(R)])[:,1:]
assert s.cancel(M.det(method='domain-ge')-72*u**2*(u-1)*(u+v)*(v*v-1)**2*(u+v-1)**2)==0
print('Two-prism minor (5) verified by direct substitution over Q(u,v).')
for P in ((0,3),(1,3),(1,4)):
    for m in (2,3):
        for n in (range(1,3) if P!=(1,3) else (1,)):
            for J in combinations(range(5),3):
                if not set(P).issubset(J):continue
                T={2*(m+n)-sum(a)-j for a in product(P,repeat=n) for j in J}
                assert len(T & set(range(4*(m-1)+1)))>=2*m-1
for C in product(tuple(combinations(range(5),3)),repeat=3):
    assert 6 in set(map(sum,product(*C)))
print('Reduced order choices of exchange.md and all 1000 ordered triples verified.')
for h in range(3,41):
    for delta in range(h//2+1):
        for e in range(max(1,delta),h-delta+1):
            for r0 in range(delta+e,min(h,delta+e+1)+1):
                for t in range(h+1):
                    d=max(delta,(t+delta+1)//2,t+delta-h+e)
                    assert delta<=d<=min(h,t+delta)
                    assert d+min(d,h-e)>=t+delta and 2*d<=t+2*r0-e
                    # For fixed j the min in q is concave. Check endpoints.
                    for j in range(d,d+2*h-r0+1):
                        i=2*h+t-j
                        for q in (max(d,j-r0),j):
                            assert min(i,h-delta,3*h-delta-i)+min(q,h-e,3*h-e-q)>=h
print('Parallel-row width inequalities verified for all integer h from 3 to 40.')
