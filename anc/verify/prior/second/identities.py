"""Prism identities and finite local checks. Run with assertions on."""
import itertools as it
from math import comb
from sympy import symbols, Matrix, Rational, cancel, expand, Poly
from sympy.polys.matrices import DomainMatrix
from sympy import GF
u,v,X,Y,T=symbols('u v X Y T')
A=u*(u*u-1); B=v*(v*v-1)
F=[u*A,4*v*A,6*u*v*(u*v+1),4*u*B,v*B]
R=[A,-2*A,-3*u*v*(u+v),-2*B,B]
a=[(f+T*r)/comb(4,i) for i,(f,r) in enumerate(zip(F,R))]
cat=Matrix(3,3,lambda i,j:a[i+j]).det()
assert expand(expand(cat).coeff(T,1)-Rational(3,2)*u**3*v**3*(u+v)**3)==0
print('Arc catalecticant identity verified.')
def form(c):
    return sum(x*X**(4-i)*Y**i for i,x in enumerate(c))
F1,R1=[form(row).subs(u,1) for row in (F,R)]
assert expand(F1+2*R1-(v+2)*B*Y**4)==0
assert expand(R1+3*v*(v+1)*Y**2*(X+(v-1)*Y/3)**2-(B+v*(v+1)*(v-1)**2/3)*Y**4)==0
print('R pencil normal form verified.')
def opposite(row):
    q=expand(form(row).subs({u:u/(1-v),v:v/(1-v),Y:(1-v)*Y-u*X},simultaneous=True))
    return [cancel(q.coeff(X,4-i).coeff(Y,i)) for i in range(5)]
M=Matrix([F,R,opposite(F),opposite(R)])
expected=-72*u**2*v**3*(u+1)**2*(u+v)**2*(2*u+v)*(u+v-1)/(v-1)
assert cancel(M[:,[0,1,3,4]].det(method='domain-ge')-expected)==0
N=M.subs(v,-2*u).applyfunc(cancel)
assert N.rank()==3
assert cancel(N[[0,1,3],[0,1,2]].det()+72*u**5*(u-1)*(u+1)**2)==0
assert expand((form(F)+2*u*form(R)).subs(v,-2*u)-12*u**2*(u**2-1)*X**2*(Y-X/2)**2)==0
print('Opposite-sign exceptional minor and common middle form verified.')
print('Opposite-sign minor and generic rank three at v=-2u verified.')
def dims(pts,k,p):
    sums=sorted(set(tuple(sum(q)%p for q in zip(*C)) for C in it.combinations(pts,k)))
    K=GF(p)
    rows=[[x**(d-i)*y**i for x,y in sums] for d in range(5) for i in range(d+1)]
    lo=DomainMatrix.from_list(rows[:10],K)
    high=DomainMatrix.from_list(rows[10:],K)
    L=(lo.nullspace()*high.transpose()).to_Matrix()
    L=Matrix(L.rows,5,lambda i,j:(L[i,j]*comb(4,j))%p)
    return len(sums),lo.rank(),L
def rk(L,p):return DomainMatrix.from_list(L.tolist(),GF(p)).rank()
def triples(S,p):return [(a,b,c) for a,b,c in it.combinations(S,3) if ((b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]))%p==0]
p=11
b=(0,1); c=(2,7); a=(1,0)
add=lambda a,b:tuple((i+j)%p for i,j in zip(a,b))
E=[(0,0),a,c,add(a,c),b,add(b,c),add(b,(-2,-7))]
P=E[:6]; Q=E[:5]+[E[-1]]
assert not triples(P,p) and not triples(Q,p) and len(triples(E,p))==1
U=dims(P,2,p)[2]; V=dims(Q,2,p)[2]
assert [rk(L,p) for L in [U,V,U.col_join(V)]]==[2,2,3]
print('Opposite completions at p=11:',E)
print('Collinear triples:',triples(E,p))
print('Both arc pencils dimension 2. Joint span has dimension 3.')
for k in [2,3]:
    size,h3,L=dims(E,k,p)
    print('Septet',k,'choices, number of sums, cubic rank and quartic increment:',size,h3,rk(L,p))
for p in (7,11,13,17,19,23,29,31,37,41,43):
    for z in range(2,p):
        D=[(0,0),(1,0),(z,0),(0,1),(1,1),(z,p-1)]
        size,h3,L=dims(D,2,p)
        special=z in {2,p-1}
        assert (size,h3,rk(L,p),len(triples(D,p)))==((11,10,1,2) if special else (12,10,2,1))
print('Collinear prisms checked at all primes from 7 through 43 for every z.')
for w in [(0,2),(1,2),(1,-1)]:
    D=[(0,0),(1,0),(2,0),(0,1),(1,1),w]
    size,h3,L=dims(D,2,11)
    H=DomainMatrix.from_list(L.tolist(),GF(11)).rref()[0].to_Matrix()
    print('p=11 exceptional sextet with w=',w,'quartic basis rows mod 11 (X^4 first):',H.tolist())
# Final elimination in local fact 4 of the intersecting-lines proof.
s=symbols('s')
J=-3*(3+s)/2
r=3*(1-s)*(3+s)/2
q=(1-s)*(7+3*s)/2
assert expand(2*r+(1-s)*(-3-J)+6*q-9*q)==0
print('Pairing calculation final identity verified.')
checks=[
  ((0,2),[([1,-2,1,-1,1,1,-1,1,-2,1,0,0],X**2*Y**2-X*Y**3),([2,-3,1,-2,0,3,-1,3,-3,0,-1,1],X**3*Y-X*Y**3)]),
  ((1,2),[([0,1,-3,3,-1,-1,3,-3,1,0,0,0],X*Y**3),([0,1,-2,1,0,-2,4,-2,0,1,-2,1],X**2*Y**2)]),
  ((1,-1),[([0,1,-2,1,0,-2,4,-2,1,-2,1],X**2*Y**2)])]
for w,L in checks:
    pts=[(0,0),(1,0),(2,0),(0,1),(1,1),w]
    S=sorted({(a+c,b+d) for (a,b),(c,d) in it.combinations(pts,2)})
    for vec,symbol in L:
        assert len(vec)==len(S)
        for i in range(4):
            for j in range(i+1):
                assert not sum(t*x**j*y**(i-j) for t,(x,y) in zip(vec,S))
        assert not expand(sum(t*(x*X+y*Y)**4 for t,(x,y) in zip(vec,S))-24*symbol)
print('All five integer moment vectors for the fixed-divisor calculation verified.')
