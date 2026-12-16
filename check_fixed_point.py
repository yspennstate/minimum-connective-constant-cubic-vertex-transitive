"""Run python3 -B -I -S check_fixed_point.py. Exact rational identities, no seed."""
from fractions import Fraction as Q
from itertools import permutations
from math import comb
if not __debug__:raise SystemExit('Run without -O')
def boundary(r):
    p=[(9-r)/40,(13+3*r)/40,(18-2*r)/40]
    q=[(11+9*x)/21 for x in p]
    v=-(22+r)/10
    b=[(5-r)/20,(8+r)/10,(r-23)/20]
    F=[3,4,0]
    assert sum(p)==1 and sum(q)==2 and 0<p[0]<=p[1]<=p[2]==2*p[0]
    G=sum(z*z*x*y for z,x,y in zip(F,p,q))
    t=[x*(1-y) for x,y in zip(p,q)]
    G+=F[0]*F[1]*(t[0]+t[1]-t[2])
    E=sum(x*(v-u)**2 for x,u in zip(p,b))
    trial=sum(2*x*z*(u-v) for x,z,u in zip(p,F,b))
    for i,j in permutations(range(3),2):
        a=p[j]*b[i]
        E+=p[j]*(b[i]-a)**2
        E+=sum(w*a*a for k,w in enumerate(p) if k!=j)
    h=[(18*p[i-1]*p[i-2]+1-2*p[i])/42 for i in range(3)]
    diff=sum(h[i]*(F[i-1]-F[i-2])**2-p[i]*(b[i]-v-F[i])**2
             -b[i]**2*sum(w*(1-w) for j,w in enumerate(p) if i!=j) for i in range(3))
    assert diff==trial-E-G
    a=[-3*p[0],4*p[1],12*p[2]]
    d=[sum(a)/3-w for w in a]
    assert sum(d)==0
    for i,j in permutations(range(3),2):
        if p[i]==2*p[j]:assert d[i]<2*d[j]
    for j in range(3):
        u=Q(1,100)
        shift=[x+(i==j)*u for i,x in enumerate(q)]
        off=[x*(1-y) for x,y in zip(p,shift)]
        G1=9*p[0]*shift[0]+16*p[1]*shift[1]+12*(off[0]+off[1]-off[2])
        assert G1-G==u*a[j]
    return 13440000*diff
if __name__=='__main__':
    print('One boundary interval, rational interpolation, no seed')
    T=[Q(j,2) for j in range(-2,3)]
    vals=[boundary(t) for t in T]
    coeff=[Q(0)]*5
    for x,y in zip(T,vals):
        P=[y]
        for t in T:
            if t==x:continue
            P=[(v-u*t)/(x-t) for u,v in zip(P+[0],[0]+P)]
        coeff=[a+b for a,b in zip(coeff,P)]
    assert coeff==[34075,-24780,112398,-28644,903]
    assert coeff[0]>abs(coeff[1]) and coeff[2]>abs(coeff[3]) and coeff[4]>0
    for j in range(-120,121):
        r=Q(j,120)
        assert boundary(r)==sum(v*r**i for i,v in enumerate(coeff))
    print('PASS raw branch energy and affine defect, 5 interpolation nodes and 241 controls')
    print('PASS 13440000 times difference, ascending coefficients',*[int(x) for x in coeff])
    print('PASS lower bound',Q(coeff[0]-abs(coeff[1]),13440000),'on [-1,1]')
    print('PASS inward direction for all active pairs, including both ties')
