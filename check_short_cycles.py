"""Run python3 -B -I -S check_short_cycles.py. Exact arithmetic, no seed."""
from fractions import Fraction as F
from itertools import combinations, product, permutations
from math import comb, prod
from collections import Counter

if not __debug__:
    raise SystemExit('run without -O')
z=F(113,184)

def chord(d):
    q=F(2,d)
    l=F((d-2)**2,d*(d*(d-2)+4))
    u=1-q-(d-2)*l
    assert 0<l<u<q and 15*l*l<q*q<15*u*u
    slope=16*l*(u-l)/(q*q-l*l)
    assert slope=={4:F(48,35),5:F(3024,1363)}[d]>1
    def H(s):return (q-s*s/q)**8
    # Verify the entire chord by homogeneous coefficients at s=(l*x+u*y)/(x+y).
    base=[q-l*l/q,2*(q-l*u/q),q-u*u/q]
    coeff=[1]
    for n in range(8):
        a=[0]*(len(coeff)+2)
        for i,v in enumerate(coeff):
            for j,w in enumerate(base):a[i+j]+=v*w
        coeff=a
    gap=[comb(15,j)*H(l)+(comb(15,j-1)*H(u) if j else 0)-v
         for j,v in enumerate(coeff)]
    assert gap[0]==gap[-1]==0 and all(v>0 for v in gap[1:-1])
    assert sum(gap)==2**16*((H(l)+H(u))/2-H((l+u)/2))
    print('PASS degree',d,'endpoints',l,u,'slope ratio',slope,
          'chord zeros 2, strictly positive interior coefficients',len(gap)-2)
    for v in (z,z-F(1,100000)):
        W=[v**(1+j)+v**(d+1-j) for j in range(1,d)]
        A,B=sorted(set(W))
        assert Counter(W)=={A:d-3,B:2} and A==v**3+v**(d-1) and B==v**2+v**d
        R=(d-3)*H(l)/A**7+(H(l)+H(u))/B**7
        corners=[(u,)+(l,)*(d-2)]
        def value(row,weights):return sum(H(s)/w**7 for s,w in zip(row,weights))
        assert max(value(t,W) for t in permutations(corners[0]))==R
        assert R<{4:F(991,1000),5:F(898,1000)}[d]
        # Test the effects of dropping each restriction.
        failure1=value(corners[0],[A]*(d-1))
        failure2=value([l]*(d-1),W)
        assert failure1>1
        print('PASS d',d,'z',v,'floor(10^6 R)',int(10**6*R),
              'min-weight floor',int(10**6*failure1),'no-sum floor',int(10**6*failure2))
        if d==5 and v==z:
            old=F(3,37)
            R0=2*H(old)/A**7+(H(old)+H(1-q-3*old))/B**7
            assert R0>1
            print('old quintic bound fails, floor',int(10**6*R0))
    # Check every labelled regular neighbourhood and marked pair.
    pairs=list(combinations(range(d),2))
    peak=trials=0
    for mask in range(1<<len(pairs)):
        edges=[e for k,e in enumerate(pairs) if (mask>>k)&1]
        deg=Counter(i for e in edges for i in e)
        if any(deg[i]!=deg[0] for i in range(d)) or deg[0]==d-1: continue
        assert deg[0]<=2
        for pair in pairs:
            f=[d*int(i in pair)-2 for i in range(d)]
            norm=sum(t*t for t in f)
            energy=sum((f[i]-f[j])**2 for i,j in edges)+sum(
                (d-deg[i])*t*t for i,t in enumerate(f))
            assert sum(f)==0 and norm==2*d*(d-2)
            assert energy==d*norm-2*d*d*int(pair in edges)+4*d*deg[0]
            assert F(norm**2,2*energy*d*d)>=l
            peak=max(energy,peak)
            trials+=1
    assert peak==2*(d-2)*d*d+8*d
    print('PASS d',d,'regular local energies',trials,'maximum for scaled charge',peak)

def expansions(d):
    # Complete base graph K_{d+1}, with deliberately varying local orders.
    # Each (v,w) is a port in the v-cycle, matched to (w,v).
    V=list(range(d+1))
    ports={}
    for v in V:
        t=[i for i in V if i!=v]
        if v%2:t[1],t[2]=t[2],t[1]
        if v%3:t.reverse()
        ports[v]=t
    def arc(v,i,j,sign):
        a,b=ports[v].index(i),ports[v].index(j)
        return [(v,ports[v][(a+sign*k)%d]) for k in range(1,1+(sign*(b-a))%d)]
    images=set()
    totals=Counter()
    equal=both=zero=0
    for initial in ports[0]:
        for m in range(1,d+1):
            for path in permutations(V[1:],m):
                if path[0]==initial:zero+=1
                prefix=min((arc(0,initial,path[0],s) for s in (1,-1)),key=len)
                assert z**(len(prefix)+1)>=z**d
                base=(0,)+path
                factors=[]
                for x,v,y in zip(base,base[1:],base[2:]):
                    j=(ports[v].index(y)-ports[v].index(x))%d
                    factors.append(z**(1+j)+z**(d+1-j))
                    if d==2*j:equal+=1
                total=0
                for signs in product((1,-1),repeat=m-1):
                    walk=[(0,initial)]+prefix+[(path[0],0)]
                    for x,v,y,s in zip(base,base[1:],base[2:],signs):
                        walk.extend(arc(v,x,y,s))
                        walk.append((y,v))
                    assert len(set(walk))==len(walk) and tuple(walk) not in images
                    images.add(tuple(walk))
                    projected=[0]
                    for (a,b),(c,e) in zip(walk,walk[1:]):
                        if a!=c:
                            assert (b,a)==(c,e)
                            projected.append(c)
                        else:assert (ports[a].index(b)-ports[a].index(e))%d in (1,d-1)
                    assert tuple(projected)==base
                    total+=z**(len(walk)-1)
                    totals[m]+=1
                assert total==z**(len(prefix)+1)*prod(factors)
                if len(set(factors))>=2:both+=1
    assert zero and both and bool(equal)==(d==4)
    print('PASS K'+str(d+1),'all initial ports, paths and arc choices',len(images),
          'by length of base path',dict(totals),'zero initial arc',zero,'mixed weights',both)

print('Weighted crossings. Exact fractions, no seed.')
for d in (4,5):
    chord(d)
    expansions(d)
U=F(16427,10000)
for v in (z,z-F(1,100000)):
    p=U*(v*v+v**3)
    b=2*(v*v+v**4)
    assert p>1 and b>1
    print('PASS z',v,'triangle',p,'doubled links',b)
# Reduce the sum of fourteenth powers using x=4t(1-t).
P=[2*sum(comb(14,2*j)*4**j*comb(j,h)*(-1)**h*comb(14-2*j,m-h)*23**(14-2*j-(m-h))
         for j in range(8) for h in range(j+1) if 0<=m-h<=14-2*j) for m in range(15)]
assert P[-2:]==[-84,2] and all(t<0 for t in P[2:-1])
for n in range(29):
    t=F(n,28)
    x=4*t*(1-t)
    assert sum(a*x**i for i,a in enumerate(P))==(25-4*t*t)**14+(25-4*(1-t)**2)**14
print('PASS 29 argument polynomial identity. Power coefficients',*P)
R=[-(-c*10000*U**13//40**14) for c in P[:5]]
assert R==[9569,1022,-471,-153,-22]
x=F(19,25)
f=sum(a*x**i for i,a in enumerate(R))
d=sum(i*a*x**(i-1) for i,a in enumerate(R[1:],1))
assert d>0 and f+d*(1-x)==F(3906143361,390625)<10000
print('PASS quartic upper coefficients in ten-thousandths',*R)
print('PASS increasing tangent at 19/25, slope',d,'value at 1',f+d*(1-x))
assert U>1/z>F(407,250) and (F(184,113)/F(407,250))**15>F(10000,9999)
assert F(199,200)**15<F(4999,5000)**35 and (1-F(184,11300000))**15<F(4999,5000)
print('PASS prior bound and common quantitative gap')
t=F(1,8)
bad=U**15*((F(5,8)-t*t/10)**16+(F(5,8)-(1-t)**2/10)**16)
assert bad*10**6//1==1006034
print('Old uniform power 16 at new target, share 1/8, floor millionths',bad*10**6//1)
