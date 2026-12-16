"""Run python3 -B -I -S check_cover_intervals.py. No input files or random seed.
Recover homogeneous coefficients from physical quantities on a shifted
integer lattice. Bound continuous shares by degree-32 coefficient signs.
"""
from fractions import Fraction as F
from itertools import combinations, permutations
from math import comb, factorial
from functools import lru_cache
from collections import Counter
if not __debug__: raise SystemExit('Run without -O')
states=list(permutations([2,1,0],2))
O,A,B=(80,80,80),(60,60,120),(48,96,96)
triangles=[(O,A,B)]
tables=[[[100000]*6,[98143,98143,89740,100000,89740,100000],
          [89683,100000,89683,100000,92637,92637],
          [6410,9469,5453,9081,10309,6660]]]
offsets=[{(2,1):(15,70,100),(2,0):(15,70,-65),(1,2):(15,57,100),(0,2):(15,57,-49)}]
def local(p,h):
    assert h==0
    return 3*(2*p[0]-p[2]),4*(p[2]-p[1]),5*(p[1]-p[0])
def whole(q):
    assert q.denominator==1
    return q.numerator
def direct(tri,point,d=13,restricted=True):
    numer=[sum(c*v for c,v in zip(point,col)) for col in zip(*tri)]
    scale=sum(numer)
    p=[F(n,scale) for n in numer]
    assert min(p)>0 and sum(p)==1
    q=[F(2,3)+F(3,7)*(v-F(1,3)) for v in p]
    e=[x*(1-y) for x,y in zip(p,q)]
    h=[sum(e)/2-x for x in e]
    if d==9:
        # Ground the exterior of the radius-two ball and solve for the
        # central voltage of the fixed charge (3,4,0) on the three arms.
        c=[sum(x*(1-x) for j,x in enumerate(p) if j!=i) for i in range(3)]
        u=[x*y/(x+y) for x,y in zip(p,c)]
        z=[3,4,0]
        v=-sum(x*y for x,y in zip(u,z))/sum(u)
        b=[x*(v+Z)/(x+y) for x,y,Z in zip(p,c,z)]
        ground=sum(Z*x*(y-v) for Z,x,y in zip(z,p,b))
        actual=sum(Z*Z*x*y for Z,x,y in zip(z,p,q))+24*h[2]
        multiplier=42*scale**9*sum(u)
        for x,y in zip(p,c):multiplier*=x+y
        return [whole((ground-actual)*multiplier)]
    idx=triangles.index(tri)
    table=tables[idx]
    bary=local(p,idx)
    assert tuple(F(z,sum(point)) for z in point)==bary
    def margin(j,a):
        v=offsets[idx].get((j,a),(0,0,0)) if restricted else (0,0,0)
        t=sum(x*b for x,b in zip(bary,v))/240
        assert F(-65,240)<=t<=F(5,12)
        return t
    g={pair:sum(point)*sum(c*v[m] for v,c in zip(table,point))+
       point[1]*point[2]*table[3][m] for m,pair in enumerate(states)}
    assert min(g.values())>0
    U={(a,i):q[i]-(h[3-a-i]/p[a])**2*p[a]/(p[i]*q[a]) for a,i in states}
    assert min(U.values())>0
    assert min(h)>0
    ans=[]
    if d==6:
        # Calculate the two terminal energies including the full extra
        # half-square at every leaf. Do not use the simplified polynomial.
        def terminal(i):
            b=F(6,5)*p[i]
            en=p[i]*b*b
            for h in range(3):
                if h==i:continue
                child=F(2,3)*p[h]*b
                en+=p[h]*(b-child)**2+sum(p[v]*child**2 for v in range(3) if v!=h)
                en+=child**2/2
            return 2*p[i]*b-en
        for j,a in offsets[idx]:
            f=3-j-a
            factor=2100*scale**6*p[a]*(21*q[a])
            for i in (f,j):
                benefit=terminal(j)+terminal(i)
                gap=2*(1-margin(j,a))*h[f]/q[a]-p[j]*U[a,j]-p[i]*U[a,i]+benefit
                ans.append(whole(factor*gap))
        return ans
    assert d==13
    for j,a in states:
        f=3-j-a
        r=h[f]/q[a]
        D=(1764*scale**2*numer[a]*q[a]*numer[j])**2*numer[f]*U[a,j]*g[j,a]
        if d==13:D*=scale**2
        ans.append(whole(D))
        lo=margin(j,a)
        for i in (j,f):
            def base(t):
                entry=r*t
                factor=U[a,i]-entry**2/(p[i]*p[j]*U[a,j])
                return D*factor*F(g[a,i],g[j,a])
            left,mid,right=map(base,(lo,F(1,2),1-lo))
            # Interpolant at x=0,1/2,1 is left-J*x-V*x^2.
            V=2*(2*mid-left-right)
            J=left-right-V
            assert V>=0 and (J>=0)==(lo>=0)
            ans.extend(map(whole,(left,J,V)))
    return ans

@lru_cache(None)
def newton(n):
    # (Y-1)...(Y-n) in ascending powers.
    if not n:return (1,)
    a=newton(n-1)
    return tuple(x-n*y for x,y in zip((0,)+a,a+(0,)))
def interpolate(tri,d):
    ij=[(i,j) for i in range(d+1) for j in range(d+1-i)]
    vals={(i,j):direct(tri,(1,i+1,j+1),d) for i,j in ij}
    tests=[(1,0,0),(0,1,0),(0,0,1),(5,7,9),(2,0,5),(0,3,8)]
    if d==9:tests=[t for t in tests if sum(v[0]*w for v,w in zip(tri,t))]
    ans={(d-i-j,i,j):[] for i,j in ij}
    for col in range(len(vals[0,0])):
        coeff={z:0 for z in ij}
        for i,j in ij:
            delta=sum((-1)**(i+j-u-v)*comb(i,u)*comb(j,v)*vals[u,v][col]
                      for u in range(i+1) for v in range(j+1))
            m,r=divmod(delta,factorial(i)*factorial(j))
            assert r==0
            for u,y in enumerate(newton(i)):
                for v,z in enumerate(newton(j)):coeff[u,v]+=m*y*z
        for i,j in ij:ans[d-i-j,i,j].append(coeff[i,j])
    for x,y,z in tests:
        val=direct(tri,(x,y,z),d)
        assert val==[sum(x**i*y**j*z**k*row[col] for (i,j,k),row in ans.items())
                     for col in range(len(val))]
    return ans,len(tests)

def square(a):
    r=[0]*(2*len(a)-1)
    for i,x in enumerate(a):
        r[2*i]+=x*x
        for j in range(i):r[i+j]+=2*x*a[j]
    return r
def power(E,J,V,i,k):
    # t=(i X+(i+1)Y)/(k(X+Y)).
    s=E*k*k
    a=[s-k*i*J-V*i*i,2*s-k*(2*i+1)*J-2*V*i*(i+1),
       s-k*(i+1)*J-V*(i+1)**2]
    for _ in range(4):a=square(a)
    return a
def full_share(row,num,den,rho):
    D,E,J,V,H,K,W=row
    assert D>0
    todo=[(0,1)]
    leaves=Counter()
    while todo:
        i,k=todo.pop()
        a=power(E,J,V,i,k)
        b=power(H,K,W,k-1-i,k)[::-1]
        z=den**15*rho.numerator*(D*k*k)**16
        if all((x+y)*rho.denominator*num**15<comb(32,j)*z for j,(x,y) in enumerate(zip(a,b))):
            leaves[k]+=1
        else:
            assert k<64
            todo.extend([(2*i,2*k),(2*i+1,2*k)])
    assert sum(F(n,k) for k,n in leaves.items())==1
    return leaves

def raised(row,k,num,den):
    D,X,J,Y,Z,K,W=row
    def f(u,v,w,m):
        return max(0,(4*k*k*u-4*k*m*v-(2*m-1)*(2*m+1)*w))**16
    a=max(f(X,J,Y,m)+f(Z,K,W,k-m) for m in range(k+1))
    return F(a*num**15,den**15*(4*k*k*D)**16)

def verify(tri,d,k,num,den,rho,expected):
    data,n=interpolate(tri,d)
    assert len(data)==comb(d+2,2)
    leaves=Counter()
    mx=[]
    for r in range(0,42,7):
        worst=F(0)
        for values in data.values():
            assert len(values)==42
            row=values[r:r+7]
            assert row[3]>=0 and row[6]>=0
            leaves.update(full_share(row,num,den,rho))
            worst=max(worst,raised(row,k,num,den))
        assert worst<rho
        mx.append(-(-10**6*worst.numerator//worst.denominator))
    assert mx[::-1]==expected
    print('PASS degree',d,'coefficients',len(data)*42,'extra points',n)
    print('PASS',6*len(data)*(k+1),'raised endpoint pairs, ceiling millionths',mx[::-1])
    print('PASS',6*len(data),'full share inequalities at',rho,'intervals',sorted(leaves.items()))
    print('PASS',sum(leaves.values())*33,'strict degree-32 coefficient signs')
def controls(h):
    tri=triangles[h]
    for point in [(0,1,0),(0,0,1)]:
        data=direct(tri,point,restricted=False)
        bad=[]
        for state in offsets[h]:
            r=7*states.index(state)
            D,E,J,V,H,K,W=data[r:r+7]
            ratios=[F(184**15*(max(0,E-J*t-V*t*t)**16+max(0,H-K*(1-t)-W*(1-t)**2)**16),113**15*D**16) for t in (0,1)]
            if max(ratios)>1:bad.append((state,max(ratios)*10**6//1))
        print('relaxed rows failing at a share endpoint, formal vertex',point,bad)

if __name__=='__main__':
    print('Direct interpolation and complete share inequalities, no seed')
    for outside in [((0,0,1),(1,1,2),(1,2,2)),((0,0,1),(1,2,2),(0,1,1))]:
        ext,n=interpolate(outside,9)
        assert len(ext)==55 and min(x[0] for x in ext.values())==0
        assert ext[0,9,0][0]>0 and (not outside[2][0] or ext[0,0,9][0]>0)
        assert sum(x[0]>0 for x in ext.values())==49
        print('PASS independent scalar exclusion',outside,'49 positive, 6 zero, extra points',n)
    for h,tri in enumerate(triangles):
        print('triangle',h,tri)
        signs,n=interpolate(tri,6)
        count=2*len(offsets[h])
        assert len(signs)==28 and all(len(v)==count and min(v)>0 for v in signs.values())
        print('PASS voltage bounds',count,28*count,'strictly positive coefficients, extra points',n)
        expect=[999474,999513,999434,999489,999404,999445]
        verify(tri,13,24,184,113,F(4999,5000),expect)
        controls(h)
