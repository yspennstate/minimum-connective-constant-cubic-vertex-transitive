# Run python3 -B -I -S check_cover.py. Integers only, no seed.
from itertools import permutations
I = range(3)
P = list(permutations(I,2))
O,Y,R = (80,80,80),(60,60,120),(48,96,96)
G = [(100000,89740,100000,89740,98143,98143),
     (92637,92637,100000,89683,100000,89683),
     (6660,10309,9081,5453,9469,6410)]
L = {(0,2):(15,57,-49), (1,2):(15,57,100),
     (2,0):(15,70,-65), (2,1):(15,70,100)}
k = 24

class Poly(dict):
    def __add__(x,y):
        if y==0: return x
        z = Poly(x)
        for m,c in y.items(): z[m] = z.get(m,0)+c
        return z
    __radd__ = __add__
    def __sub__(x,y): return x+(-1)*y
    def __mul__(x,y):
        if type(y)==int: return Poly({m:c*y for m,c in x.items()})
        z = Poly()
        for (a,b,c),v in x.items():
            for (i,j,l),u in y.items():
                m = a+i,b+j,c+l
                z[m] = z.get(m,0)+v*u
        return z
    __rmul__ = __mul__

def linear(x,y,z):
    return Poly({(1,0,0):x,(0,1,0):y,(0,0,1):z})

def bounds():
    a = [linear(*v) for v in zip(O,Y,R)]
    s = sum(a)
    g = {p:linear(1,1,1)*linear(100000,G[0][i],G[1][i])
           +linear(0,G[2][i],0)*linear(0,0,1) for i,p in enumerate(P)}
    def arm(i):
        return a[i]*a[i]*(s*s+sum(a[t]*a[t] for t in I if t!=i))
    Q = [11*s+9*v for v in a]
    H = [18*a[i-1]*a[i-2]+s*(s-2*a[i]) for i in I]
    for j,b in P:
        f = 3-b-j
        def N(i): return 4*a[b]*a[i]*Q[b]*Q[i]-H[3-b-i]*H[3-b-i]
        D = 84*s*s*s*a[b]*Q[b]*N(j)*a[j]*a[f]*g[j,b]
        l = linear(*L.get((j,b),(0,0,0)))
        w = s-2*l
        if (j,b) in L:
            for i in (f,j):
                Z = 25*s*s*(84*a[b]*(s-l)*H[f]-N(j)-N(i))
                Z += 2016*a[b]*Q[b]*(arm(j)+arm(i))
                if len(Z)!=28 or min(Z.values())<=0: raise ArithmeticError
        if min(D.values())<=0 or len(D)!=105: raise ArithmeticError
        def terms(i):
            u = a[3-b-i]*g[b,i]
            E,B = N(i)*N(j)*u,1764*s*s*a[b]*a[b]*H[f]*H[f]*u
            return s*s*E-l*l*B,2*l*w*B,w*w*B
        E,J,V = terms(j)
        F,K,W = terms(f)
        worst = 0
        for n in D:
            z = (4*k*k*D[n])**16*113**15
            for m in range(k+1):
                x = max(0,4*k*k*E[n]-4*k*m*J[n]+(1-4*m*m)*V[n])
                y = max(0,4*k*k*F[n]-4*k*(k-m)*K[n]+(1-4*(k-m)**2)*W[n])
                t = 184**15*(x**16+y**16)
                worst = max(worst,(10**6*t+z-1)//z)
        yield worst

if __name__=='__main__':
    print(list(bounds()))
