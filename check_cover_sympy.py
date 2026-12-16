"""Recompute the certificate of the cover lemma with SymPy polynomials."""
import sympy as sp, math, time
from fractions import Fraction as Fr
t0 = time.time()
X, Y, Z = sp.symbols('X Y Z')
G = (X, Y, Z)
def P(e): return sp.Poly(e, *G, domain='ZZ')
A = [P(80*X+60*Y+48*Z), P(80*X+60*Y+96*Z), P(80*X+120*Y+96*Z)]
s = P(240*(X+Y+Z))
Q = [s*11 + A[i]*9 for i in range(3)]
H = [A[(i-1) % 3]*A[(i-2) % 3]*18 + s*(s - A[i]*2) for i in range(3)]
S = ['01', '02', '10', '12', '20', '21']
lt = {'02': (15, 57, -49), '12': (15, 57, 100), '20': (15, 70, -65), '21': (15, 70, 100)}
u = dict(zip(S, [100000, 89740, 100000, 89740, 98143, 98143]))
v = dict(zip(S, [92637, 92637, 100000, 89683, 100000, 89683]))
w = dict(zip(S, [6660, 10309, 9081, 5453, 9469, 6410]))
g = {st: P((X+Y+Z)*(100000*X + u[st]*Y + v[st]*Z) + w[st]*Y*Z) for st in S}
def Dk(i): return A[i]**2 * (s**2 + sum((A[h]**2 for h in range(3) if h != i), P(0)))
k = 24
M15 = Fr(184, 113)**15
mons = [(a, b, 13-a-b) for a in range(14) for b in range(14-a)]
out = []
for st in S:
    j, a = int(st[0]), int(st[1]); f = 3-a-j
    l = P(lt[st][0]*X + lt[st][1]*Y + lt[st][2]*Z) if st in lt else P(0)
    N = {i: A[a]*A[i]*Q[a]*Q[i]*4 - H[3-a-i]**2 for i in (j, f)}
    if st in lt:
        for i in (j, f):
            Zi = s**2*25*(A[a]*(s-l)*H[f]*84 - N[j] - N[i]) + A[a]*Q[a]*(Dk(j)+Dk(i))*2016
            cs = Zi.coeffs(); out.append('Z %s exit %d ncoef %d allpos %s' % (st, i, len(Zi.terms()), all(c > 0 for c in cs) and len(Zi.terms()) == 28))
    D = s*A[a]*Q[a]*N[j]*A[j]*A[f]*g[st]*84
    Dp = s**2*D
    dd = Dp.as_dict()
    out.append('Dprime %s nmon %d allpos %s' % (st, len(dd), len(dd) == 105 and all(c > 0 for c in dd.values())))
    ww = s - l*2
    C = {}
    for i in (j, f):
        ip = 3-a-i
        E = N[i]*N[j]*A[ip]*g[str(a)+str(i)]
        B = s**2*A[a]**2*H[f]**2*A[ip]*g[str(a)+str(i)]*1764
        Ep = s**2*E - l**2*B; J = l*ww*B*2; V = ww**2*B
        C[i] = (Ep.as_dict(), J.as_dict(), V.as_dict())
    best = 0.0
    for m in range(k+1):
        for nu in mons:
            den = 4*k*k*dd[nu]
            vals = []
            for i, mm in ((j, m), (f, k-m)):
                e, jj, vv = (C[i][0].get(nu, 0), C[i][1].get(nu, 0), C[i][2].get(nu, 0))
                cst = 4*k*k*e - 4*k*mm*jj + (1-4*mm*mm)*vv
                vals.append(max(Fr(cst, den), Fr(0)))
            val = M15*(vals[0]**16 + vals[1]**16)
            fv = float(val)
            if fv > best: best = fv
    out.append('ROW %s max %.7f ceil_millionths %d' % (st, best, math.ceil(best*1e6)))
    print(out[-1], flush=True)
print('\n'.join(out)); print('secs', round(time.time()-t0, 1))
