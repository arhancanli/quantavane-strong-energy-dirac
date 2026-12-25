"""Second program, floating point, for the numbers of vector_constants.py. Needs NumPy. It uses the same estimates and other arithmetic,
so it checks the arithmetic and not the estimates.
Part 1  the same majorants by another method: analytic functions sampled on a circle, products pointwise, Taylor coefficients by fast Fourier transform
Part 2  exact test on R x S^3 (radius 1): the lower bound before any estimate of curvature terms, from the exact modes of the massive vector field,
        with the exact renormalised vacuum value; the part due to the curvature has to be smaller than the bound of Theorem P2
Part 3  the algebra of the first order: identity t D_0' = -2 D_0 - 2 m^2 D_1, sums over modes on S^3 against the local expansion"""
import sys, math, numpy as np
bad = 0
def check(name, cond):
    global bad
    bad += not cond; print(("ok      " if cond else "FAILED  ") + name, flush=True)
MM, RHO, NJ = 64, .16, 10; zc = RHO*np.exp(2j*np.pi*np.arange(MM)/MM)
co = lambda f: (np.fft.fft(f)/MM/RHO**np.arange(MM)).real
def ev(c): return np.polyval(np.array(c, dtype=complex)[::-1], zc)
class J:                                                       # jet: samples, samples of the derivative in the base point, order up to which it is known
    def __init__(s, a, b, n): s.a, s.b, s.n = a, b, n
    def __add__(s, o): return J(s.a+o.a, s.b+o.b, min(s.n, o.n)) if isinstance(o, J) else J(s.a+o, s.b, s.n)
    __radd__ = __add__
    def __mul__(s, o): return J(s.a*o.a, s.a*o.b+s.b*o.a, min(s.n, o.n)) if isinstance(o, J) else J(s.a*o, s.b*o, s.n)
    __rmul__ = __mul__
    def fn(s, f, df): return J(f(s.a), df(s.a)*s.b, s.n)
    def d(s): return J(ev([k*c for k, c in enumerate(co(s.a)[:s.n+1])][1:]), ev([k*c for k, c in enumerate(co(s.b)[:s.n+1])][1:]), s.n-1)
    def ave(s, q): return J(*(ev([c/(k+q) for k, c in enumerate(co(f)[:s.n+1])]) for f in (s.a, s.b)), s.n)   # int_0^1 l^(q-1) f(l z) dl
    def c(s, k): return co(s.a)[k]
    def val(s): return J(s.a, 0*s.b, s.n)
    def base(s): return J(s.b, 0*s.b, s.n)
fS = lambda q: np.sinh(np.sqrt(q))/np.sqrt(q); fC = lambda q: np.cosh(np.sqrt(q)); fW = lambda q: (fC(q)-1)/q
dS = lambda q: (fC(q)-fS(q))/(2*q); dW = lambda q: (.5*fS(q)-fW(q))/q
def curv(r):
    K = NJ+1; c = [np.array([1.]) for _ in range(NJ+1)]
    for k in range(NJ):                                        # Picard: one more order in each step
        f = [ev(x) for x in c]; q = (r+zc)**2*f[0]; new = []
        for j in range(NJ-k): new.append(np.concatenate([[1.], co(fS(q)*f[j+1] + (4+j)*(r+zc)*f[0]*fW(q)*f[j])[:k+1]/np.arange(1, k+2)]))
        c = new + [np.array([1.]*(k+2))]*(k+1)
        c = [c[i] if i < len(new) else None for i in range(NJ+1)]; c = [x if x is not None else np.array([1.]) for x in c]
        if k == NJ-2: R1 = c[1]
    x = r+zc; R0 = ev(c[0]); R1 = ev(R1); q = x*x*R0
    return J(R0, fC(q)*R1 + 4*x*R0*fS(q)*R0, NJ)
class Geo:
    def __init__(s, r, cn=1, z0=3, depth=3):
        x = J(r+zc, 0*zc+1*0, 99); s.x = x; s.x2 = J(r+zc, 0*zc, 99); R = s.R = curv(r); q = x*x*R; s.z0 = z0
        S, C, W = q.fn(fS, dS), q.fn(fC, lambda y: fS(y)/2), q.fn(fW, dW); n = S+(-1.); s.n0 = n.c(0); s.S, s.C = S.c(0), C.c(0)
        i1 = s.i1 = n.fn(lambda y: 1/(1-y), lambda y: 1/(1-y)**2); s.kap = (C*i1).val(); g = s.inv = i1*i1; s.psi = g; s.dens = g*g
        s.w = q.fn(lambda y: (fS(y)-1)/y, lambda y: (dS(y)*y-fS(y)+1)/y**2)*R*i1
        lp = 2*n.d()*i1; s.lp0 = lp.c(0); o2 = x*R*(W+(-.5)); om = s.om = cn*(x*R.ave(2)+o2)
        dv = R.d(); dv = J(*(ev([c/(k+3) for k, c in enumerate(co(f)[:dv.n+1])]) for f in (dv.a, dv.b)), dv.n)
        Y = s.Y = 4*(g*lp).d() + g*lp*lp + 4*cn*(x*dv) + 4*cn*o2.d() + 4*((g+(-1.))*om).d() + 4*(g*om*om) + z0*R
        f = .5*Y.ave(1); L0 = s.L(f); s.A = [g, 2*(g*f)]; s.PA1 = 2*(g*L0); h = L0
        for k in range(2, depth+1): f = .5*h.ave(k); h = s.L(f); s.A.append(2**k*(g*f))
        s.Psi = 2**depth*(g*h); s.turn = (x*R*S).val()
    def L(s, f): p = f.d(); return 4*(s.inv*p).d() + 8*(s.inv*s.om*p) + s.Y*f
    def G(s, f, c=1): u = f.val(); return s.i1.val()*(u.d() + c*(s.om.val()*u))
    def Gb(s, f, c=1): u = f.val(); return f.base() + s.kap*(u.d() + c*(s.om.val()*u)) + c*(s.turn*u)
def rest(t):
    g, g2, w, w2 = Geo(t), Geo(t, 2, 10, 1), Geo(2**.5*t, 1, 3, 1), Geo(2**.5*t, 2, 10, 1)
    h = w.S**2-1; cp = math.sqrt((1+h)/(1-h)); xp = cp/(1+cp); p = g.psi.c(0)
    def ts(a, b):
        g0 = b.dens.c(0); e = co((b.dens*b.inv).a); al = e[0]-1; om, gi, l = co(b.om.a), co(b.inv.a), b.lp0
        b1 = 4*g0*gi[0]*om[0]; b2 = g0*(4*gi[0]*om[1]+4*gi[1]*om[0]+2*l*gi[0]*om[0]+4*gi[0]*om[0]**2+b.z0*b.R.c(0))
        e6 = g0**2/(1-al)*math.exp(t*max((e[1]/2+b1+b2*t)/(1-al), l))*(4*math.pi/3)*(4/35)/6
        return (a.A[1].c(0)/2*p*p*math.pi/3*xp**3*t*t+e6*a.PA1.c(0)/2*t**4)/(4*math.pi)
    T1, T2 = ts(g, w), ts(g2, w2); k = g.S*2**.5*xp*t*t/2/(1-g.n0); al = 0
    for _ in range(300): al = k*math.exp(al)
    es = math.exp(al); eta = 2*es**2*(g.C+g.S-2)/(1-g.n0); th = np.linspace(math.asin(math.sqrt(2*eta)), math.pi/2, 20001); v = np.sin((th[1:]+th[:-1])/2); b = np.sqrt(v*v-eta)
    I = (v*v*np.sqrt(1-v*v)**-.5*(2*b)**-.25*(1+b)**-2.25).sum()*(th[1]-th[0])*math.gamma(2.5)*math.gamma(.75)/math.gamma(3.25) + p*p*math.sqrt((2*eta/(1-2*eta))**1.5*math.pi/36)
    c1, c0, c2, j2, be = .82504, math.sqrt(2/math.pi), .8685, .48650, .4*.5*math.gamma(1.5)*math.gamma(.25)/math.gamma(1.75)
    def four(f): b = g.Gb(f); return f.c(0), g.G(f).c(0), b.c(0), g.G(b).c(0)
    a, da, db, dab = four(g.A[3]); F, dF, dFb, dFF = four(g.Psi); tw = t*t*g.w.c(0)
    zA = a*(3/16+(3+7.5*tw)/16+j2/8)+3*t*(da+db)/16+12*dab*t*t/64
    a0, a1, a2 = xp*xp*F/2, 2*xp*t*(dF+dFb)+F*g.i1.c(0), dFF*t*t; cone = p*xp*xp/2; J32 = 8**-.75*j2**.25
    zF = 12*es**2*(a0*(cone+p*c0*c1*I)+a1*(cone/16+p*c1**(4/3)*2**(-2/3)*be/8)+a2*(cone/64+p*J32/8*c1*be))+24*es**2*T2*(a0+a1/16+a2/64)
    return g, zA+t*t*(zF+es*F*(j2/8*(cone+T1)+p*c1*c2/8*be))
def delta(eps):
    r = math.sqrt(eps); h = r/2; n0, n1 = r*r/22.3732854, r/2/math.pi
    s2 = [1, h+2*n1, h*h+4*h*n1+2*n0]; s1 = [n1, h*n1+n0]; k1, k2 = h*n1+n0, h*h/2+2*h*n1+n0
    I2 = lambda f, c: c*n1**2+(h*f[1]*s2[0]+f[1]*s2[1]+f[2]*s2[2]+6*r*f[3]*k2)*n0
    I1 = lambda f, c: ((c+h*f[1])*s1[0]+f[1]*s1[1]+2*r*f[2]*k1)*n0
    q = (r+2*zc)**2*np.exp(zc); F = co((2-fS(q))**-1.5); M = lambda i, j: math.factorial(i)*math.factorial(j)*F[i+j]
    sup = lambda j, i: M(j, i) if i+j >= 3 else M(j, 3-j)*h**(3-i-j)/math.factorial(3-i-j); G2 = lambda a, b, c: a+2*b*n1+c*n0
    I4 = .25*(2*s2[2]+2*s2[1]**2)+sum(s2[j]/math.factorial(j)*G2(sup(j, 0), sup(j, 1), sup(j, 2)) for j in range(3))+r*k2*G2(M(3, 0), M(3, 1), M(3, 2))
    g, z = rest(r); A0, A1, A2 = g.A[:3]; x = g.x; tw = x*x*g.w
    Gp, Gu = g.G(A0, 0), g.G(A0); Bp, Bu = g.Gb(A0, 0), g.Gb(A0); PP, UU = g.G(Bp, 0), g.G(Bu); sh = lambda f: np.append(co(f.a)[1:], 0)
    Bb = co((12*UU+(-9.)*PP+1.5*A1+3.75*(tw*A1)+1.5*(x*(g.G(A1)+g.Gb(A1)))).a)
    Bc = co((1.5*(g.psi*g.w)+.75*A1).a)+3*sh(Gu+Bu)+(-1.5)*sh(Gp+Bp)
    B1 = co((12*g.G(g.Gb(A1))+1.5*A2+3.75*(tw*A2)+1.5*(x*(g.G(A2)+g.Gb(A2)))).a)
    As, dAs = 2.5*A2.c(0), 2.5*g.Gb(A2).c(0); G0 = Geo(1e-9)
    tot = 2*I4+2*I2(Bb, 1)+4*I2(Bc, 1)+2*.4478*I2(co(A1.a), 3)+2*r*I1(B1, 5.0667)+(2*As*n0*n0+As*r*n0*n1+dAs*r*n0*n0)/2+10*G0.A[2].c(0)/4*n0*n0
    tot += 3/math.sqrt(6)*g.G(g.Gb(A2)).c(0)*r*r*n0*n0+2*z*r*r*n0*n0/math.sqrt(6)
    return tot, 2*(5.0667+h*B1[1]+r*B1[1])*n0*n0, z
first = {"0.01": (.0653, .00093, 4.4e4), "0.02": (.2699, .0079, 2.1e5), "0.03": (.7556, .0294, 6.1e5), "0.04": (1.7985, .0789, 1.5e6), "0.05": (3.9542, .1749, 3.2e6), "0.06": (8.4893, .3431, 6.7e6)}   # as printed in Appendix B
print("eps | Delta_1, l_1, z in the paper | second method")
ok = wrong = True
for e in first:
    b = delta(float(e)); a = first[e]; ok &= all(0 <= x/y-1 < .05 for x, y in zip(a, b)); wrong &= all(x/1.05 < y for x, y in zip(a, b)); print(e, "| %.6f %.7f %.6g |" % a, "%.6f %.7f %.6g" % b, flush=True)
check("the numbers in the paper are not smaller than those of the second method, and at most 5 per cent larger", ok)
check("control rejected: each number of the paper divided by 1.05", wrong)
# Part 2 and 3
def cq(u, r):                                                  # Fourier transform of 630^(1/2)(1/4 - v^2)^2 on the length r, norm 1
    z = u*r/2; zl = np.maximum(z, .3); j2 = (3/zl**3-1/zl)*np.sin(zl)-3/zl**2*np.cos(zl)
    return np.sqrt(630*r)/30*np.where(z < .3, 1-z*z/14+z**4/504-z**6/33264, 15*j2/zl**2)
def Q(m, r, flat):                                             # (1/pi) sum over modes of S_j int_{w_j}^inf |chi^|^2, window normalised to 1
    U = 1200/r; u = np.linspace(0, U, 240001); f = cq(u, r)**2; T = np.concatenate([np.cumsum(((f[1:]+f[:-1])/2*u[1])[::-1])[::-1], [0]]); g = lambda w: np.interp(w, u, T)
    if flat: k = np.arange(.0125/r/2, U, .0125/r); w = np.sqrt(k*k+m*m); return (3*k*k*(w*w-m*m/2)/w*g(w)).sum()*(.0125/r)/(4*np.pi**2)/np.pi
    k = np.arange(2., U); w = np.sqrt(k*k+m*m); a = ((k*k-1)*(k*k+m*m/2)/w*g(w)).sum(); w = np.sqrt(k*k-1+m*m)
    return (a + (k*k*(k*k-1+m*m/2)/(2*w)*g(w)).sum())/(2*np.pi**2)/np.pi
vac = lambda m: -1/(32*np.pi**2)*sum(m**(-2.*(n-2))/(n*(n-2)) for n in range(3, 60))      # renormalised S_uu of the vacuum, up to exp(-2 pi m)
SC = {"0.01": (.096, .0015), "0.04": (2.09, .091)}; fine = True; sl = []
print("R x S^3: eps, m r | bound from the exact modes in the unit ||chi''||^2/16 pi^2 (flat space) | curvature part/eps")
for r in (.1, .2):
    un = 504/r**4/(16*np.pi**2)
    for mr in (.3, .5, 1., 2., 5., 20.):
        a, b = Q(mr/r, r, False)/un, Q(mr/r, r, True)/un; c = a-vac(mr/r)/un-b; D, l = SC["0.01" if r < .15 else "0.04"]
        print("%.2f %5.1f | %.5f (%.5f) | %+.5f" % (r*r, mr, a, b, c/r/r)); fine &= abs(c) <= D+l*max(0, math.log(2/mr) if mr < 1 else 0) and b <= 3.0001; sl.append(c/r/r)
check("the curvature part on R x S^3 is below the bound of the theorem", fine)
check("for m r = 0.3 it is within 1 per cent of -3/42 = -0.0714 eps, the first order by hand for m = 0", abs(sl[0]*42/3+1) < .01 and abs(sl[6]*42/3+1) < .01)
check("control rejected: -2/42, the first order of light alone", not (abs(sl[0]*42/2+1) < .01 or abs(sl[6]*42/2+1) < .01))
check("control: it is not zero (largest value/eps %.3f)" % max(map(abs, sl)), max(map(abs, sl)) > .01)
# Part 3: mode sums with exp(-s w^2) against local coefficients: trace over S^3 of the first three heat coefficients used by hand
s = 0.02; k = np.arange(1., 400); co1 = (2*(k*k-1)*np.exp(-s*k*k)).sum(); lo1 = (k[1:]**2*np.exp(-s*(k[1:]**2-1))).sum(); nrm = math.sqrt(math.pi/s)/(4*s)
check("trace of the kernel of one-forms on S^3: 3 - 3 s + s^2/2 + O(s^3)", abs((co1+lo1)/nrm-(3-3*s+s*s/2)) < 2*s**3)
check("control rejected: 3 - 3 s + s^2", abs((co1+lo1)/nrm-(3-3*s+s*s)) > 10*s**3)
print("RESULT ALL CHECKS PASSED" if not bad else "RESULT CHECKS FAILED"); sys.exit(1 if bad else 0)
