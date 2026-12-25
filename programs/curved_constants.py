"""Upper bounds for the functions D(eps) and l(eps) of Theorem 5 of the paper "A strong energy inequality for free Dirac and vector fields of any mass".

Units K = 1, so the length of the geodesic is r = eps^(1/2); everything is relative to 1/(12 pi^2) and ||chi''|| = 1.
Part A  majorants with decimal arithmetic rounded upward (the proof uses these numbers)
Part B  the same bounds with another method, analytic functions on a circle and a fast Fourier transform, floating point
Part C  a test in an exact geometry, R x S^3: the lower bound before any estimate of the curvature terms, from the exact modes
Controls are wrong statements which the program has to reject."""
import math
import numpy as np
from decimal import Decimal as D, Context, setcontext, ROUND_CEILING, ROUND_FLOOR
UP, DN = Context(prec=28, rounding=ROUND_CEILING), Context(prec=28, rounding=ROUND_FLOOR); setcontext(UP)
O, I = D(0), D(1); PI_UP, PI_LO = D("3.141592653589793238462643384"), D("3.141592653589793238462643383")
R2 = D("1.414213562373095048801688725"); IR2 = D("0.7071067811865475244008443622"); BEAM = D("22.3732854"); NJ = 7; SL = 1 + D("1e-20")
root, expo = (lambda x: x.sqrt()*SL), (lambda x: x.exp()*SL)
bad = 0
def check(name, cond):
    global bad
    bad += not cond; print(("ok      " if cond else "FAILED  ") + name, flush=True)
def control(name, cond): check("control rejected: " + name, not cond)      # cond is a wrong statement
def low(a, b): return DN.subtract(a, b)
def mul(a, b, n): return [sum((a[i]*b[k-i] for i in range(k+1) if i < len(a) and k-i < len(b)), O) for k in range(n+1)]
def add(*l): n = min(map(len, l)); return [sum((a[k] for a in l), O) for k in range(n)]
def sc(c, a): return [c*x for x in a]
def der(a): return [(k+1)*a[k+1] for k in range(len(a)-1)]
def recip(n, order):                                           # 1/(1-n)
    d = low(I, n[0]); assert d > 0
    g = [DN.divide(I, d)*SL]
    for k in range(1, order+1): g.append(g[0]*sum((n[i]*g[k-i] for i in range(1, k+1) if i < len(n)), O))
    return g
def entire(q, coef, order, terms=22):
    s = [2*coef(terms)] + [O]*order
    for j in range(terms-1, -1, -1): s = mul(s, q, order); s[0] += coef(j)
    return [v*SL for v in s]
fac = lambda k: D(math.factorial(k))
cS, cW, cC = (lambda j: I/fac(2*j+1)), (lambda j: I/fac(2*j+2)), (lambda j: I/fac(2*j))
cW0 = lambda j: cW(j) if j else O                              # W - 1/2
def curvature(r):
    R = [[I] for _ in range(NJ+1)]
    for k in range(NJ):
        x = ([r, I] + [O]*NJ)[:k+1]; q = mul(mul(x, x, k), R[0], k)
        S, W = entire(q, cS, k), mul(mul(x, R[0], k), entire(q, cW, k), k)
        new = [(mul(S, R[j+1], k)[k] + (4+j)*mul(W, R[j], k)[k])/(k+1) for j in range(NJ-k)]
        for j in range(NJ-k): R[j].append(new[j])
    return R[0]
class Geo:                                                     # spinor bundle, normal coordinates, |y| <= r
    def __init__(s, r, half=IR2, z0=D(3)):
        N = NJ; x = [r, I] + [O]*N; R0 = curvature(r); q = mul(mul(x, x, N), R0, N)
        S = entire(q, cS, N); s.S = S[0]; s.C = entire(q, cC, 0)[0]; n = [S[0]-1] + S[1:]; s.n = n
        s.i1 = recip(n, N); s.inv = mul(s.i1, s.i1, N); s.psi = s.inv; s.dens = mul(s.inv, s.inv, N)
        dl = sc(D(2), mul(der(n), s.i1, N-1)); s.dl = dl; im1 = [s.inv[0]-1] + s.inv[1:]
        w0 = mul(x, mul(R0, entire(q, cW0, N), N), N)
        a1 = [R0[k]/(k+2) for k in range(N+1)]
        s.om = sc(half, add(mul(x, a1, N), w0))
        a2 = [(k+1)*R0[k+1]/(k+3) for k in range(N)]
        s.Y = add(sc(D(4), der(mul(s.inv, dl, N-1))), mul(s.inv, mul(dl, dl, N-1), N-1), sc(4*half, mul(x, a2, N-1)), sc(4*half, der(w0)),
                  sc(D(4), der(mul(im1, s.om, N))), sc(D(4), mul(s.inv, mul(s.om, s.om, N), N)), sc(z0, R0))
        s.f0 = [I/2*v/(k+1) for k, v in enumerate(s.Y)]
        s.Lf0 = s.L(s.f0); s.f1 = [I/2*v/(k+2) for k, v in enumerate(s.Lf0)]; s.Lf1 = s.L(s.f1)
        pr = lambda f: mul(s.psi, f, len(f)-1)
        s.V0, s.Phi, s.V1, s.F1 = pr(s.f0), pr(s.Lf0), pr(s.f1), pr(s.Lf1)
        s.R0 = R0
    def L(s, f):
        k = len(f)-1
        return add(sc(D(4), der(mul(s.inv, der(f), k-1))), sc(D(8), mul(mul(s.inv, s.om, k-1), der(f), k-1)), mul(s.Y, f, k))
    def grad(s, f): k = len(f)-2; return mul(add(der(f), mul(s.om, f, k)), s.i1, k)          # nabla, unit direction
C1, C0, J1M, BETA = D("0.8258"), D("0.797885"), D("0.58187"), D("1.7481")
B5 = D("0.63906")                                              # B(5/2, 3/4)
def outer(eta, n=400):                                         # int_{v^2>2 eta} v^2 (1-v^2)^(-3/4) (2b)^(-1/4) (1+b)^(-9/4) dv, b^2 = v^2 - eta; 1 - v = w^4
    e = float(eta); wmax = (1-math.sqrt(2*e))**.25; s = 0.0
    for i in range(n):                                         # upper sum: each factor at its worst end
        w0, w1 = wmax*i/n, wmax*(i+1)/n; hi, lo = 1-w0**4, max(1-w1**4, math.sqrt(2*e)); b = math.sqrt(max(lo*lo-e, 0.0)) if e else lo
        if b == 0: s += 4*(w1-w0)*hi*hi/1.0*(2*max(b, 1e-3))**-.25; continue
        s += 4*(w1-w0)*hi*hi*(1+lo)**-.75*(2*b)**-.25*(1+b)**-2.25
    return D(s*(1+1e-9))
def tailc(t):
    g, w = Geo(t), Geo(R2*t); h = w.S*w.S - 1; assert h < D("0.7")
    cp = root((1+h)/low(I, h)); xp = 1 - DN.divide(I, 1+cp); p = g.psi[0]; assert cp <= 1+R2
    dd = mul(w.dens, w.inv, 1); a = low(I, dd[0]-1); g0 = w.dens[0]; assert a > 0
    b1 = 4*g0*w.inv[0]*w.om[0]
    b2 = g0*(4*w.inv[0]*w.om[1] + 4*w.inv[1]*w.om[0] + 2*w.dl[0]*w.inv[0]*w.om[0] + 4*w.inv[0]*w.om[0]**2 + 3*w.R0[0])
    rate = max((dd[1]/2 + b1 + b2*t)/a, w.dl[0])               # |d log sqrt g| = 2|dl|, half of it for the root of the energy
    e6 = g0*g0/a*expo(rate*t)*(4*PI_UP/3)*4/35/6
    al = O; cc = g.S*R2*xp*t*t/2/low(I, g.n[0])
    for _ in range(200): al = cc*expo(al)
    al *= 1 + D("1e-9"); assert cc*expo(al) <= al and al < 1; es = expo(al)
    eta = 2*es*es*(g.C - 1 + g.S - 1)/low(I, g.n[0]); assert 2*eta < 1
    vol = p*p*PI_UP/3*xp**3                                    # times t^4
    iout = 4*PI_UP*B5*outer(eta)
    e2 = 2*eta; iin = p*p*4*PI_UP*root(root(e2)*e2/3/(low(I, e2)*DN.sqrt(low(I, e2)))*PI_UP/12)
    F1, dF = g.F1[0], g.grad(g.F1)[0]
    T = (g.V0[0]*vol*t*t + e6*g.Phi[0]*t**4)/(4*PI_LO)         # (1/4 pi) int |V0| + |Z1|, over t^2
    c43 = expo(C1.ln()*4/3 - D(2).ln()*2/3 + D("1e-20"))
    A = 2*xp*F1*(p*xp*xp/2 + p*C1*C0*(iout+iin)/(4*PI_LO) + T)
    B = 4*dF*t*(p*xp*xp/4 + p*c43*D(2)/5*BETA + T/2)
    A0 = 2*xp*F1*(p*xp*xp/2 + T); B0 = 4*dF*t*(p*xp*xp/4 + T/2)
    z3, z3m0 = 4*es*(A+B), 4*es*(A0+B0)
    zz = es*F1*(J1M*(p*xp*xp/2 + T) + p*C1*C1*D(2)/5*BETA)
    return g, z3, zz, z3m0
def axis(r, order=4):                                          # psi~ = (psi-1)/t^2 and b0/t, base point fixed
    N = order; ex = lambda k: [D(k)**j/fac(j) for j in range(N+1)]; x = [r, I] + [O]*N; x2 = mul(x, x, N)
    nt = [O]*(N+1); xp = [I] + [O]*N
    for k in range(1, 14):
        nt = add(nt, sc((2 if k == 13 else 1)*I/fac(2*k+1), mul(xp, ex(k), N))); xp = mul(xp, x2, N)
    n = mul(x2, nt, N); g = recip(n, N)
    l1 = mul(der(n), g, N-1); f = [expo(-(DN.ln(low(I, n[0])))*3/2)]
    for k in range(N): f.append(sum((l1[i]*f[k-i] for i in range(k+1)), O)*D(3)/2/(k+1))
    c, s, pw = D(3)/2, [O]*(N+1), [I] + [O]*N                  # sum_k c_k n^(k-1)
    for k in range(1, 40): s = add(s, sc(c, pw)); pw = mul(pw, n, N); c = c*(D(3)/2+k)/(k+1)
    s = [v*(1+D("1e-9")) for v in s]                           # rest of the series: n^40 (40+3/2)^2 is far smaller
    assert n[0] < D("0.2")
    return mul(nt, s, N), sc(D(6), mul(mul(f, g, N), nt, N))
def delta(eps, massless=False):
    r = root(eps); h = r/2; n0, n1, n2 = r*r/BEAM, r/(2*PI_LO), I
    G1 = lambda a, b: a*n1 + b*n0
    G2 = lambda a, b, c: a*n2 + 2*b*n1 + c*n0
    pw = lambda j: (h**j if j else I, (j*(h**(j-1) if j > 1 else I)) if j else O, D(2) if j == 2 else O)
    s1 = lambda j: G1(*pw(j)[:2]); s2 = lambda j: G2(*pw(j)); k1, k2 = G1(h, I), G2(h*h/2, h, I)
    N2 = lambda f, c0: c0*n1*n1 + (h*f[1]*s2(0) + f[1]*s2(1) + f[2]*s2(2) + r*6*f[3]*k2)*n0      # f = Taylor majorants [f]_j
    g, z3, zz, z30 = tailc(r); pt, b0 = axis(r)
    t1 = sc(D(8), g.V0); gv = g.grad(g.V0); bt = [32*gv[k+1] + 8*g.V1[k] for k in range(3)]
    if massless: first = D(12)/16*N2(add(sc(D(16), pt), sc(D(2), b0), t1), D(6))
    else: first = D(12)*D(3)/2*N2(pt, I/4) + D(12)/16*(N2(sc(D(2), b0), D(2)) + N2(t1, D(4)))
    S1 = (bt[0]*s1(0) + bt[1]*s1(1) + r*2*bt[2]*k1)*n0; S0 = (bt[0] + r*bt[1])*n0*n0
    lg = D(3)/2*r*S1; l = D(3)/2*S0
    v1 = g.V1[0]; dv1 = g.grad(g.V1)[0]
    b2 = D(12)*r*dv1*n0*n0
    c2 = O if massless else D(12)/32*2*D("1.6")*16*v1*n0*n0
    rem = D(3)/2*((z30 if massless else z3 + 4*zz))*r*r/D("2.4494897427")*n0*n0
    loc = 6*v1*n0*n0
    tot = first + lg + b2 + c2 + rem + loc
    return tot, l

# Part B
MM, RHO = 64, 0.12; zc = RHO*np.exp(2j*np.pi*np.arange(MM)/MM)
co = lambda f: (np.fft.fft(f)/MM/RHO**np.arange(MM)).real                      # Taylor coefficients of samples
def ev(c): return np.polyval(np.array(c, dtype=complex)[::-1], zc)
def dd(f, n):                                                               # derivative of the jet of order n
    c = co(f)[:n+1]; return ev([k*c[k] for k in range(1, n+1)])
def ave(f, n, a): c = co(f)[:n+1]; return ev([c[k]/(k+a) for k in range(n+1)])
fS = lambda q: np.sinh(np.sqrt(q))/np.sqrt(q); fC = lambda q: np.cosh(np.sqrt(q)); fW = lambda q: (fC(q)-1)/q
def jets(r, J=7):                                                            # [R_0] to order J, all R_j(0) = 1
    c = [np.array([1.0]+[0.0]*J) for _ in range(J+2)]
    for it in range(J+1):
        f = [ev(x) for x in c]; q = (r+zc)**2*f[0]; new = []
        for j in range(J+1):
            rhs = fS(q)*f[j+1]+(4+j)*(r+zc)*f[0]*fW(q)*f[j]; k = co(rhs)[:J]; new.append(np.concatenate([[1.0], k/np.arange(1, J+1)]))
        c = new+[np.array([0.0]+[0.0]*J)]
    return c[0]
class GeoB:
    def __init__(s, r):
        x = r+zc; R = ev(jets(r)); q = x*x*R; n = fS(q)-1; s.n0 = co(n)[0]; gi = (1-n)**-2; s.gi = gi; k = 2**-.5; s.R = R
        lg = -2*np.log(1-n); dl = dd(lg, 7); om = k*(x*ave(R, 7, 2)+x*R*(fW(q)-.5)); s.om = om; s.dl = dl; s.i1 = 1/(1-n); s.psi = gi
        c = co(R)[:8]; h = ev([(j+1)*c[j+1]/(j+3) for j in range(7)])
        Y = 4*dd(gi*dl, 6)+gi*dl**2+4*k*x*h+4*k*dd(x*R*(fW(q)-.5), 7)+4*dd((gi-1)*om, 7)+4*gi*om**2+3*R
        Lf = lambda f, o: 4*dd(gi*dd(f, o), o-1)+8*gi*om*dd(f, o)+Y*f
        f0 = .5*ave(Y, 5, 1); L0 = Lf(f0, 5); f1 = .5*ave(L0, 3, 2); L1 = Lf(f1, 3)
        gr = lambda f, o: (dd(f, o)+om*f)/(1-n)
        s.V0, s.P0, s.V1, s.P1 = co(gi*f0), co(gi*L0), co(gi*f1), co(gi*L1); s.gV0, s.gV1, s.gP1 = co(gr(gi*f0, 5)), co(gr(gi*f1, 3)), co(gr(gi*L1, 1))
        s.S, s.C, s.p = co(fS(q))[0], co(fC(q))[0], co(gi)[0]
def tail(t):
    a, b = GeoB(t), GeoB(math.sqrt(2)*t); h = b.S**2-1; cp = math.sqrt((1+h)/(1-h)); xp = cp/(1+cp); p = a.p; g0 = co(b.gi**2)[0]; e = co(b.gi**3); al0 = e[0]-1
    om, gi, dl = co(b.om), co(b.gi), co(b.dl); b1 = 4*g0*gi[0]*om[0]; b2 = g0*(4*gi[0]*om[1]+4*gi[1]*om[0]+2*dl[0]*gi[0]*om[0]+4*gi[0]*om[0]**2+3*co(b.R)[0])
    e6 = g0**2/(1-al0)*math.exp(t*max((e[1]/2+b1+b2*t)/(1-al0), dl[0]))*(4*math.pi/3)*(4/35)/6
    k = a.S*math.sqrt(2)*xp*t*t/2/(1-a.n0); al = 0
    for _ in range(300): al = k*math.exp(al)
    es = math.exp(al); eta = 2*es**2*(a.C+a.S-2)/(1-a.n0)
    th = np.linspace(math.asin(math.sqrt(2*eta)), math.pi/2, 20001); v = np.sin(th[:-1]/2+th[1:]/2); bb = np.sqrt(v*v-eta); H = th[1]-th[0]      # midpoint, integrable end
    cs = np.sqrt(1-v*v); out = (v*v*cs**-.5*(2*bb)**-.25*(1+bb)**-2.25).sum()*H*(math.gamma(2.5)*math.gamma(.75)/math.gamma(3.25))
    inn = p*p*math.sqrt((2*eta/(1-2*eta))**1.5/3*math.pi/12); I = out+inn
    T = (a.V0[0]*p*p*math.pi/3*xp**3*t*t+e6*a.P0[0]*t**4)/(4*math.pi); F, dF = a.P1[0], a.gP1[0]; be = .5*math.gamma(1.5)*math.gamma(.25)/math.gamma(1.75)
    c1, c0, j = .825031, math.sqrt(2/math.pi), .581866
    def z(m): return 4*es*(2*xp*F*(p*xp*xp/2+m*p*c0*c1*I+T)+4*dF*t*(p*xp*xp/4+m*p*c1**(4/3)*2**(-2/3)*.4*be+T/2))
    return a, z(1), z(0), es*F*(j*(p*xp*xp/2+T)+p*c1*c1*.4*be)
def deltaB(eps, mass=True):
    r = math.sqrt(eps); h = r/2; n0, n1 = r*r/22.3732854, r/2/math.pi
    nt = sum((r+zc)**(2*k-2)*np.exp(k*zc)/math.factorial(2*k+1) for k in range(1, 15)); n = (r+zc)**2*nt
    pt = co(((1-n)**-1.5-1)/(r+zc)**2); b0 = co(6*(1-n)**-2.5*nt)
    a, z, z0, zz = tail(r)
    s2 = [1, h+2*n1, h*h+4*h*n1+2*n0]; s1 = [n1, h*n1+n0]; k1, k2 = h*n1+n0, h*h/2+2*h*n1+n0
    N = lambda f, c: c*n1**2+(h*f[1]+f[1]*s2[1]+f[2]*s2[2]+6*r*f[3]*k2)*n0
    t1 = 8*a.V0; bt = [32*a.gV0[k+1]+8*a.V1[k] for k in range(3)]
    f = 18*N(pt, .25)+.75*(N(2*b0, 2)+N(t1, 4)) if mass else .75*N(16*pt+2*b0+t1, 6)
    lg = 1.5*r*n0*(bt[0]*s1[0]+bt[1]*s1[1]+2*r*bt[2]*k1); l = 1.5*n0**2*(bt[0]+r*bt[1])
    return f+lg+n0**2*(12*r*a.gV1[0]+(19.2*a.V1[0] if mass else 0)+1.5*((z+4*zz) if mass else z0)*eps/math.sqrt(6)+6*a.V1[0]), l

TABLE = {"0.01": (.0068, .0054, .00044), "0.02": (.027, .023, .0026), "0.03": (.070, .062, .0076), "0.04": (.155, .14, .0173), "0.05": (.31, .27, .0337), "0.06": (.56, .49, .0593)}
print("eps | D (m > 0)  D (m = 0)  l | second method"); fits = agree = True; half = True
for e, row in TABLE.items():
    A, L = delta(D(e)); B, _ = delta(D(e), massless=True); a, l = deltaB(float(e)); b0, _ = deltaB(float(e), False)
    print("%s | %.5f %.5f %.6f | %.5f %.5f %.6f" % (e, A, B, L, a, b0, l), flush=True)
    fits &= A <= D(str(row[0])) and B <= D(str(row[1])) and L <= D(str(row[2])); half &= A <= D(str(row[0]*.95))
    agree &= all(-1e-6 < float(y)/x - 1 < .012 for x, y in ((a, A), (b0, B), (l, L)))
check("the table of Theorem 5 is an upper bound", fits); check("both methods agree, the first one is the larger one", agree)
control("the table with numbers 5 per cent smaller", half)
gr = [delta(D(k)/100) for k in range(1, 7)]; check("D and l increase", all(x[0] < y[0] and x[1] < y[1] for x, y in zip(gr, gr[1:])))
# weights of the term with tr A_1 (x = u/m): increasing numerator, so on a cell at most f(right)/left^2
ac = lambda x: np.arccosh(np.maximum(x, 1)); rt = lambda x: np.sqrt(np.maximum(x*x - 1, 0)); w1 = lambda U: U*rt(U) - ac(U); w2 = lambda U: 2*(U*ac(U) - rt(U))
tau1 = lambda x: .5*(w1(x + .5) + w2(x + .5) + w1(x - .5) - w2(x - .5)); xx = np.linspace(.5, 2, 400001); yy = tau1(xx); assert (np.diff(yy) > -1e-9).all()
check("weight of the term with tr A_1 at most u^2/16 pi^2 for u <= 2m (%.4f)" % (yy[1:]/xx[:-1]**2).max(), (yy[1:]/xx[:-1]**2).max() <= 1)
# Part C. Dirac field on R x S^3 with radius 1: frequencies (k^2 + m^2)^(1/2), k = 3/2, 5/2, ..., k^2 - 1/4 modes for each eigenvalue of gamma^0 and each frequency sign
def cq(u, r):                                                  # Fourier transform of 630^(1/2)(1/4 - v^2)^2 on the length r
    z = u*r/2; zl = np.maximum(z, .3); j2 = (3/zl**3 - 1/zl)*np.sin(zl) - 3/zl**2*np.cos(zl)
    return np.sqrt(630*r)/30*np.where(z < .3, 1 - z*z/14 + z**4/504 - z**6/33264, 15*j2/zl**2)
def Q0(m, r, flat):
    U = 1200/r; n = 240000; u = np.linspace(0, U, n + 1); h = u[1]; f = cq(u, r)**2
    I0, I1 = (np.concatenate([np.cumsum(((y[1:] + y[:-1])/2*h)[::-1])[::-1], [0]]) for y in (f, u*f)); dk = .05/r/4 if flat else 1.
    k = np.arange(dk/2, U/2, dk) if flat else np.arange(1.5, U/2); w = np.sqrt(k*k + m*m); s = 0
    for sg in (1, -1): e = w + sg*m/2; s += ((k*k - (0 if flat else .25))*(1 - sg*m/w)*(np.interp(e, u, I1) - e*np.interp(e, u, I0))).sum()*dk
    return s/(2*np.pi**3)
def vac(m):                                                    # vacuum value of S_uu on R x S^3 with the tensor of the paper (l_0 = 1 for m = 0)
    q = np.linspace(0, 12, 24001); y = np.sqrt(q*q + m*m); f = (y*y + .25)*(q*q + m*m/2)/np.where(y > 0, y, 1)/(np.exp(2*np.pi*y) + 1)
    h = q[1]; return 2/np.pi**2*h/3*(f[0] + f[-1] + 4*f[1:-1:2].sum() + 2*f[2:-1:2].sum()) if m else 17/960/np.pi**2
print("R x S^3: eps, m r | bound from exact modes (flat space) | curvature part/eps"); inside = True; slope = []
for r in (.1, .2):
    un = 504/r**4/(12*np.pi**2)
    for mr in (0, .5, 1.7, 5):
        a, b = Q0(mr/r, r, False)/un, Q0(mr/r, r, True)/un; c = a - vac(mr/r)/un - b
        print("%.2f %4.1f | %.5f (%.5f) | %+.4f" % (r*r, mr, b + c, b, c/r/r), flush=True)
        inside &= abs(c) <= TABLE["0.01" if r < .15 else "0.04"][0 if mr else 1] and b <= 1.211
        if not mr: slope.append(c/r/r)
check("the curvature part on R x S^3 is smaller than D", inside)
check("its first order for m = 0 is -(3/2)(1/42) = -0.0357, the value by hand", all(abs(v + 1.5/42) < 2e-3 for v in slope))
control("the first order has the other sign", all(abs(v - 1.5/42) < 2e-3 for v in slope))
print("RESULT ALL CHECKS PASSED" if not bad else "RESULT CHECKS FAILED")
