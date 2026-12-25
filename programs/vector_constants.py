"""Constants for massive vector fields on short timelike geodesics, for Theorem P2, Lemma P5 and Appendix B of the paper
"A strong energy inequality for free Dirac and vector fields of any mass". The proof uses these numbers.
Units K = 1, r = eps^(1/2), everything relative to ||chi''||^2/(16 pi^2).
Decimal arithmetic with 28 digits, rounded upward (differences in denominators downward). Standard library only (one floating point upper sum, marked; the numbers
for the Bessel functions are floating point values with a margin).
A series is a list of pairs [value, derivative in the base point]; curvature derivatives up to order ten, the base derivative of order ten is NaN."""
import sys, math
from decimal import Decimal as D, Context, setcontext, ROUND_CEILING, ROUND_FLOOR
UP, DN = Context(prec=28, rounding=ROUND_CEILING), Context(prec=28, rounding=ROUND_FLOOR); setcontext(UP)
O, I = D(0), D(1); PI_UP, PI_LO = D("3.141592653589793238462643384"), D("3.141592653589793238462643383")
R2 = D("1.414213562373095048801688725"); BEAM = D("22.3732854"); NJ = 10; SL = 1 + D("1e-20"); NAN = D("NaN")
low = lambda a, b: DN.subtract(a, b); dn = lambda a, b: DN.divide(a, b)
root, expo = (lambda x: x.sqrt()*SL), (lambda x: x.exp()*SL)
bad = 0
def check(name, cond):
    global bad
    bad += not cond; print(("ok      " if cond else "FAILED  ") + name, flush=True)
def dm(a, b): return (a[0]*b[0], a[0]*b[1] + a[1]*b[0])
def mul(a, b, n):
    out = []
    for k in range(n+1):
        v = w = O
        for i in range(max(0, k+1-len(b)), min(k+1, len(a))):
            x, y = a[i], b[k-i]; v += x[0]*y[0]; w += x[0]*y[1] + x[1]*y[0]
        out.append((v, w))
    return out
def add(*l): n = min(map(len, l)); return [(sum((a[k][0] for a in l), O), sum((a[k][1] for a in l), O)) for k in range(n)]
def sc(c, a): return [(c*x, c*y) for x, y in a]
def der(a): return [((k+1)*a[k+1][0], (k+1)*a[k+1][1]) for k in range(len(a)-1)]
def wt(a, w): return [(x*w(k), y*w(k)) for k, (x, y) in enumerate(a)]
def recip(n, order):                                           # 1/(1-n)
    d = low(I, n[0][0]); assert d > 0
    g0 = dn(I, d)*SL; g = [(g0, g0*g0*n[0][1])]
    for k in range(1, order+1):
        s = (O, O)
        for i in range(1, k+1): p = dm(n[i], g[k-i]); s = (s[0]+p[0], s[1]+p[1])
        g.append(dm(g[0], s))
    return g
def entire(q, coef, order, terms=22):
    s = [(2*coef(terms), O)] + [(O, O)]*order
    for j in range(terms-1, -1, -1):
        s = mul(s, q, order); s[0] = (s[0][0] + coef(j), s[0][1])
    return [(v*SL, w*SL) for v, w in s]
fac = lambda k: D(math.factorial(k))
cS, cC, cW = (lambda j: I/fac(2*j+1)), (lambda j: I/fac(2*j)), (lambda j: I/fac(2*j+2))
cW1 = lambda j: cW(j) if j else O                              # W - 1/2
cSq = lambda j: I/fac(2*j+3)                                   # (S-1)/q
def curvature(r):
    R = [[(I, O)] for _ in range(NJ+1)]
    for k in range(NJ):
        x = ([(r, O), (I, O)] + [(O, O)]*NJ)[:k+1]; q = mul(mul(x, x, k), R[0], k)
        S, W = entire(q, cS, k), mul(mul(x, R[0], k), entire(q, cW, k), k)
        new = [(mul(S, R[j+1], k)[k][0] + (4+j)*mul(W, R[j], k)[k][0])/(k+1) for j in range(NJ-k)]
        for j in range(NJ-k): R[j].append((new[j], O))
    x = [(r, O), (I, O)] + [(O, O)]*NJ; q = mul(mul(x, x, NJ), R[0], NJ)
    S, C = entire(q, cS, NJ), entire(q, cC, NJ)
    rz = add(mul(C, R[1], NJ-1), sc(D(4), mul(mul(mul(x, R[0], NJ-1), S, NJ-1), R[0], NJ-1)))
    return [(R[0][k][0], rz[k][0] if k < NJ else NAN) for k in range(NJ+1)]
vals = lambda f: [(a, O) for a, _ in f]
v = lambda f, k=0: f[k][0]
class Geo:
    """forms of degree 1 (cn = 1, z0 = 3) or 2 (cn = 2, z0 = 10): connection cn*om, zeroth order term z0*[R_0]"""
    def __init__(s, r, cn=1, z0=3, depth=3):
        s.r = r; N = NJ; x = s.x = [(r, O), (I, O)] + [(O, O)]*N; R = s.R = curvature(r); s.z0 = z0
        q = mul(mul(x, x, N), R, N); S = entire(q, cS, N); C = entire(q, cC, N); s.S, s.C = S[0][0], C[0][0]
        n = [(S[0][0]-1, S[0][1])] + S[1:]; s.n0 = n[0][0]; s.inv1 = recip(n, N); s.kappa = vals(mul(C, s.inv1, N))
        inv = s.inv = mul(s.inv1, s.inv1, N); s.psi = inv; s.dens = mul(inv, inv, N)
        s.w = mul(mul(R, entire(q, cSq, N), N), s.inv1, N)                                          # |w|, w = t^-2 (t A^-1 - 1)
        invm = add(sc(D(2), mul(n, s.inv1, N)), mul(mul(n, s.inv1, N), mul(n, s.inv1, N), N))
        lp = sc(D(2), mul(der(n), s.inv1, N-1))
        Y = add(sc(D(4), der(mul(inv, lp, N-1))), mul(inv, mul(lp, lp, N-1), N-2))
        om1 = mul(x, wt(R, lambda k: I/(k+2)), N); om2 = mul(mul(x, R, N), entire(q, cW1, N), N); s.om = sc(D(cn), add(om1, om2))
        div = add(sc(D(4*cn), mul(x, wt(der(R), lambda k: I/(k+3)), N-1)), sc(D(4*cn), der(om2)), sc(D(4), der(mul(invm, s.om, N))))
        Y = add(Y, div, sc(D(4), mul(inv, mul(s.om, s.om, N), N)), sc(D(z0), R))
        s.turn = vals(mul(mul(x, R, N), S, N)); s.lp0 = lp[0][0]; s.Y = Y
        f = sc(I/2, wt(Y, lambda k: I/(k+1))); L0 = s.L(f)
        s.A = [s.psi, sc(D(2), mul(s.psi, f, len(f)-1))]; s.PA1 = sc(D(2), mul(s.psi, L0, len(L0)-1)); g = L0
        for k in range(2, depth+1):
            f = sc(I/2, wt(g, lambda j, k=k: I/(k+j))); g = s.L(f)
            s.A.append(sc(D(2)**k, mul(s.psi, f, len(f)-1)))
        s.Psi = sc(D(2)**depth, mul(s.psi, g, len(g)-1))                                            # P A_depth
    def L(s, f):
        o = len(f)-3; f1 = der(f)
        return add(sc(D(4), der(mul(s.inv, f1, o+1))), sc(D(8), mul(mul(s.inv, s.om, o), f1, o)), mul(s.Y, f, o))
    def cov(s, f): return add(der(f), mul(s.om, f, len(f)-2))
    def G(s, f): f = vals(f); return mul(s.cov(f), vals(s.inv1), len(f)-2)
    def Gb(s, f):
        o = len(f)-2; u = vals(f); g = mul(vals(s.cov(u)), s.kappa, o); h = mul(s.turn, u, o)
        return [(f[k][1] + g[k][0] + h[k][0], O) for k in range(o+1)]
    def GG(s, f): return s.G(s.Gb(f))
    def scalar(s, f):                                          # the same three for a scalar function: no connection, no rotation of the frame
        o = len(f)-2; f1 = mul(vals(der(vals(f))), vals(s.inv1), o); g = mul(vals(der(vals(f))), s.kappa, o)
        fb = [(f[k][1] + g[k][0], O) for k in range(o+1)]; return f1, fb, mul(der(fb), vals(s.inv1), o-1)
minus = lambda a, b: [(x[0]*SL-y[0], O) for x, y in zip(a, b)] # differences of majorants, with a margin of 1e-20
C1, C0, C2, J1M, J2M, BETA = D("0.8258"), D("0.797885"), D("0.8700"), D("0.58187"), D("0.4866"), D("1.7481")
J32 = D("0.1757")                                              # |J_2(z)| <= J32 z^(3/2)
B5 = D("0.63906")                                              # B(5/2, 3/4)
def outer(eta, n=400):                                         # floating point upper sum (each factor at its worst end), as in curved_constants.py
    e = float(eta); wmax = (1-math.sqrt(2*e))**.25; s = 0.0
    for i in range(n):
        w0, w1 = wmax*i/n, wmax*(i+1)/n; hi, lo = 1-w0**4, max(1-w1**4, math.sqrt(2*e)); b = math.sqrt(lo*lo-e)
        s += 4*(w1-w0)*hi*hi*(1+lo)**-.75*(2*b)**-.25*(1+b)**-2.25
    return D(s*(1+1e-9))
def rest(t):
    """Lemma P5: z with |c_T(dd'Z_2) + m^2 Z_2,00'| <= z t^2 for distances up to t"""
    g, g2 = Geo(t), Geo(t, 2, 10, 1); w, w2 = Geo(R2*t, 1, 3, 1), Geo(R2*t, 2, 10, 1)
    h = w.S*w.S - 1; assert h < D("0.8")
    cp = root((1+h)/low(I, h)); xp = 1 - dn(I, 1+cp); p = v(g.psi)
    def tstar(a, b):                                           # (1/4 pi) int |A_1/2| + |Z_1|, over t^2; a on |y| <= t, b on |y| <= 2^(1/2) t
        g0 = v(b.dens); dd = mul(b.dens, b.inv, 1); al = low(I, dd[0][0]-1); assert al > 0
        b1 = 4*g0*v(b.inv)*v(b.om)
        b2 = g0*(4*v(b.inv)*v(b.om, 1) + 4*v(b.inv, 1)*v(b.om) + 2*b.lp0*v(b.inv)*v(b.om) + 4*v(b.inv)*v(b.om)**2 + b.z0*v(b.R))
        rate = max((dd[1][0]/2 + b1 + b2*t)/al, b.lp0)
        e6 = g0*g0/al*expo(rate*t)*(4*PI_UP/3)*4/35/6
        return (v(a.A[1])/2*p*p*PI_UP/3*xp**3*t*t + e6*v(a.PA1)/2*t**4)/(4*PI_LO)
    T1, T2 = tstar(g, w), tstar(g2, w2)
    al = O; cc = g.S*R2*xp*t*t/2/low(I, g.n0)
    for _ in range(200): al = cc*expo(al)
    al *= 1 + D("1e-9"); assert cc*expo(al) <= al and al < 1; es = expo(al)
    eta = 2*es*es*(g.C - 1 + g.S - 1)/low(I, g.n0); assert 2*eta < 1
    e2 = 2*eta; I12 = B5*outer(eta) + p*p*root(root(e2)*e2/(low(I, e2)*DN.sqrt(low(I, e2)))*PI_UP/36)
    c43 = expo(C1.ln()*4/3 - D(2).ln()*2/3 + D("1e-20")); be = D(2)/5*BETA
    A3, P3 = g.A[3], g.Psi; a, da, db, dab = v(A3), v(g.G(A3)), v(g.Gb(A3)), v(g.GG(A3)); f, df, dfb, dfab = v(P3), v(g.G(P3)), v(g.Gb(P3)), v(g.GG(P3))
    tw = t*t*v(g.w)
    zA = a*(D(3)/16 + (3 + D("7.5")*tw)/16 + J2M/8) + 3*t*(da+db)/16 + 12*dab*t*t/64
    a0, a1, a2 = xp*xp*f/2, 2*xp*t*(df+dfb) + f*v(g.inv1), dfab*t*t
    cone = p*xp*xp/2
    zF = 12*es*es*(a0*(cone + p*C0*C1*I12) + a1*(cone/16 + p*c43*be/8) + a2*(cone/64 + p*J32/8*C1*be)) + 24*es*es*T2*(a0 + a1/16 + a2/64)
    zm = es*f*(J2M/8*(cone+T1) + p*C1*C2/8*be)
    return g, zA + t*t*(zF + zm), dict(A3=a, Psi=f, dPsi=df, dbPsi=dfb, ddPsi=dfab, es=es, xp=xp, T1=T1, T2=T2, I12=I12, zA=zA, zF=t*t*zF, zm=t*t*zm)
def psi_mixed(r):                                              # psi on the geodesic in both variables, orders up to 5
    P = lambda l: [(a, O) for a in l]; N = 5; x = P([r, D(2)] + [O]*N); q = mul(mul(x, x, N), P([I/fac(k) for k in range(N+1)]), N)
    S = entire(q, cS, N); n = [(S[0][0]-1, O)] + S[1:]; l1 = mul(der(n), recip(n, N), N-1); f = [expo(-(DN.ln(low(I, n[0][0])))*3/2)]
    for k in range(N): f.append(sum((l1[i][0]*f[k-i] for i in range(k+1)), O)*D(3)/2/(k+1))
    return f
def delta(eps):
    r = root(eps); h = r/2; n0, n1, n2 = r*r/BEAM, r/(2*PI_LO), I
    G1 = lambda a, b: a*n1 + b*n0
    G2 = lambda a, b, c: a*n2 + 2*b*n1 + c*n0
    pw = lambda j: (h**j if j else I, (j*(h**(j-1) if j > 1 else I)) if j else O, D(2) if j == 2 else O)
    s1 = lambda j: G1(*pw(j)[:2]); s2 = lambda j: G2(*pw(j)); k1, k2 = G1(h, I), G2(h*h/2, h, I)
    I2 = lambda f, c: c*n1*n1 + (h*v(f, 1)*s2(0) + v(f, 1)*s2(1) + v(f, 2)*s2(2) + r*6*v(f, 3)*k2)*n0           # int u^2 |b^|/pi, c bounds B(0,0)
    I1 = lambda f, c: ((c + h*v(f, 1))*s1(0) + v(f, 1)*s1(1) + r*2*v(f, 2)*k1)*n0
    I0 = lambda f, c: (c + h*v(f, 1) + r*v(f, 1))*n0*n0
    F = psi_mixed(r); M = lambda i, j: fac(i)*fac(j)*F[i+j]
    sup = lambda j, i: M(j, i) if i+j >= 3 else M(j, 3-j)*h**(3-i-j)/fac(3-i-j)
    E2 = lambda j: G2(sup(j, 0), sup(j, 1), sup(j, 2)); F2 = G2(M(3, 0), M(3, 1), M(3, 2)); q = I/4
    I4 = q*(2*s2(2)*n2 + 2*s2(1)**2) + sum((s2(j)/fac(j)*E2(j) for j in range(3)), O) + r*k2*F2
    g, z, info = rest(r); A0, A1, A2 = g.A[0], g.A[1], g.A[2]; x = g.x; N = 5
    dU, dUb, ddU = g.G(A0), g.Gb(A0), g.GG(A0); d1, d1b, dd1 = g.G(A1), g.Gb(A1), g.GG(A1); d2, d2b, dd2 = g.G(A2), g.Gb(A2), g.GG(A2)
    tw = mul(mul(x, x, N), g.w, N); sh = lambda f: f[1:]
    P1, P1b, PP = g.scalar(A0)                                 # part of the scalar factor: c_T <= 3 |dd'psi|, a <= 3 (|d psi| + |d' psi|)
    ddU, dU, dUb = minus(ddU, PP), minus(dU, P1), minus(dUb, P1b)
    Bb = add(sc(D(12), ddU), sc(D(3), PP), sc(D(6)/4, A1), sc(D(15)/4, mul(tw, A1, N)), sc(D(6)/4, mul(x, add(d1, d1b), N)))   # with D_0
    Bc = add(sc(D(3)/2, mul(g.psi, g.w, N)), sc(D(3), sh(add(dU, dUb))), sc(D(3)/2, sh(add(P1, P1b))), sc(D(3)/4, A1))                        # with t D_0'
    B1 = add(sc(D(12), dd1), sc(D(6)/4, A2), sc(D(15)/4, mul(tw, A2, 3)), sc(D(6)/4, mul(x, add(d2, d2b), 3)))   # with D_1
    info["dd'U"] = v(ddU, 1); info["dd'psi"] = v(PP, 1)
    p = dict(psi=2*I4, D0=2*I2(Bb, D(1)), tD0=4*I2(Bc, D(1)), mD1=2*D("0.448")*I2(A1, D(3)), D1=2*r*I1(B1, D("5.08")))
    As, dAs = D("2.5")*v(A2), D("2.5")*v(d2b)
    p["mD2"] = (2*As*n0*n0 + As*r*n0*n1 + dAs*r*n0*n0)/2
    p["loc"] = 10*D("17.5")*n0*n0
    p["D2"] = D("1.2248")*v(dd2)*r*r*n0*n0
    p["Z"] = 2*z*r*r*n0*n0/D("2.4494897427")
    return sum(p.values(), O), 2*I0(B1, D("5.08")), p, z, info
# table of Theorem 10 of the preprint "How fast can a nonsingular universe with quantum fields expand?": Delta and l of a scalar field with a mass
SCAL = {"0.01": ("0.03", "0.0005"), "0.02": ("0.09", "0.002"), "0.03": ("0.17", "0.0055"), "0.04": ("0.29", "0.012"), "0.05": ("0.47", "0.0225"), "0.06": ("0.75", "0.039")}
# table of Theorem P2: Delta_P and l_P
TAB = {"0.01": ("0.096", "0.0015"), "0.02": ("0.36", "0.0099"), "0.03": ("0.93", "0.035"), "0.04": ("2.09", "0.091"), "0.05": ("4.43", "0.198"), "0.06": ("9.25", "0.383")}
PAPER = {"0.01": ("0.0653", "0.00093", "4.4e4"), "0.02": ("0.2699", "0.0079", "2.1e5"), "0.03": ("0.7556", "0.0294", "6.1e5"), "0.04": ("1.7985", "0.0789", "1.5e6"), "0.05": ("3.9542", "0.1749", "3.2e6"), "0.06": ("8.4893", "0.3431", "6.7e6")}   # Delta_1, l_1, z as printed in Appendix B
if __name__ == "__main__":
    g = Geo(O); print("coincidence bounds: |V_0| %.4g |V_1| %.4g |V_2| %.4g |P A_3| %.4g" % (v(g.A[1])/2, v(g.A[2])/4, v(g.A[3])/8, v(g.Psi)))
    check("coefficients of one-forms at coincidence: |V_0| <= 2.84, |V_1| <= 17.5, as in Lemma 38 of the paper on light", v(g.A[1])/2 <= D("2.84") and v(g.A[2])/4 <= D("17.5"))
    J = lambda n, z: sum((-1)**k*(z/2)**(2*k+n)/math.factorial(k)/math.factorial(k+n) for k in range(60))
    zz = [i*0.002 for i in range(1, 6001)]; j1, j2 = [J(1, z) for z in zz], [J(2, z) for z in zz]
    check("numbers for Bessel functions up to z = 12 (floating point; beyond it the envelope decreases): c_1, c_2, sup J_1, sup J_2, sup J_2 z^(-3/2)",
          max(b*z**.5 for b, z in zip(j1, zz)) < .8257 and max(abs(b)*z**.5 for b, z in zip(j2, zz)) < .8699 and max(j1) < .58187 and max(j2) < .4866 and max(b/z**1.5 for b, z in zip(j2, zz)) < .1757)
    check("arccosh(x)/x^2 < 0.448, not < 0.447", .447 < max(math.acosh(x)/x/x for x in [1+i*1e-4 for i in range(1, 40000)]) < .4479)
    sums, own = {}, {}
    for e in SCAL:
        d, l, p, z, i = delta(D(e)); own[e] = (d, l, z); sums[e] = (d + D(SCAL[e][0]), l + D(SCAL[e][1]))
        print("eps %s  Delta_1 <= %.6f  l_1 <= %.7f  z <= %.6g | " % (e, d, l, z) + " ".join("%s %.4f" % (k, x) for k, x in p.items()))
        print("     " + " ".join("%s %.3g" % (k, x) for k, x in i.items()), flush=True)
        check("eps %s: with the scalar part Delta_P <= %.4f <= %s, l_P <= %.5f <= %s" % ((e, sums[e][0], TAB[e][0], sums[e][1], TAB[e][1])), sums[e][0] <= D(TAB[e][0]) and sums[e][1] <= D(TAB[e][1]))
    check("Delta_1, l_1 and z are not larger than the numbers in Appendix B", all(own[e][j] <= D(PAPER[e][j]) for e in PAPER for j in range(3)))
    check("control rejected: numbers 7 per cent smaller, each single number of the table in Theorem P2", all(sums[e][j] > D(TAB[e][j])*D("0.93") for e in TAB for j in (0, 1)))
    check("control rejected: numbers 6 per cent smaller, each single number in Appendix B", all(own[e][j] > D(PAPER[e][j])*D("0.94") for e in PAPER for j in range(3)))
    check("both functions increase", all(sums[a][j] < sums[b][j] for j in (0, 1) for a, b in zip(list(TAB), list(TAB)[1:])))
    check("control: order nine of the base derivative is used and order ten is not", g.R[10][1] != g.R[10][1] and v(g.GG(g.Psi)) == v(g.GG(g.Psi)))
    print("RESULT ALL CHECKS PASSED" if not bad else "RESULT CHECKS FAILED"); sys.exit(1 if bad else 0)
