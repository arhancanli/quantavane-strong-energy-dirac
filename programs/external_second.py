"""Second program for the section on external fields (Theorems X3 and X4, Propositions X5 and X6). Floating point, no part of a proof.

Part A  the functions D_F and l_F of Theorem X4 with another method: analytic functions on a circle and a fast Fourier transform.
        Same estimates as external_constants.py, other arithmetic.
Part B  an exact test in a constant magnetic field, from the Landau levels: b = |eB|, worldline at rest, window of length 1.
Part C  the ground state in a constant magnetic field (Proposition X5); the norm of the term with F in the square of the Dirac operator;
        the change of variable for a mass M(s) (Proposition X6)
Part D  lengths allowed by the hypotheses for some magnetic fields (a table, nothing is checked)
Controls are wrong statements which the program has to reject."""
import math
import numpy as np
bad = 0
def check(name, cond):
    global bad
    bad += not cond; print(("ok      " if cond else "FAILED  ") + name, flush=True)
def control(name, cond): check("control rejected: " + name, not cond)      # cond is a wrong statement
P2 = math.pi**2

# Part A. Units K = 1; the majorant of sqrt(2) |eF| along a ray is e^z
M, RHO = 64, 0.35; zc = RHO*np.exp(2j*np.pi*np.arange(M)/M)
gx, gw = np.polynomial.legendre.leggauss(24); gx, gw = (gx + 1)/2, gw/2
def co(f): return (np.fft.fft(f)/M/RHO**np.arange(M)).real[:14]                  # Taylor coefficients of samples
def ev(c): return np.polyval(np.asarray(c, complex)[::-1], zc)
def d(f): c = co(f); return ev([k*c[k] for k in range(1, 14)])
def ave(f, p): c = co(f); return ev([c[k]/(k + p + 1) for k in range(14)])       # int_0^1 l^p f(l z) dl
def geo(r, conn=2**-.5):
    x = r + zc; E = lambda p: sum(w*l**p*np.exp(l*zc) for l, w in zip(gx, gw))
    om = conn*x*E(1); Y = 4*conn*x*E(2) + 4*om**2 + np.exp(zc); L = lambda f: 4*d(d(f)) + 8*om*d(f) + Y*f
    V0 = ave(Y, 0)/2; P0 = L(V0); V1 = ave(P0, 1)/2; P1 = L(V1); g = lambda f: d(f) + om*f
    return dict(om=co(om), V0=co(V0), P0=co(P0), V1=co(V1), P1=co(P1), g0=co(g(V0)), g1=co(g(V1)), gP=co(g(P1)), t1=co(4*ave(om**2, 0)))
B = lambda a, b: math.gamma(a)*math.gamma(b)/math.gamma(a + b)
th = (np.arange(200000) + .5)*np.pi/2/200000; v = np.sin(th)
Iout = B(2.5, .75)*(v**2*np.cos(th)**-.5*(2*v)**-.25*(1 + v)**-2.25).sum()*np.pi/2/200000; beta = .5*B(1.5, .25)
c0, c1, j1 = math.sqrt(2/math.pi), .825031, .581866
def DF(eps, massless=False, **kw):
    r = math.sqrt(eps); h = r/2; a, b = r*r/22.3732854, r/(2*math.pi)            # ||chi||, ||chi'|| for ||chi''|| = 1
    G, W = geo(r, **kw), geo(math.sqrt(2)*r, **kw); x = .5; f = G["t1"]; bt = [32*G["g0"][k+1] + 8*G["V1"][k] for k in range(3)]
    first = .75*a*(h*f[1] + f[1]*(h + 2*b) + f[2]*(h*h + 4*h*b + 2*a) + 6*r*f[3]*(h*h/2 + 2*h*b + a))
    log = 1.5*r*a*(bt[0]*b + (bt[1] + 2*r*bt[2])*(h*b + a)); l = 1.5*a*a*(bt[0] + r*bt[1])
    e6 = math.exp(r*(4*W["om"][0] + r*(4*W["om"][1] + 4*W["om"][0]**2 + 1)))*(4*math.pi/3)*(4/35)/6
    T = (G["V0"][0]*math.pi/3*x**3*eps + e6*G["P0"][0]*eps**2)/(4*math.pi); mu, dm = G["P1"][0], G["gP"][0]; o = 0 if massless else 1
    z3 = 4*(2*x*mu*(x*x/2 + o*c0*c1*Iout + T) + 4*dm*r*(x*x/4 + o*c1**(4/3)*2**(-2/3)*.4*beta + T/2))
    zz = mu*(j1*(x*x/2 + T) + c1*c1*.4*beta)
    parts = [first, log, 12*r*G["g1"][0]*a*a, o*.75*1.6*16*G["V1"][0]*a*a, 1.5*(z3 + 4*o*zz)*eps/math.sqrt(6)*a*a, 6*G["V1"][0]*a*a]
    return sum(parts), l, parts, bt[0]
TABLE = {.01: (.00005, .00005, .000012), .02: (.00021, .00020, .00005), .04: (.00095, .00089, .00023), .06: (.0024, .0023, .00056),
         .1: (.0079, .0073, .0018), .2: (.044, .040, .0093), .3: (.13, .12, .026), .5: (.56, .48, .093)}
FIRST = {.01: (.000047, .000044, .0000112), .02: (.000206, .000192, .0000490), .04: (.000944, .000880, .0002230), .06: (.002364, .002203, .0005524),
         .1: (.007815, .007251, .0017787), .2: (.043442, .039657, .0092130), .3: (.126855, .113460, .0250201), .5: (.557135, .476682, .0921908)}   # printed by external_constants.py
agree = fits = small = wrong = True
print("eps | D_F (m > 0)  D_F (m = 0)  l_F | ratios to external_constants.py")
for e in TABLE:
    A, l, p, _ = DF(e); row = (A, DF(e, True)[0], l)
    print("%4s | %.6f %.6f %.7f | " % (e, *row) + " ".join("%.4f" % (x/y) for x, y in zip(row, FIRST[e])), flush=True)
    agree &= all(abs(x/y - 1) < .012 for x, y in zip(row, FIRST[e])); fits &= all(x <= y for x, y in zip(row, TABLE[e])); small &= all(x <= .8*y for x, y in zip(row, TABLE[e]))
    wrong &= abs(DF(e, conn=.5)[0]/FIRST[e][0] - 1) < .012
check("both programs agree to 1.2 per cent", agree); check("the table of Theorem X4 is an upper bound", fits)
control("the table with numbers 20 per cent smaller", small); control("the factor 1/2 in the place of 2^(-1/2) for the connection", wrong)
A, l, p, b0 = DF(1e-8); hand = [.0258, .3139, 0, .0266, 0, .0083]             # leading coefficients computed by hand
print("eps -> 0: b(0) %.3f, D_F/eps^2 %.4f, l_F/eps^2 %.4f, parts/eps^2 " % (b0, A*1e16, l*1e16) + " ".join("%.4f" % (q*1e16) for q in p))
check("leading coefficients as computed by hand (sum 0.3746, l_F 0.0882)", all(abs(q*1e16 - y) < 5e-4 for q, y in zip(p, hand)) and abs(l*1e16 - .0882) < 2e-4)

# Part B. Route 1: Landau levels; state independent lower bound -Q_vac + S_vac ||chi||^2. Route 2: the formula of the proof to the order b^2, with
# nu_2 = (4/3) b^2 and tr V_1 = b^2/3
def cq(u):                                                     # Fourier transform of 630^(1/2)(1/4 - v^2)^2, |v| <= 1/2
    z = u/2; zl = np.maximum(z, .3); j2 = (3/zl**3 - 1/zl)*np.sin(zl) - 3/zl**2*np.cos(zl)
    return np.sqrt(630)/30*np.where(z < .3, 1 - z*z/14 + z**4/504 - z**6/33264, 15*j2/zl**2)
def simp(y, h): return h/3*(y[0] + y[-1] + 4*y[1:-1:2].sum() + 2*y[2:-1:2].sum())
def weight(u, m, b):                                           # weight from the Landau levels, minus the one without field
    out = np.zeros_like(u)
    for i, ui in enumerate(u):
        for eta in (1, -1):
            U = ui - eta*m/2
            if U <= m: continue
            n = np.arange(0, int((U*U - m*m)/(2*b)) + 1); M2 = 2*n*b + m*m; k = np.sqrt(np.maximum(U*U - M2, 0)); a = np.arcsinh(k/np.sqrt(M2))
            f = .5*(U*k - M2*a) - eta*m*(U*a - k); f[0] *= .5
            X = U/m; R = np.sqrt(X*X - 1); J0 = .5*(X*R - np.arccosh(X)); J1 = R**3/3; J2 = .25*(X*R**3 + J0)
            out[i] += b/(2*P2)*f.sum() - m**4/(2*P2)*(X*J1 - J2 - eta*(X*J0 - J1))
    return out
def bracket(x):                                                # 1/3 - 1/x^2 + 1/sinh(x)^2
    return np.where(x < .05, x*x/15 - 2*x**4/189, 1/3 - 1/x**2 + 1/np.sinh(np.clip(x, .05, 300))**2)
def I(q, N=8000):                                              # int_0^infinity (dx/x) e^(-x/q) (1/3 - 1/x^2 + 1/sinh(x)^2)
    y = np.linspace(math.log(1e-5), math.log(60*q + 60), N + 1); x = np.exp(y); return simp(np.exp(-x/q)*bracket(x), y[1] - y[0])
def bessel(x):
    t = (np.arange(200) + .5)*np.pi/200
    return np.cos(t[None, :] - x[:, None]*np.sin(t)[None, :]).mean(1)
def corr(t, N=400):                                            # int chi(s) chi(s+t) ds
    w = np.linspace(-.5, .5, N + 1); c = lambda x: np.sqrt(630)*np.maximum(.25 - x*x, 0)**2*(abs(x) <= .5)
    return np.array([simp(c(w)*c(w + q), w[1] - w[0]) for q in t])
u = np.linspace(0, 36, 361)[1:]; du = u[1] - u[0]; F = cq(u)**2; unit = 504/(12*P2); t = np.linspace(0, 1, 201); ct = corr(t); res = []
print("m r | b r^2 | field part/b^2 from Landau levels, from the formula of the proof | field part in the unit 504/12 pi^2 | eps = 2^(1/2) b r^2 | D_F + l_F L")
for m in (.5, 1.7, 5.):
    for b in (.01, .04):
        sv = -b*b/(8*P2)*I(b/m**2); ex = (weight(u, m, b)*F).sum()*du/np.pi - sv; eps = math.sqrt(2)*b; A, l, _, _ = DF(eps); th0 = A + l*max(0, math.log(2/m))
        ac = sum(np.arccosh(np.maximum(u/m + s, 1)) for s in (.5, -.5)); C = (ac*F).sum()*du/np.pi*(2/3)/(16*P2)
        w = np.where(t > 0, np.sin(m*t/2)*bessel(m*t)/np.maximum(t, 1e-12), 0); E = -2*simp(w*ct, t[1])/(24*P2); G = 1/(24*P2)
        res.append((ex/b**2, C, E, G, ex/unit, th0, b))
        print("%.1f | %.2f | %+.6f %+.6f | %.2e | %.4f | %.2e" % (m, b, ex/b**2, C + E + G, ex/unit, eps, th0), flush=True)
low = [x for x in res if x[6] == .01]; near = lambda x, y: abs(x[0] - y) < 2e-4 + .02*abs(x[1])
check("Landau levels and the formula of the proof agree to the order b^2", all(near(x, x[1] + x[2] + x[3]) for x in low))
control("trace anomaly with the other sign", all(near(x, x[1] + x[2] - x[3]) for x in low))
control("tr A_2 of a charge without spin", all(near(x, -x[1]/2 - x[2]/2 + x[3]) for x in low))
check("the exact field part is smaller than D_F + l_F L", all(abs(x[4]) <= x[5] for x in res))

# Part C
print("b/m^2 | <S_uu>/b^2 in the ground state, c_5 = 0")
qs = (.1, 1., 10., 80., 1e4); Iq = [I(q) for q in qs]
for q, y in zip(qs, Iq): print("%g | %.6f" % (q, -y/(8*P2)), flush=True)
x = np.exp(np.linspace(math.log(1e-3), math.log(400), 40001)); g = bracket(x)
check("0 < 1/3 - 1/x^2 + 1/sinh(x)^2 <= min(x^2/15, 1/3)", (g > 0).all() and (g <= np.minimum(x*x/15, 1/3)*(1 + 1e-6)).all())
control("the same with x^2/16", (g <= x*x/16).all())
check("I(q) <= q^2/15 and I(q) <= 1/6 + (1/3) log(1 + q/5^(1/2))", all(y <= q*q/15 and y <= 1/6 + math.log(1 + q/math.sqrt(5))/3 for q, y in zip(qs, Iq)))
check("I(q) >= (1/12 e) log(q/2) for q > 2", all(y >= math.log(q/2)/12/math.e for q, y in zip(qs, Iq) if q > 2))
s1, s2, s3 = np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1]); Z = np.zeros((2, 2)); E2 = np.eye(2)
gam = [np.block([[Z, E2], [E2, Z]])] + [np.block([[Z, s], [-s, Z]]) for s in (s1, s2, s3)]; rng = np.random.default_rng(1); ratio = []
for k in range(4000):
    f = np.triu(rng.normal(size=(4, 4)), 1); f[0] *= (1, 3)[k % 2]
    if k == 0: f = np.zeros((4, 4)); f[0, 1] = 1.; f[1, 2] = 1.                # electric and magnetic parts orthogonal and of the same size
    f = f - f.T; S = sum(.5j*f[a, b]*gam[a] @ gam[b] for a in range(4) for b in range(4)); ratio.append(np.linalg.norm(S, 2)/np.linalg.norm(f, 2))
check("the norm of (i/2) F_ab gamma^a gamma^b is at most 2^(1/2) times the norm of F (largest ratio %.6f)" % max(ratio), max(ratio) <= math.sqrt(2)*(1 + 1e-9))
control("the same with 1.4 in the place of 2^(1/2)", max(ratio) <= 1.4)
N = 4000; s = np.linspace(-.5, .5, N + 1); h0 = s[1] - s[0]; c = (.25 - s*s)**3; cp = -6*s*(.25 - s*s)**2; cpp = -6*(.25 - s*s)**2 + 24*s*s*(.25 - s*s)
Om = np.exp(.7*np.sin(3*s) + s); h = 2.1*np.cos(3*s) + 1; hp = -6.3*np.sin(3*s); f = Om**1.5*c; der = lambda y: np.gradient(y, h0, edge_order=2)
left = simp((der(der(f)/Om)/Om)[2:-2]**2*Om[2:-2], h0); right = simp((cpp + 2*h*cp + 1.5*(hp + h*h/2)*c)**2, h0); no = simp((cpp + 2*h*cp + 1.5*hp*c)**2, h0)
check("change of variable for M(s): %.6f %.6f" % (left, right), abs(left/right - 1) < 1e-4); control("the same without the term h^2/2", abs(left/no - 1) < 1e-3)

# Part D. The magnetic part of the hypotheses is 2^(1/2) e B r^2/hbar <= eps; bounds on the derivatives come in addition
eh = 1.602176634e-19/1.054571817e-34; rmax = lambda B, eps: math.sqrt(eps/math.sqrt(2)/eh/B)
print("field, tesla | largest r in metres for eps = 0.06, for eps = 0.5")
for name, Bt in (("nanogauss", 1e-13), ("microwave background, rms", 2.29e-10), ("galaxy, 5 microgauss", 5e-10), ("earth", 5e-5), ("1 tesla", 1.)):
    print("%s, %.3g | %.2e  %.2e" % (name, Bt, rmax(Bt, .06), rmax(Bt, .5)))
print("RESULT ALL CHECKS PASSED" if not bad else "RESULT CHECKS FAILED")
