"""Free Dirac and massive vector fields in Minkowski space, averaged along an inertial worldline: checks for the paper
"A strong energy inequality for free Dirac and vector fields of any mass".

Part 1  the supremum kappa of the weight W(u)/(u^4/12 pi^2) over all masses, with monotone cells and an exact primitive (used in the proof of Theorem 1)
Part 2  the bound for the window (630)^(1/2) (1/4 - v^2)^2
Part 3  the exact minimum of the averaged S_uu over all states with momenta below a cut-off, on a momentum grid
Part 4  the massive vector field: polarisation sums, the weight 3, and the improvement term
Controls are wrong statements which the program has to reject. Units: hbar = c = 1, length of the window r = 1."""
import math
import numpy as np
from numpy.polynomial.legendre import leggauss
bad = 0
def check(name, cond):
    global bad
    bad += not cond
    print(("ok      " if cond else "FAILED  ") + name, flush=True)
def control(name, cond):                      # cond is a wrong statement: it must come out false
    check("control rejected: " + name, not cond)

print("Part 1. The weight, x = u/m")
rt = lambda x: np.sqrt(np.maximum(x*x - 1, 0))
def prim(X, s):                               # int_1^X (X - w)(w - s)(w^2 - 1)^(1/2) dw, exact
    X = np.maximum(X, 1); q = rt(X); J0 = (X*q - np.arccosh(X))/2; J1 = q**3/3; J2 = X*q**3/4 + J0/4
    return X*J1 - J2 - s*(X*J0 - J1)
num = lambda x: 6*(prim(x - .5, 1) + prim(x + .5, -1))          # W/(m^4/12 pi^2), increasing in x
def cells(f, p, a, b, n=400000):                                # sup of f(x)/x^p for increasing f: on a cell at most f(right)/left^p
    x = np.linspace(a, b, n + 1); y = f(x); assert (np.diff(y) > -1e-9).all()
    return (y[1:]/x[:-1]**p).max()
kap = cells(num, 4, .5, 5) + 1e-6
print("      kappa on [1/2, 5]: at most %.5f; beyond 5: 1 + 9/2x^2 <= 1.18" % kap)
check("kappa <= 1.211", kap <= 1.211)
control("kappa <= 1.2", kap <= 1.2)
control("kappa <= 1, the value without a mass", kap <= 1)
g = lambda x: .5*(np.maximum(x - 1.5, 0)*rt(x - .5) + (x + 1.5)*rt(x + .5))
x = np.linspace(.5, 12, 200001)[1:]
check("g <= 3x^2/2 and g <= x^2 + 3/4", (g(x) <= 1.5*x*x + 1e-12).all() and (g(x) <= x*x + .75).all())
control("g <= 1.4 x^2", (g(x) <= 1.4*x*x).all())
t, wt = leggauss(400); err = 0                                  # the primitive against quadrature
for X in (.6, .75, 1.3, 1.7, 3., 8.):
    s = 0
    for sg in (1, -1):
        U = X - sg*.5
        if U > 1: a = math.acosh(U); y = a*(t + 1)/2; w = np.cosh(y); s += 6*((U - w)*(w - sg)*np.sinh(y)**2*wt).sum()*a/2
    err = max(err, abs(s/num(np.array(X)) - 1))
check("exact primitive agrees with quadrature, relative error %.0e" % err, err < 1e-8)

print("Part 2. The bound for the window, in units of 504/(12 pi^2 r^4)")
unit = 504/(12*np.pi**2); q4, g4 = leggauss(400)
def ft(f, w):                                                   # Fourier transform of an even function on [-1/2, 1/2]
    v = f(q4/2)*g4/2; w = np.abs(w).ravel(); return np.concatenate([np.cos(np.outer(w[i:i+20000], q4/2))@v for i in range(0, len(w), 20000)])
chi = lambda v: 630**.5*(.25 - v*v)**2
u = np.linspace(0, 1500, 300001); h = u[1]; F2 = ft(chi, u)**2
I0 = np.cumsum(F2[::-1])[::-1]*h - F2*h/2; I1 = np.cumsum((u*F2)[::-1])[::-1]*h - u*F2*h/2
def Q(m, c=.5):                                                 # T_uu - c T in the place of S_uu; c = 1/2 is the strong combination
    k = np.arange(.0125, 1000, .025); w = np.sqrt(k*k + m*m); s = 0
    for sg in (1, -1):
        e = w + c*sg*m; b = np.abs(e); i0 = np.interp(b, u, I0); i0 = np.where(e < 0, 2*I0[0] - i0, i0)
        s += (k*k*(1 - sg*m/w)*(np.interp(b, u, I1) - e*i0)).sum()*.025
    return s/(2*np.pi**3)/unit
check("without a mass the bound is the unit: %.5f" % Q(0), abs(Q(0) - 1) < 1e-3)

print("Part 3. Exact minimum over all states with momenta k r <= cut (sum of the negative eigenvalues, minus the filled sea)")
grid = np.linspace(0, 965, 193001); FT = ft(lambda v: chi(v)**2, grid)
def minimum(m, cut, c=.5):
    a, b = leggauss(int(cut) + 20); k = cut*(a + 1)/2; dk = cut*b/2; w = np.sqrt(k*k + m*m); n = len(w); tot = 0
    E = np.concatenate([w, -w]); K = np.concatenate([k, k]); dK = np.concatenate([dk, dk])
    for sg in (1, -1):                                          # eigenvalue of gamma^0; each occurs twice
        amp = np.sqrt(np.maximum(K*K*dK/(4*np.pi**2)*(1 + sg*m/E), 0))
        A = amp[:, None]*amp[None, :]*((E[:, None] + E[None, :])/2 - c*sg*m)*np.interp(np.abs(E[:, None] - E[None, :]), grid, FT)
        ev = np.linalg.eigvalsh(A); tot += 2*(ev[ev < 0].sum() - np.trace(A[n:, n:]))
    return tot/unit
print("   m r | bound  | minimum for the cut-offs 60, 120, 240, 480"); good = True; qmax = 0
for m in (0, .3, 1, 2, 3.4, 6, 12, 25):
    l = [minimum(m, c) for c in (60, 120, 240, 480)]; b = Q(m); good &= min(l) >= -b; qmax = max(qmax, b)
    print("  %5.1f| %.4f | %.4f %.4f %.4f %.4f" % (m, -b, *l), flush=True)
check("the bound holds for all of these states, and is at most 1.12 units for this window", good and qmax < 1.12)
control("a quarter of the bound holds for m = 0", minimum(0, 240) >= -.25*Q(0))
control("T_uu - 3T/2 has a bound that tends to zero for heavy fields", Q(25, 1.5) < Q(6, 1.5))

print("Part 4. The massive vector field")
rng = np.random.default_rng(1); eta = np.diag([1., -1, -1, -1]); dev = devk = 0
for _ in range(200):
    k = rng.normal(size=3)*2; m = rng.uniform(.05, 3); w = math.sqrt(k@k + m*m); p = np.array([w, *(-k)])     # lower indices
    P = -eta + np.outer(p, p)/m**2                              # sum over polarisations of e_a e_b
    sq = 0
    for i in (1, 2, 3):                                         # E_i ~ p_i e_0 - p_0 e_i, B from p_i e_j - p_j e_i
        v = np.zeros(4); v[0] = p[i]; v[i] = -p[0]; sq += .5*v@P@v
        for j in range(i + 1, 4): v = np.zeros(4); v[j] = p[i]; v[i] = -p[j]; sq += .5*v@P@v
    dev = max(dev, abs(sq + m*m*P[0, 0] - (3*w*w - 1.5*m*m))/w**2)
    kk = p[0] + p[3]; s2 = m*m*(np.array([1, 0, 0, 1.])@P@np.array([1, 0, 0, 1.]))                             # null vector (1,0,0,1)
    for j in (1, 2): v = np.array([-p[j], 0, 0, -p[j]]); v[j] += kk; s2 += v@P@v
    devk = max(devk, abs(s2 - 3*kk*kk)/w**2)
check("sum over polarisations of S_uu is 3w^2 - 3m^2/2, of the null component 3(k.p)^2", dev < 1e-9 and devk < 1e-8)
y = np.linspace(1.001, 60, 60000); q = rt(y); J0 = (y*q - np.arccosh(y))/2; J2 = y*q**3/4 + J0/4
wv = 4*(3*J2 - 1.5*J0)/y**4                                     # int_1^x (3w^2 - 3/2)(w^2 - 1)^(1/2) dw, relative to one massless scalar field
check("weight of the massive vector field at most 3 scalar fields (largest value found %.4f)" % wv.max(), wv.max() <= 3)
control("two scalar fields are enough (longitudinal mode left out)", wv.max() <= 2)
# improvement term z (g_ab box - d_a d_b) A_c A^c, classical longitudinal solutions A_0 = Delta psi, A_i = d_i d_t psi; X = A_c A^c on a small grid around the origin
def modes(l, k, m, t):
    w = math.sqrt(k*k + m*m); e = 1e-2/k
    shape = (lambda x, y, z: (x*x - y*y)*(1 - k*k*(x*x + y*y + z*z)/14 + k**4*(x*x + y*y + z*z)**2/504)) if l == 2 else (lambda x, y, z: z*(1 - k*k*(x*x + y*y + z*z)/10 + k**4*(x*x + y*y + z*z)**2/280))
    def X(p, s):
        gr = [(shape(*(np.array(p) + e*d)) - shape(*(np.array(p) - e*d)))/(2*e) for d in np.eye(3)]
        return (k*k*shape(*p)*math.cos(w*s))**2 - sum((w*math.sin(w*s)*a)**2 for a in gr)
    o = np.zeros(3); lap = sum(X(e*d, t) + X(-e*d, t) - 2*X(o, t) for d in np.eye(3))/e**2; dt = 1e-3/w; tt = (X(o, t + dt) + X(o, t - dt) - 2*X(o, t))/dt**2
    return lap, tt, w
lap, tt, w = modes(2, 3., 1., .3); check("l = 2: the Laplacian of A_cA^c is -2 |d d psi_t|^2, no time derivative", abs(lap/(-2*8*(w*math.sin(.3*w))**2) - 1) < 1e-2 and abs(tt) < 1e-6)
lap, tt, w = modes(1, 3., 1., .3); check("l = 1: the Laplacian is 2k^4 cos^2 + 2k^2 w^2 sin^2", abs(lap/(2*81*math.cos(.3*w)**2 + 18*(w*math.sin(.3*w))**2) - 1) < 1e-2 and abs(tt/(-2*w**4*math.cos(.6*w)) - 1) < 1e-2)
print("RESULT ALL CHECKS PASSED" if not bad else "RESULT CHECKS FAILED")
