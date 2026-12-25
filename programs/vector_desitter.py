"""Test of formula (V16) of the paper "A strong energy inequality for free Dirac and vector fields of any mass" in de Sitter space, H = 1, exact two-point function of the massive vector field
(Allen and Jacobson: alpha g_ab' + beta n_a n_b', gamma = alpha - beta a hypergeometric function). Along a geodesic, for t -> 0+, the imaginary part of
  sum_(a<b) F_ab F_a'b'/2 + m^2 A_0 A_0' - d_s d_s' W0    (that is, of -X)
has to be -[m^4 + m^2 (rho_0/2 + rho_s/6)]/16 pi; for rho_0 = 3, rho_s = -3 this is -(m^4 + m^2)/16 pi. The real part has to be
[12/t^4 + (5 m^2/2 - 2)/t^2 + ...]/4 pi^2. mpmath, 40 digits. This tests two combinations
of the coefficients of (V16); b and b_1 vanish here, and the inequality itself is not tested. Control: the coefficient 2 in the place of 1 of m^2."""
import sys
from mpmath import mp, mpf, mpc, hyp2f1, gamma, sqrt, pi, cosh, sinh, sin, cos, taylor, diff, cot, log
mp.dps = 40
def conv(a, b): return [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(min(len(a), len(b)))]
def dser(a): return [(k+1)*a[k+1] for k in range(len(a)-1)]
# a term is (series of the coefficient in mu, tuple of factors); factors: ('n',i), ('N',i') , ('g',i,j), ('G',i',j'), ('p',i,j')
def grad(terms, ix, primed, A, C):
    out = []; ApC = [x+y for x, y in zip(A, C)]
    for c, fs in terms:
        out.append((dser(c), fs+(('N', ix) if primed else ('n', ix),)))
        for q, f in enumerate(fs):
            rest = fs[:q]+fs[q+1:]; same, other = ('N', 'n') if primed else ('n', 'N')
            mixed = lambda i, j: ('p', j, i) if primed else ('p', i, j)              # first index of the kind of ix
            GG = 'G' if primed else 'g'
            if f[0] == same: out += [(conv(c, A), rest+((GG, ix, f[1]),)), ([-x for x in conv(c, A)], rest+((same, ix), (same, f[1])))]
            elif f[0] == other: out += [(conv(c, C), rest+(mixed(ix, f[1]),)), (conv(c, C), rest+((same, ix), (other, f[1])))]
            elif f[0] == 'p':
                i, j = (f[2], f[1]) if primed else (f[1], f[2])                          # i of the kind of ix, j of the other kind
                m = [-x for x in conv(c, ApC)]
                out += [(m, rest+((GG, ix, i), (other, j))), (m, rest+(mixed(ix, j), (same, i)))]
    return out
eta = lambda i, j: 0 if i != j else (-1 if i == 0 else 1)
def value(terms, idx):
    s = mpc(0)
    for c, fs in terms:
        v = c[0]
        for f in fs:
            k = [idx[x] for x in f[1:]]
            v *= (mpc(0, 1) if k[0] == 0 else 0) if f[0] == 'n' else (mpc(0, -1) if k[0] == 0 else 0) if f[0] == 'N' else eta(*k)
            if v == 0: break
        s += v
    return s
def exact(m2, t, side):
    """(-X)(t) and W0(t); mu = i t, the side of the cut fixed by a small shift of t"""
    mu0 = mpc(0, 1)*(t+mpc(0, 1)*side*mpf(10)**-34); a, b = (5+sqrt(mpc(1-4*m2)))/2, (5-sqrt(mpc(1-4*m2)))/2; p = -3*gamma(a)*gamma(b)/(64*pi**2*m2)     # sign: gamma = -D0"/m^2 at short distance
    z = lambda mu: (1+cos(mu))/2
    z0 = z(mu0); g = [p*hyp2f1(a, b, 3, z0)]; f1 = p*a*b/3*hyp2f1(a+1, b+1, 4, z0)
    ga = [g[0], f1]                                                                        # Taylor series in z from the equation z(1-z)g'' + (3-6z)g' - ab g = 0
    for k in range(5): ga.append(-((k+1)*ga[k+1]*(k*(1-2*z0)+3-6*z0) - ga[k]*(k*(k-1)+6*k+a*b))/((k+2)*(k+1)*z0*(1-z0)))
    N = 7; dz = [mpc(0)]+[diff(z, mu0, k)/mp.factorial(k) for k in range(1, N)]
    comp = lambda co: [sum(x) for x in zip(*pw(co, dz, N))]
    def pw(co, dz, N):
        P = [mpc(1)]+[mpc(0)]*(N-1); r = []
        for c in co: r.append([c*x for x in P]); P = conv(P, dz)
        return r
    gs = comp(ga); A = [mpc(x) for x in tay(lambda x: cos(x)/sin(x), mu0, N)]; C = [mpc(x) for x in tay(lambda x: -1/sin(x), mu0, N)]
    Ci = tay(lambda x: -sin(x), mu0, N); d = dser(gs); al = [-x for x in conv([x/3+y for x, y in zip(d, conv(A, gs))], Ci)]; be = [x-y for x, y in zip(al, gs)]
    Q = [(al, (('p', 'c', 'd'),)), (be, (('n', 'c'), ('N', 'd')))]
    M = grad(grad(Q, 'b', True, A, C), 'a', False, A, C); R = range(4)
    cT = sum(value(M, dict(a=i, b=i, c=j, d=j)) - value(M, dict(a=i, b=j, c=j, d=i)) for i in R for j in R)/2
    div = sum(eta(i, i)*value(grad(Q, 'a', False, A, C), dict(a=i, c=i, d=0)) for i in R)
    h = sqrt(mpc(mpf(9)/4-m2)); u, v = mpf(3)/2+h, mpf(3)/2-h; q = gamma(u)*gamma(v)/(16*pi**2)
    w = [q*hyp2f1(u, v, 2, z0), q*u*v/2*hyp2f1(u+1, v+1, 3, z0)]
    for k in range(3): w.append(-((k+1)*w[k+1]*(k*(1-2*z0)+2-4*z0) - w[k]*(k*(k-1)+4*k+u*v))/((k+2)*(k+1)*z0*(1-z0)))
    W = comp(w); return cT + m2*value(Q, dict(c=0, d=0)), -2*W[2]*(-1), W[0], div           # d^2/dt^2 = -d^2/dmu^2, so d_s d_s' W0 = -W0'' (t) = + W0''(mu)
def tay(f, x, n): return [diff(f, x, k)/mp.factorial(k) for k in range(n)]
bad = 0
for m2 in (mpf('0.5'), mpf(1), mpf(3), mpf(10)):
    t = mpf('0.002'); side = -1; S, dW, W0, div = exact(m2, t, side)
    if W0.imag*(m2-2) < 0: side = 1; S, dW, W0, div = exact(m2, t, side)
    minusX = S-dW; pred = -(m2**2+m2)/(16*pi); wrong = -(m2**2+2*m2)/(16*pi)
    lead = minusX.real*t**4*4*pi**2; second = (lead-12)/t**2                                 # flat part 12/(4 pi^2 t^4); next (5 m^2/2 - 2)/(4 pi^2 t^2)
    ok = abs(minusX.imag/pred-1) < 1e-4 and abs(div) < 1e-15*abs(S) and abs(W0.imag-(m2-2)/(16*pi)) < 1e-4 and abs(second-(5*m2/2-2)) < 2e-3
    rej = abs(minusX.imag/wrong-1) > 1e-2; bad += not ok or not rej
    print("m^2 %s: Im(-X) %s, formula %s | term with 1/t^2: %s, formula %s | divergence/|S| %s %s" % tuple([mp.nstr(m2, 3)]+[mp.nstr(x, 9) for x in (minusX.imag, pred, second, 5*m2/2-2, abs(div)/abs(S))]+["ok" if ok else "FAILED"]))
    print(("ok      " if rej else "FAILED  ")+"control rejected: imaginary part %s" % mp.nstr(wrong, 9))
print("RESULT CHECKS FAILED" if bad else "RESULT ALL CHECKS PASSED"); sys.exit(1 if bad else 0)
