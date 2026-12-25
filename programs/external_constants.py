"""Upper bounds for the functions D_F(eps) and l_F(eps) of Theorem X4 of the paper: a charged Dirac field in a given classical
electromagnetic field in flat spacetime.

Units K = 1, so sqrt(2) |e d^j F| <= 1 for j <= 7 on the light cones and the worldline has the length r = eps^(1/2);
everything is relative to 1/(12 pi^2) and ||chi''|| = 1.
The arithmetic with decimal numbers rounded upward is part A of curved_constants.py, which is read from the same folder.
The geometry is trivial here; the connection is i e A in the radial gauge and the potential is (i e/2) F_ab gamma^a gamma^b.
Controls are wrong statements which the program has to reject."""
from pathlib import Path
PART_A = Path(__file__).with_name("curved_constants.py").read_text().split("# Part B")[0]
exec(PART_A)
class GeoF(Geo):                                               # flat space: S = C = psi = 1, no terms from the curvature
    def __init__(s, r):
        N = NJ; Z = [O]*(N+1); one = [I] + [O]*N; x = [r, I] + [O]*(N-1)
        s.R0 = [I/fac(k)*SL for k in range(N+1)]; s.S = I; s.C = I; s.n = Z; s.i1 = one; s.inv = one; s.psi = one; s.dens = one; s.dl = [O]*N
        s.om = sc(IR2, mul(x, [s.R0[k]/(k+2) for k in range(N+1)], N))
        a2 = [(k+1)*s.R0[k+1]/(k+3) for k in range(N)]
        s.Y = add(sc(4*IR2, mul(x, a2, N-1)), sc(D(4), mul(s.om, s.om, N)), sc(D(1), s.R0))
        s.f0 = [I/2*v/(k+1) for k, v in enumerate(s.Y)]
        s.Lf0 = s.L(s.f0); s.f1 = [I/2*v/(k+2) for k, v in enumerate(s.Lf0)]; s.Lf1 = s.L(s.f1)
        s.V0, s.Phi, s.V1, s.F1 = s.f0, s.Lf0, s.f1, s.Lf1
        s.t1 = [4*v/(k+1) for k, v in enumerate(mul(s.om, s.om, N))]          # Re tr A_1 = 4 int_0^1 e^2 A_a A^a: second order in F
def tailF(t):                                                  # the remainder, as in Lemma 7 of the paper with x_+ = 1/2, p_* = e_* = 1
    g, w = GeoF(t), GeoF(R2*t); xp = I/2*SL
    b1 = 4*w.om[0]; b2 = 4*w.om[1] + 4*w.om[0]**2 + w.R0[0]
    e6 = expo((b1 + b2*t)*t)*(4*PI_UP/3)*4/35/6; vol = PI_UP/3*xp**3
    iout = 4*PI_UP*B5*outer(O); F1, dF = g.F1[0], g.grad(g.F1)[0]
    T = (g.V0[0]*vol*t*t + e6*g.Phi[0]*t**4)/(4*PI_LO); c43 = expo(C1.ln()*4/3 - D(2).ln()*2/3 + D("1e-20"))
    A = 2*xp*F1*(xp*xp/2 + C1*C0*iout/(4*PI_LO) + T); B = 4*dF*t*(xp*xp/4 + c43*D(2)/5*BETA + T/2)
    A0 = 2*xp*F1*(xp*xp/2 + T); B0 = 4*dF*t*(xp*xp/4 + T/2)
    return g, 4*(A+B), F1*(J1M*(xp*xp/2 + T) + C1*C1*D(2)/5*BETA), 4*(A0+B0)
def deltaF(eps, massless=False):
    r = root(eps); h = r/2; n0, n1, n2 = r*r/BEAM, r/(2*PI_LO), I
    G1 = lambda a, b: a*n1 + b*n0
    G2 = lambda a, b, c: a*n2 + 2*b*n1 + c*n0
    pw = lambda j: (h**j if j else I, (j*(h**(j-1) if j > 1 else I)) if j else O, D(2) if j == 2 else O)
    s1 = lambda j: G1(*pw(j)[:2]); s2 = lambda j: G2(*pw(j)); k1, k2 = G1(h, I), G2(h*h/2, h, I)
    N2 = lambda f: (h*f[1]*s2(0) + f[1]*s2(1) + f[2]*s2(2) + r*6*f[3]*k2)*n0
    g, z3, zz, z30 = tailF(r); gv = g.grad(g.V0); bt = [32*gv[k+1] + 8*g.V1[k] for k in range(3)]
    first = D(12)/16*N2(g.t1)
    S1 = (bt[0]*s1(0) + bt[1]*s1(1) + r*2*bt[2]*k1)*n0; S0 = (bt[0] + r*bt[1])*n0*n0
    v1 = g.V1[0]; dv1 = g.grad(g.V1)[0]
    parts = [first, D(3)/2*r*S1, D(12)*r*dv1*n0*n0, O if massless else D(12)/32*2*D("1.6")*16*v1*n0*n0,
             D(3)/2*(z30 if massless else z3 + 4*zz)*r*r/D("2.4494897427")*n0*n0, 6*v1*n0*n0]
    return sum(parts, O), D(3)/2*S0, parts
# the table of Theorem X4: D_F for m > 0, D_F for m = 0, l_F
TABLE = {"0.01": ("0.00005", "0.00005", "0.000012"), "0.02": ("0.00021", "0.00020", "0.00005"), "0.04": ("0.00095", "0.00089", "0.00023"), "0.06": ("0.0024", "0.0023", "0.00056"),
         "0.1": ("0.0079", "0.0073", "0.0018"), "0.2": ("0.044", "0.040", "0.0093"), "0.3": ("0.13", "0.12", "0.026"), "0.5": ("0.56", "0.48", "0.093")}
print("eps | D_F (m > 0)  D_F (m = 0)  l_F | parts for m > 0: tr A_1, logarithm, beta_2, nu_2, remainder, trace anomaly")
rows, fits, small = [], True, True
for e, tab in TABLE.items():
    a, l, q = deltaF(D(e)); b, _, _ = deltaF(D(e), True); rows.append((float(e), a, b, l))
    print("%s | %.6f %.6f %.7f | " % (e, a, b, l) + " ".join("%.1e" % x for x in q), flush=True)
    fits &= all(x <= D(y) for x, y in zip((a, b, l), tab)); small &= all(x <= D(y)*8/10 for x, y in zip((a, b, l), tab))
check("the table of Theorem X4 is an upper bound", fits)
control("the table with numbers 20 per cent smaller", small)
check("D_F and l_F increase", all(x[k] < y[k] for x, y in zip(rows, rows[1:]) for k in (1, 2, 3)))
check("both are smaller than the functions D and l of Theorem 5 at eps = 0.02 and 0.06", rows[1][1] < D("0.027") and rows[1][3] < D("0.0026") and rows[3][1] < D("0.56") and rows[3][3] < D("0.0593"))
check("D_F <= 0.52 eps^2 and l_F <= 0.13 eps^2 for eps = 0.01 and 0.02", all(float(x[1]) <= .52*x[0]**2 and float(x[3]) <= .13*x[0]**2 for x in rows[:2]))
control("D_F is of the first order in eps", rows[0][1] >= rows[1][1]*4/10)
print("RESULT ALL CHECKS PASSED" if not bad else "RESULT CHECKS FAILED")
