"""Test of the inequality of Theorem P2 itself, and not of a formula. R x S^3, radius 1, static observer, massive vector field, window of length r.
States: product of squeezed states, all modes k with one squeezing parameter each, chosen to make int chi^2 S_uu as negative as possible.
For one real mode with S_uu two-point density a cos-type: quadratic form of a mode q: S = alpha qdot^2 + beta q^2 (sum over degenerate modes, average over directions),
all three polarisations have the mean density A = (w^2 - m^2/2)/2w; the oscillating part (coefficient of a a e^{-2iwt}) is B = (k^2 - w^2)/4w for the
transverse and B = -A for the longitudinal modes. Window average of e^{-2iwt} is the transform of chi^2 at 2w. Finitely many modes are squeezed, so the states are Hadamard."""
import math, sys
def chi2hat(x,r):                      # int chi^2(t) cos(x t) dt, chi^2 = 630 (1/4-v^2)^4 / r, v = t/r, by the series/quadrature
    n=400; s=0.
    for i in range(n):
        v=-.5+(i+.5)/n; s+=630*(.25-v*v)**4*math.cos(x*r*v)
    return s/n
def average(m,r,nmax):
    """minimum over squeezings of the renormalised average: vacuum value + sum over modes of (deg/2pi^2) min_xi [ 2 sinh^2 A - 2 sinh cosh |B| ]
    with A = mean density per quantum, B = window average of the oscillating density. Minimum of A(cosh2x-1) - |B| sinh2x is sqrt(A^2-B^2) - A."""
    vac=-1/(32*math.pi**2)*sum(m**(-2.*(n-2))/(n*(n-2)) for n in range(3,60)); tot=0.
    for k in range(2,nmax):
        w=math.sqrt(k*k+m*m); A=(w*w+k*k)/2/(2*w); B=(-w*w+k*k)/2/(2*w)*1.0       # E^2/2: +-w^2, B^2/2: k^2 (curl eigenvalue k)
        c=chi2hat(2*w,r); b=B*c; tot+=2*(k*k-1)*(math.sqrt(A*A-b*b)-A)
        p2=k*k-1.; w=math.sqrt(p2+m*m); A=(m*m/2+p2)/(2*w); B=-A      # A_i = a d_i Y, A_0 = -i a p^2 Y/w (divergence zero), E_i = -i a (m^2/w) d_i Y: E and A_0 have the same phase, so B = -A, as for (u phi)^2
        b=B*chi2hat(2*w,r); tot+=k*k*(math.sqrt(A*A-b*b)-A)
    return vac+tot/(2*math.pi**2), vac
print("lowest average found, and the bound of Theorem P2, in the unit ||chi''||^2/16 pi^2")
bad=0; low=[]
for r,D,l in ((.1,.096,.0015),(.2,2.09,.091)):
    un=504/r**4/(16*math.pi**2)
    for mr in (.3,1.,3.):
        v,vac=average(mr/r,r,int(40/r)); L=math.log(2/mr) if mr<1 else 0.; B=-(3+D+l*L)
        bad+=not v/un>=B; low.append(v/un); print(("ok      " if v/un>=B else "FAILED  ")+"r %.1f m r %.1f | average %.5f  vacuum %.2e  bound %.4f"%(r,mr,v/un,vac/un,B))
for name,c in (("the lowest averages are between -0.21 and -0.09, so the states are not close to the vacuum",all(-.21<x<-.09 for x in low)),
               ("control rejected: the constant 0.09 in the place of 3 + delta_P",not any(x>=-.09 for x in low))):
    bad+=not c; print(("ok      " if c else "FAILED  ")+name)
print("RESULT CHECKS FAILED" if bad else "RESULT ALL CHECKS PASSED"); sys.exit(1 if bad else 0)
