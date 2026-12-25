"""Third program for Delta_1, l_1 and z of Appendix B, written from a second derivation of the estimates and without use of vector_constants.py.
Floating point, without control of the rounding, standard library, for eps = 0.01, 0.02 and 0.04."""
import math, sys
N=10; nan=float('nan')
# series in z with a second component (derivative in the base point): class S with lists a, b
class S:
    def __init__(s,a,b=None): s.a=list(a); s.b=list(b) if b is not None else [0.]*len(s.a)
    def __len__(s): return len(s.a)
    def __add__(s,o):
        if not isinstance(o,S): return S([s.a[0]+o]+s.a[1:],s.b)
        n=min(len(s),len(o)); return S([s.a[i]+o.a[i] for i in range(n)],[s.b[i]+o.b[i] for i in range(n)])
    def __mul__(s,o):
        if not isinstance(o,S): return S([x*o for x in s.a],[x*o for x in s.b])
        n=min(len(s),len(o)); return S([sum(s.a[i]*o.a[k-i] for i in range(k+1)) for k in range(n)],[sum(s.a[i]*o.b[k-i]+s.b[i]*o.a[k-i] for i in range(k+1)) for k in range(n)])
    __rmul__=__mul__; __radd__=__add__
    def d(s): return S([(k+1)*s.a[k+1] for k in range(len(s)-1)],[(k+1)*s.b[k+1] for k in range(len(s)-1)])
    def m(s,q): return S([x/(k+q) for k,x in enumerate(s.a)],[x/(k+q) for k,x in enumerate(s.b)])   # int_0^1 l^(q-1) f(l y) dl
    def fixed(s): return S(s.a)
    def base(s): return S(s.b)
    def shift(s): return S(s.a[1:],s.b[1:])
def comp(c,q,terms=30):                 # sum c(j) q^j
    r=S([0.]*len(q))
    for j in range(terms,-1,-1): r=r*q+c(j)
    return r
def inv1m(n):                           # 1/(1-n) = sum over the geometric series in the part without constant term
    g=1/(1-n.a[0]); u=S([0.]+n.a[1:],n.b)*g; r=S([0.]*len(n))
    for _ in range(len(n)+2): r=u*r+1.
    return r*g
f=math.factorial
Sf=lambda q:comp(lambda j:1/f(2*j+1),q); Cf=lambda q:comp(lambda j:1/f(2*j),q); Wf=lambda q:comp(lambda j:1/f(2*j+2),q)
W2=lambda q:comp(lambda j:(1/f(2*j+2) if j else 0.),q); S1=lambda q:comp(lambda j:1/f(2*j+3),q)
def riem(r):                            # majorants of Riem (value, base derivative) by iteration of the integral equations
    R=[S([1.]+[0.]*(N-j)) for j in range(N+1)]; x=S([r,1.]+[0.]*(N-1))
    for _ in range(N+1):
        q=x*x*R[0]; s,w=Sf(q),Wf(q); T=[]
        for j in range(N):
            h=s*R[j+1]+(4+j)*(x*R[0]*w*R[j]); T.append(S([1.]+[h.a[k]/(k+1) for k in range(N-j)]))
        R=T+[R[N]]
    q=x*x*R[0]; z=Cf(q)*R[1]+4*(x*R[0]*R[0]*Sf(q))
    return S(R[0].a,z.a+[nan]), x
class G:
    def __init__(g,t,p=1,zero=3.,depth=3):
        R,x=riem(t); g.R,g.x=R,x; q=x*x*R; s,c=Sf(q),Cf(q); n=s+(-1.); g.s,g.c,g.n=s.a[0],c.a[0],n.a[0]
        i=g.i=inv1m(n); g.gi=i*i; g.psi=g.gi; g.kap=(c*i).fixed(); g.t2w=(n*i); g.w=R*S1(q)*i
        dl=2*(n.d()*i); g.dl=dl.a[0]; o2=x*R*W2(q); om=g.om=p*(x*R.m(2)+o2)
        Y=4*(g.gi*dl).d()+g.gi*dl*dl+4*p*(x*R.d().m(3))+4*p*o2.d()+4*((g.gi+(-1.))*om).d()+4*(g.gi*om*om)+zero*R; g.Y=Y
        g.A=[g.psi]; g.PA=[]; b=S([1.]+[0.]*N)
        for k in range(1,depth+1):
            h=Y if k==1 else g.L(b); g.PA.append(g.psi*h*2.**(k-1)); b=.5*h.m(k); g.A.append(g.psi*b*2.**k)
        g.PA.append(g.psi*g.L(b)*2.**depth); g.rot=(x*R*s).fixed()
    def L(g,b): u=b.d(); return 4*(g.gi*u).d()+8*(g.gi*g.om*u)+g.Y*b
    def D(g,h,c=1.): h=h.fixed(); return g.i.fixed()*(h.d()+c*(g.om.fixed()*h))
    def Db(g,h,c=1.): v=h.fixed(); return h.base()+g.kap*(v.d()+c*(g.om.fixed()*v))+c*(g.rot*v)
def J(n,z): return sum((-1)**k*(z/2)**(2*k+n)/f(k)/f(k+n) for k in range(40))
zz=[.01*i for i in range(1,1000)]; c0=math.sqrt(2/math.pi); c1=max(abs(J(1,z))*z**.5 for z in zz); c2=max(abs(J(2,z))*z**.5 for z in zz); s2=max(J(2,z) for z in zz); k32=max(J(2,z)/z**1.5 for z in zz)
beta=.5*math.gamma(1.5)*math.gamma(.25)/math.gamma(1.75)
b25=.4*beta
def lemma3(t):
    g,g2,b,b2=G(t),G(t,2,10.),G(2**.5*t,1,3.,1),G(2**.5*t,2,10.,1)
    h0=b.s**2-1; cp=((1+h0)/(1-h0))**.5; xp=cp/(1+cp); p=g.psi.a[0]
    def T(a,e,zero):
        g0=(e.gi*e.gi).a[0]; k=e.gi*e.gi*e.gi; a0,a1=k.a[0]-1,k.a[1]; om=e.om
        r1=4*g0*e.gi.a[0]*om.a[0]; r2=g0*(4*e.gi.a[0]*om.a[1]+4*e.gi.a[1]*om.a[0]+2*e.dl*e.gi.a[0]*om.a[0]+4*e.gi.a[0]*om.a[0]**2+zero*e.R.a[0])
        e6=g0*g0/(1-a0)*math.exp(t*max((a1/2+r1+r2*t)/(1-a0),e.dl))*4*math.pi/3*4/35/6
        return (a.A[1].a[0]/2*p*p*math.pi/3*xp**3*t**4+e6*a.PA[1].a[0]/2*t**6)/(4*math.pi*t*t)
    T1,T2=T(g,b,3.),T(g2,b2,10.)
    al=0.
    for _ in range(99): al=.5*g.s*2**.5*xp*t*t*math.exp(al)/(1-g.n)
    es=math.exp(al); th=2*es*es*(g.c+g.s-2)/(1-g.n)
    lo=math.sqrt(2*th); M=20000; I=0.                      # v = sin(a)
    a0=math.asin(lo)
    for i in range(M):
        a=a0+(math.pi/2-a0)*(i+.5)/M; v=math.sin(a); q=math.sqrt(v*v-th); I+=v*v/math.sqrt(math.cos(a))/(2*q)**.25/(1+q)**2.25
    I*=(math.pi/2-a0)/M*math.gamma(2.5)*math.gamma(.75)/math.gamma(3.25); I+=p*p*math.sqrt((2*th/(1-2*th))**1.5*math.pi/36)
    A=g.A[3]; P=g.PA[3]
    a,da,db,dd=A.a[0],g.D(A).a[0],g.Db(A).a[0],g.D(g.Db(A)).a[0]; F,dF,dG,DD=P.a[0],g.D(P).a[0],g.Db(P).a[0],g.D(g.Db(P)).a[0]
    z=a*(3+3+7.5*g.t2w.a[0]+2*s2)/16+3*t*(da+db)/16+12*dd*t*t/64
    S0=(2*xp)**2*F/8; S1_=2*xp*t*(dF+dG)+F*g.i.a[0]; S2=DD*t*t; C=p*xp*xp/2
    zf=12*(C*(S0+S1_/16+S2/64)+p*(c0*c1*I*S0+c1*(c1/4)**(1/3)*b25*S1_/8+c1*k32/8*b25*S2))+24*T2*(S0+S1_/16+S2/64)
    zm=F*(s2/8*(C+T1)+p*c1*c2/8*b25)
    return g,z+t*t*(es*es*zf+es*zm)
def row(eps,sharp=1.):
    r=eps**.5; h=r/2; n0=eps/22.3732854; n1=r/2/math.pi
    # norms of (u^k chi)^(j), relative to ||chi''||
    n=lambda k,j: {0:[n0,n1,1][j],1:[h*n0,n0+h*n1,2*n1+h][j],2:[h*h*n0,2*h*n0+h*h*n1,2*n0+4*h*n1+h*h][j]}[k]
    g,z=lemma3(r); z*=sharp; A0,A1,A2=g.A[:3]; x=g.x
    ps1,ps2=g.D(A0,0.),g.Db(A0,0.); pp=g.D(ps2,0.); full=g.D(g.Db(A0)); d0,d0b=g.D(A0),g.Db(A0); neg=lambda q:-1.*q
    B=12*(full+neg(pp))+3*pp+1.5*A1+3.75*(g.t2w*A1)+1.5*(x*(g.D(A1)+g.Db(A1)))
    Cc=1.5*(g.psi*g.w)+3*(d0+d0b+neg(ps1+ps2)).shift()+1.5*(ps1+ps2).shift()+.75*A1
    B1=12*g.D(g.Db(A1))+1.5*A2+3.75*(g.t2w*A2)+1.5*(x*(g.D(A2)+g.Db(A2)))
    I2=lambda q,c:c*n1*n1+n0*(h*q[1]*n(0,2)+q[1]*n(1,2)+q[2]*n(2,2)+r*6*q[3]*(h*h/2+2*h*n1+n0))
    I1=lambda q,c:n0*((c+h*q[1])*n1+q[1]*n(1,1)+r*2*q[2]*(h*n1+n0))
    I0=lambda q,c:n0*n0*(c+h*q[1]+r*q[1])
    # psi: majorant in both variables, exponent 3/2
    y=S([r,2.]+[0.]*4); T=S([1/f(k) for k in range(6)]); i=inv1m(Sf(y*y*T)+(-1.)); 
    lg=S([0.]+[c/(k+1) for k,c in enumerate(((Sf(y*y*T)).d()*i).a)]); w=S([0.]*6)                  # (1-n)^(-3/2) = exp(-(3/2) log(1-n))
    ex=S([1.]+[0.]*5); tot=S([1.]+[0.]*5)
    for k in range(1,6): ex=ex*(1.5*lg)*(1/k); tot=tot+ex
    P=[c*i.a[0]**1.5 for c in tot.a]; M=lambda j,k:f(j)*f(k)*P[j+k]
    top=lambda j,k:M(j,k) if j+k>2 else M(j,3-j)*h**(3-j-k)/f(3-j-k)
    two=lambda a,b,c:c*n0+2*b*n1+a
    I4=.25*(2*n(2,2)+2*n(1,2)**2)+sum(n(j,2)/f(j)*two(*[top(j,k) for k in range(3)]) for j in range(3))+r*(h*h/2+2*h*n1+n0)*two(*[M(3,k) for k in range(3)])
    A2v=A2.a[0]; parts=dict(psi=2*I4,D0=2*I2(B.a,1.),tD0=4*I2(Cc.a,1.),mD1=.8958*I2(A1.a,3.),D1=2*r*I1(B1.a,5.08),
        mD2=.5*2.5*(2*A2v*n0*n0+A2v*r*n0*n1+g.Db(A2).a[0]*r*n0*n0),loc=10*17.5*n0*n0,D2=16*12/64/6**.5*g.D(g.Db(A2)).a[0]*r*r*n0*n0,Z=2/6**.5*z*r*r*n0*n0)
    return sum(parts.values()),2*I0(B1.a,5.08),z,parts
if __name__=="__main__":
    print("c1 %.5f c2 %.5f supJ2 %.5f J2/z^1.5 %.5f beta %.5f"%(c1,c2,s2,k32,beta))
    g=G(1e-12); print("coincidence |V0| %.4f |V1| %.4f |V2| %.2f |PA3| %.5g"%(g.A[1].a[0]/2,g.A[2].a[0]/4,g.A[3].a[0]/8,g.PA[3].a[0]))
    cl={.01:(.0653,.00093,4.4e4),.02:(.2699,.0079,2.1e5),.04:(1.7985,.0789,1.5e6)}; bad=0      # as printed in the paper
    def check(name,c):
        global bad
        bad+=not c; print(("ok      " if c else "FAILED  ")+name)
    for e in cl:
        d,l,z,p=row(e); print("eps %.2f Delta_1 %.6f l_1 %.7f z %.6g | in the paper %s"%(e,d,l,z,cl[e])); print("   "+" ".join("%s %.4f"%q for q in p.items()))
        a,b,c=cl[e]; check("not larger than in the paper, and at most 1, 1.5 and 15 per cent smaller",.99*a<=d<=a and .985*b<=l<=b and .85*c<=z<=c)
        check("control rejected: Delta_1 one per cent smaller than in the paper",d>.99*a)
    print("RESULT CHECKS FAILED" if bad else "RESULT ALL CHECKS PASSED"); sys.exit(1 if bad else 0)
