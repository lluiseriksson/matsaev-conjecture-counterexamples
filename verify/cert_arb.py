"""Rigorous (Arb ball arithmetic + exact rationals) certificates for Matsaev counterexamples."""
import bisect, json
from fractions import Fraction as F
import flint
from flint import arb, fmpq
flint.ctx.prec = 96
def A(q):  # exact rational -> arb
    q=F(q); return arb(fmpq(q.numerator,q.denominator))
def apow(x,p):  # x>=0 rational or arb, p arb/rational > 0
    x=A(x) if not isinstance(x,arb) else x
    if x==0: return arb(0)
    return x**p
class Potential:
    def __init__(s,phi_rats):
        s.m=len(phi_rats)-1; s.nodes=[F(-1)+F(2*k,s.m) for k in range(s.m+1)]
        s.phi=list(phi_rats); s.phi[s.m]=s.phi[0]
    def at(s,t):
        i=min(max(bisect.bisect_right(s.nodes,t)-1,0),s.m-1)
        w=(t-s.nodes[i])/(s.nodes[i+1]-s.nodes[i]); return s.phi[i]*(1-w)+s.phi[i+1]*w
    def rng(s,lo,hi):
        v=[s.at(lo),s.at(hi)]; i=bisect.bisect_right(s.nodes,lo); j=bisect.bisect_left(s.nodes,hi); v+=s.phi[i:j]
        return min(v),max(v)
def Phi_range(P,p,xl,xh,yl,yh):
    ax=(min(abs(xl),abs(xh)) if xl*xh>=0 else F(0), max(abs(xl),abs(xh)))
    ay=(min(abs(yl),abs(yh)) if yl*yh>=0 else F(0), max(abs(yl),abs(yh)))
    nl=apow(ax[0]+ay[0],p); nh=apow(ax[1]+ay[1],p)
    if ax[0]==0 and ay[0]==0: slo,shi=F(-1),F(1)
    else:
        sx=-1 if xh<=0 else 1
        S=[sx*Y/(abs(X)+abs(Y)) for X in (xl,xh) for Y in (yl,yh)]; slo,shi=min(S),max(S)
    mn,mx=P.rng(slo,shi)
    if ax[0]==0: mn=min(mn,P.phi[P.m]); mx=max(mx,P.phi[P.m])
    lo=nl*A(mn) if mn>=0 else nh*A(mn); hi=nh*A(mx) if mx>=0 else nl*A(mx)
    return lo,hi
def m_certificate(a,p,K,phi_rats,maxdepth=60):
    """Verify |a.v|^p - K|x|^p - Phi(x,y) + Phi(y,z) <= 0 for all v in R^3 (cube faces, mod sign).
    a: rationals, p: rational > 1, K: rational. Returns number of boxes. Raises on failure."""
    P=Potential(phi_rats); pa=A(p); Ka=A(K); a=[F(t) for t in a]
    def UB(b):
        xl,xh,yl,yh,zl,zh=b
        L=[a[0]*X+a[1]*Y+a[2]*Z for X in (xl,xh) for Y in (yl,yh) for Z in (zl,zh)]
        Am=apow(max(abs(min(L)),abs(max(L))),pa)
        xa=F(0) if xl<=0<=xh else min(abs(xl),abs(xh))
        Clo,_=Phi_range(P,pa,xl,xh,yl,yh); _,Dhi=Phi_range(P,pa,yl,yh,zl,zh)
        return Am-Ka*apow(xa,pa)-Clo+Dhi
    stack=[]
    for f in range(3):
        for u in [(-1,0),(0,1)]:
            for w in [(-1,0),(0,1)]:
                b=[None]*3; o=[i for i in range(3) if i!=f]; b[f]=(1,1); b[o[0]]=u; b[o[1]]=w
                stack.append((tuple(F(c) for pr in b for c in pr),0))
    n=0
    while stack:
        b,d=stack.pop(); u=UB(b)
        if u<=0: n+=1; continue   # arb comparison: True only if certainly <= 0
        if d>maxdepth: raise RuntimeError('m_certificate failed near %s'%(b,))
        w=[b[1]-b[0],b[3]-b[2],b[5]-b[4]]; j=w.index(max(w)); mid=(b[2*j]+b[2*j+1])/2
        lo=list(b); hi=list(b); lo[2*j+1]=mid; hi[2*j]=mid
        stack.append((tuple(lo),d+1)); stack.append((tuple(hi),d+1))
    return n
def apow_box(xl,xh,pl,ph):
    """enclosure of |x|^p for x in [xl,xh] (same sign or containing 0), p in [pl,ph]; returns (lo,hi) arbs"""
    lo=F(0) if min(xl,xh)<=0<=max(xl,xh) else min(abs(xl),abs(xh)); hi=max(abs(xl),abs(xh))
    cands_lo=[apow(lo,A(pl)),apow(lo,A(ph))]; cands_hi=[apow(hi,A(pl)),apow(hi,A(ph))]
    # t^p monotone in p for fixed t; so extremes over p at endpoints; over t at endpoints
    L=min(c.lower() for c in cands_lo) if lo!=0 else arb(0)
    H=max(c.upper() for c in cands_hi)
    return arb(L),arb(H)
def tnorm_certificate(T,pl,ph,maxdepth=40):
    """Verify ||T||_{l^p_2 -> l^p_2} <= 1 for all p in [pl,ph] (real 2x2 rational T).
    Directions (1,s),(s,1), s in [-1,1]: |t11+t12 s|^p+|t21+t22 s|^p <= 1+|s|^p."""
    (t11,t12),(t21,t22)=[[F(x) for x in r] for r in T]
    n=0
    for (p0,p1,q0,q1,swap) in [(t11,t12,t21,t22,0),(t12,t11,t22,t21,1)]:
        brk={F(-1),F(0),F(1)}
        for (u,v) in [(p0,p1),(q0,q1)]:
            if v!=0 and -1< -u/v <1: brk.add(-u/v)
        pts=sorted(brk); stack=[((l,r,F(pl),F(ph)),0) for l,r in zip(pts,pts[1:])]
        while stack:
            (l,r,a_,b_),d=stack.pop()
            _,h1=apow_box(p0+p1*l,p0+p1*r,a_,b_)
            _,h2=apow_box(q0+q1*l,q0+q1*r,a_,b_)
            l3,_=apow_box(l,r,a_,b_)
            ub=h1+h2-1-l3
            if ub<0: n+=1; continue
            if d>maxdepth: raise RuntimeError('tnorm failed %s'%((l,r,a_,b_),))
            # split s and p alternately (prefer s)
            if (r-l) >= (b_-a_)/4:
                m=(l+r)/2; stack+= [((l,m,a_,b_),d+1),((m,r,a_,b_),d+1)]
            else:
                m=(a_+b_)/2; stack+= [((l,r,a_,m),d+1),((l,r,m,b_),d+1)]
    return n
def lower_certificate(T,a,v,pl,ph,B,maxdepth=40):
    """Verify for all p in [pl,ph]: ||P(T)v||_p^p > B^p ||v||_p^p, i.e. ||P(T)||_p > B. B rational."""
    T=[[F(x) for x in r] for r in T]; a=[F(x) for x in a]; v=[F(x) for x in v]
    T2=[[sum(T[i][k]*T[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
    PT=[[a[0]*(i==j)+a[1]*T[i][j]+a[2]*T2[i][j] for j in range(2)] for i in range(2)]
    w=[PT[0][0]*v[0]+PT[0][1]*v[1],PT[1][0]*v[0]+PT[1][1]*v[1]]
    stack=[((F(pl),F(ph)),0)]; n=0
    while stack:
        (a_,b_),d=stack.pop()
        lw=sum(apow_box(t,t,a_,b_)[0] for t in w)
        # B^p ||v||^p upper: enclose (B|v_i|)^p
        hv=sum(apow_box(B*abs(t),B*abs(t),a_,b_)[1] for t in v)
        if lw-hv>0: n+=1; continue
        if d>maxdepth: raise RuntimeError('lower failed %s'%((a_,b_),))
        m=(a_+b_)/2; stack+=[((a_,m),d+1),((m,b_),d+1)]
    return n
