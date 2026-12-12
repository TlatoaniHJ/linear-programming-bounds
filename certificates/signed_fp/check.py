"""Exact certificate for the signed list rows of arities six and five.
Some elementary routines are shared with signed_fp4/check.py."""
from fractions import Fraction as Q
from math import comb
from pathlib import Path

def log_bounds(y):
    # For 1 <= y <= 2 use 20 terms of 2 atanh((y-1)/(y+1)).
    assert y >= 1
    def series(x):
        assert 1 <= x <= 2
        t = (x-1)/(x+1)
        lo = sum(2*t**j/j for j in range(1,41,2))
        return lo, lo + 2*t**41/(1-t*t)
    m = 0
    y = Q(y)
    while y > 2:
        y /= 2
        m += 1
    a,b = series(Q(2))
    u,v = series(y)
    return m*a+u, m*b+v

def binom(q,z):
    return [comb(q,j)*z**j*(1-z)**(q-j) for j in range(q+1)]

def int_probs(a,z):
    # Integral from zero to z of each of the a+1 point probabilities.
    p = binom(a+1,z)
    return [sum(p[j+1:])/(a+1) for j in range(a+1)]

def rank_weights(q,roots):
    # Coefficients in the basis z^i (1-z)^(q-2-i), before normalization.
    assert 2*len(roots) <= q-2 and all(0 < r < 1 for r in roots)
    p = [Q(1)]
    for r in 2*roots + [Q(1)]*(q-2-2*len(roots)):
        p = [r*b-(1-r)*a for a,b in zip([0]+p,p+[0])]
    v = [p[i]/comb(q-2,i) for i in range(q-1)]
    w = [sum(v[i:],Q(0)) for i in range(q)]
    assert sum(w) > 0
    w = [a/sum(w) for a in w]
    assert w[-1] == 0 and all(sum(w[:j]) >= 0 for j in range(q+1))
    return w

def envelope(pairs,r):
    # Minimize v + r sum mass (height-v)_+ at a breakpoint.
    assert all(height >= 0 and mass >= 0 for height,mass in pairs)
    rem = Q(1)
    v = Q(0)
    for h,mass in sorted(pairs,reverse=True):
        rem -= r*mass
        if rem <= 0:
            v = h
            break
    return v+r*sum(mass*max(0,h-v) for h,mass in pairs)

def slope(B,d,r):
    return (log_bounds(B)[0]/2-log_bounds(1+(B-1)*d)[1])/log_bounds(r)[1]


def mix(v, a):
    return [(1-a)*x + a*y for x,y in zip(v,v[1:])]

def split(v,a):
    # Bernstein coefficients on [0,a] and [a,1].
    l,r=[],[]
    while v:
        l.append(v[0])
        r.insert(0,v[-1])
        v=mix(v,a)
    return l,r

def diff(v):
    return [y-x for x,y in zip(v,v[1:])]

def nonneg(v,depth=12):
    if min(v)>=0:
        return True
    if min(v[0],v[-1])<0 or not depth:
        return False
    return all(nonneg(a,depth-1) for a in split(v,Q(1,2)))

def evalb(v,z):
    return sum(a*b for a,b in zip(v,binom(len(v)-1,z)))

def down(a):
    return Q((10**19*a)//1,10**19)
def up(a):
    return -down(-a)

def check(lines,q0,r0,rate):
    row=next(lines).split()
    q,N,r=map(int,row[:3])
    assert q==q0 and r==r0 and q>=4 and N>0 and r>1 and r%2
    B,d,rho,eta,U,alpha,t2,t1,chi,*roots=map(Q,row[3:])
    ids=range(N)
    g,M,c,*F=[list(map(Q,next(lines).split())) for _ in range(N+3)]
    assert all(len(v)==N for v in [g,M,c]+F)
    assert 0<d<1<B and 0<rho<1 and U>0 and 0<alpha<Q(1,2)
    assert all(a>0 for a in M+c) and g[0]==1 and min(diff(g))>0
    assert all(0<t<=1 for a in F for t in a) and 1<=t2<=t1<=chi
    assert slope(B,d,r)>rate
    Z=1+(B-1)*d
    beta=B/Z
    x=rho/beta
    T=[Q(1)]*(q-2)+[t2,t1,chi]
    w=rank_weights(q,roots)
    W=[sum(w[:j],Q(0)) for j in range(q+1)]
    assert W[-1]==1
    wmax=max(W)
    S=sum(map(abs,w))
    V=sum(a*a for a in w)
    ratios=[-b/a if a else Q(0) for a,b in zip(w,w[1:])]+[Q(0)]
    assert max(diff(ratios))<=0
    assert all(a or not b for a,b in zip(w,w[1:]))
    zeta=Q(1,10**10)
    v=[(1-zeta)*w[j]+zeta*Q(2*(q-j),q*(q+1)) for j in range(q)]
    assert eta>0 and 0<eta*chi*S<1
    assert eta*chi*(max(map(abs,v))+(q-1)*max(map(abs,v[1:])))<1
    err=Q(1,10**9)
    assert eta*zeta*(S+1)/(1-eta*chi*S)<err
    def cost(t):
        y=eta*t*S
        return up((log_bounds(1/(1-y))[1]-y)/(t*S**2))
    C=[cost(t) for t in T]
    assert min(diff(C))>=0
    success=down(log_bounds(1+eta*chi*wmax)[0]/(chi*wmax))
    # Payoff profile on the protected segment [0,h].
    step=[eta*(2*y-1)-C[0]*(2*y-1)**2 for y in W]
    h=(Z*g[-1]-1)/(B-1)
    assert h<1 and nonneg(split(diff(step),h)[0])
    assert nonneg([-a for a in split(diff(diff(step)),h)[0]])
    pol=[a*(eta-2*C[0]*(a-1+(2*wmax if j>0 and a>0 else 0)))
         for j,a in enumerate(w)]
    assert nonneg(pol)
    # Additional marked loss through the worst mark probability.
    def loss(i):
        p=(B-beta*g[i]/g[-1])/(B-1)
        assert 0<p<1
        res=err
        for k in range(1,q+1):
            coeff=[Q(j>=k)*S**2 for j in range(q)]+[V]
            assert nonneg(split(diff(coeff),p)[0])
            res+=(C[k]-C[k-1])*evalb(coeff,p)
        return res
    def band(i,j):
        H=(Z*g[i]/g[j]-1)/(B-1)
        u=(Z*g[i]/g[j+1]-1)/(B-1) if j+1<N else Q(0)
        b=beta*g[j]/g[i]
        assert 0<=u<H<1 and b>1 and b*(1+(B-1)*H)==B
        return u,H,b,F[i][j]*U/g[i],(1/b-u)/(1-u)
    def marked(i,j,k):
        return M[j]/(T[k]*band(i,j)[2]**(q-k))
    m=[[max(marked(i,j,k) for k in range(q+1)) for j in ids] for i in ids]
    O=[max(a) for a in m]
    D=[max(m[i][j]*F[i][j] for j in ids) for i in ids]
    o,op=max(O),max(D)
    J=up(log_bounds(r)[1])
    s0=Q(1,r-1)
    eps=Q(1,10**12)
    delta=Q(2,1000)
    P=[]
    L=[]
    for i in ids:
        cases=[[] for _ in range(8)]
        for j in ids:
            u,H,b,f,t=band(i,j)
            assert 0<t<1
            for a in (q,q+1):
                for k,(lo,hi) in enumerate(zip(int_probs(a,u),int_probs(a,H))):
                    y=hi-lo
                    z=t**(a-k)
                    if a==q:
                        cases[0].append((z*O[j],y*f))
                        cases[1].append((z*f*O[j],y))
                        cases[6].append((z,y*f))
                        cases[7].append((z*f,y))
                        local=max(marked(i,j,l) for l in range(k+1))
                        cases[4].append((local,y*f))
                        cases[5].append((local*f,y))
                    else:
                        cases[2].append((z*D[j],y*f))
                        cases[3].append((z,y*f))
        E=[envelope(p,r) for p in cases]
        tail=o*x/(1-x)
        R=(x*(E[4]+E[5])+x**2*(E[0]+E[1]+tail*(E[6]+E[7]))
           +x*U*rho/g[i]*(E[2]+E[3]*(tail+rho/(1-rho)*(op+tail))))
        nominal=tail*(1+U/g[i]/(1-rho))
        P.append(up(M[i]*(J+r*eta*eps)+R*(r*s0+J)+delta))
        assert c[i]/2-P[i]>2*(M[i]+nominal)*s0+delta
        assert c[i]/(2*10**9)<delta/4
        L.append(M[i]*(evalb(step,band(i,0)[1])-loss(i)))
    for i in ids:
        cells=[]
        for j in ids:
            u,H,b,f,t=band(i,j)
            m=f*(H-u)
            lam=x/b**q
            a=M[i]*(evalb(step,H)-evalb(step,u))
            y=lam*((1-alpha)*c[j]-P[j])
            l=lam*(1-2*alpha)*c[j]
            assert a>0 and y>0 and l>0
            cells.append((u,m,a,y,l))
        shortfall=max(l-y for u,m,a,y,l in cells)
        if shortfall>0:
            bad=max(y for u,m,a,y,l in cells if l>y)
            assert sum(m for u,m,a,y,l in cells if y>bad and
                      M[i]*(success*evalb(W,u)-err)>=shortfall)>1
        for theta in [Q(0)]+[cell[3] for cell in cells]:
            total=L[i]+theta
            for u,m,a,y,l in cells:
                total-=max(0,a-min(m,a/l)*max(0,y-theta))
            gap=r*total-c[i]
            assert gap>0,(q,i,theta,float(gap))
            yield gap

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    lines=iter(Path(__file__).with_name("data").read_text().splitlines())
    for q,r,rate in [(6,58619,".046915"),(5,20355,".041910")]:
        gaps=list(check(lines,q,r,Q(rate)))
        print("arity",q,"tests",len(gaps),"minimum slack times 10^6 >=",int(10**6*min(gaps)))
    assert next(lines,None) is None

    # Rates of the other rows of the fixed-point schedule.
    for r,B,d,rate in [
        (9943, "4.049762211604392", "0.12350869720536649", ".0412466"),
        (7227, "4.416014077104671", "0.15023654182618795", ".036957"),
        (16229,"4.5717567", "0.1587956", ".032045"),
        (6519, "4.239755785470573", "0.18246834973476492", ".029353"),
        (6955, "3.2436361118315316", "0.23075170631784034", ".019343"),
        (18023,"2.20620420672", "0.3107633035525473", ".007887")]:
        assert slope(Q(B),Q(d),r)>Q(rate)
    a,b=Q(".046915"),Q(".0412466")
    Z=Q(".036957")+Q(".029353")+Q(".019343")
    e5,e4,e2=Q(".041910")-Q(".036957"),Q(".032045")-Q(".029353"),Q(".007887")
    assert a>b>0 and e5>0 and e4>0 and (1-Z-e5-e4-e2)/b>7
    assert 60*Q(".019343")>1 and 1/a<Q("21.316") and (1-Z)/b<Q("22.168")
    def line(p,c,P,C,large=False):
        x,y=Q(P)-p,Q(C)-c
        assert x+y>0 and (y>0 if large else x>0)
        print("verified upper line",P,C)
    for j,k,P,C in [(1,1,"26.159","2.935"),(0,1,"26.264","2.301"),
                    (0,0,"26.322","2.014")]:
        line(7+(1-Z-j*e5-k*e4-e2)/a,8-(7*b-6*j*e5-5*k*e4-e2)/a,P,C)
    line(7+(1-Z-2*b)/a,8-5*b/a,"24.731","3.605",True)
    line(5+(1-Z)/b,Q(3),"27.168","3.001",True)
    assert Q("26.322")+Q("2.014")==Q("24.731")+Q("3.605")==Q("28.336")

