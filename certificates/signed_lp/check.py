"""Exact certificate for the signed six-slot row of the LP schedule.
The band and moment calculations follow signed_fp4/check.py. No external modules.
"""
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

def moment(w):
    q = len(w)
    t = []
    for a,b in zip(w,w[1:]):
        if not a:
            assert not b
        t.append(-b/a if a else Q(0))
    t.append(Q(0))
    return sum(a*a for a in w) + sum(
        max(0,t[j]-t[j-1])*max(map(abs,w[:j]))**2*j*(j+1)
        for j in range(1,q))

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

def halves(a):
    # Subdivide a Bernstein polynomial into its left and right halves.
    left, right = [], []
    while a:
        left.append(a[0])
        right.append(a[-1])
        a = [(x+y)/2 for x,y in zip(a,a[1:])]
    return left, right[::-1]

def partition(a, depth):
    if depth == 0:
        yield a
    else:
        for part in halves(a):
            yield from partition(part, depth-1)

def rank_check(w):
    q = 6
    assert len(w) == q and sum(w) == 1 and all(w)
    assert min(sum(w[:j]) for j in range(1,q+1)) >= fee
    # P in degrees 5 and 8, then P minus the auxiliary density.
    a = [q*x for x in w]
    first = next(partition(a,2))
    assert min(first)>0 and all(x >= y for x,y in zip(first,first[1:]))
    b = [sum(a[j]*comb(5,j)*comb(3,i-j) for j in range(max(i-3,0),min(i,5)+1))
         /comb(8,i) for i in range(9)]
    b[0] -= 9*aux
    gap = neg = Q(0)
    depth = 11
    size = 2**depth
    for j,(pa,pb) in enumerate(zip(partition(a,depth),partition(b,depth)),1):
        gap += max(map(abs,pb))/size
        neg += max(Q(0),-min(pa))*2/size
        x = Q(j,size)
        assert gap <= fee*(1-(1-x)**q), (j,gap)
    assert j == size and neg <= extra and isinstance(neg,Q)
    print('Upper bounds in millionths, integrated difference and negative excess',
          -((-10**6*gap)//1),-((-10**6*neg)//1))

fee, extra, aux = Q('.049'), Q('.0018'), Q('1.04')
def verify():
    lines = iter(Path(__file__).with_name("bands").read_text().splitlines())
    q,N,r,B,d,rho,eta,U,chi = map(Q,next(lines).split())
    assert (q,N,r)==(6,6,155001)
    q,N,r = int(q),int(N),int(r)
    w,g,M,c,*F = [list(map(Q,line.split())) for line in lines]
    assert len(F)==N and all(len(a)==N for a in [w,g,M,c]+F)
    rank_check(w)
    assert B > 1 and 0 < d < 1 and 0 < rho < 1 and U > 0 and chi > 1
    assert all(x > 0 for x in M) and all(0 < t <= 1 for a in F for t in a)
    assert g[0]==1 and all(a < b for a,b in zip(g,g[1:]))
    assert slope(B,d,r) > Q('.04407')
    Z = 1+(B-1)*d
    beta = B/Z
    x = rho/beta
    assert log_bounds(beta**7/rho)[0]/log_bounds(r)[1] > Q('.836')
    # Round sqrt(moment) up to the next thousandth of a thousandth.
    from math import isqrt
    m = moment(w)
    s = Q(isqrt(10**12*m.numerator//m.denominator)+1,10**6)
    assert s*s>=m
    V = (s+fee)**2
    S = sum(map(abs,w))+fee
    assert 0 < eta*chi*S < 1 and chi < 9 and S < 4 and 0 < eta < 1
    # The two ambiguity charges use the same six-draw event.
    assert 2*S + 90*aux < 100
    assert Q('5e-9') - 100*chi*21*Q('1e-17') > Q('1e-9')
    assert 3*chi*aux*Q('1e-12') < Q('1e-9')/4
    assert Q(1,2*10**9) + Q(36**2,2*10**12) + Q(1,50*10**12) < Q('5e-9')
    def hit(z):
        return sum(p*sum(w[:j]) for j,p in enumerate(binom(q,z)))
    def loss(t):
        return eta**2*V*t/(2*(1-eta*t*S))
    def band(i,j):
        W = (Z*g[i]/g[j]-1)/(B-1)
        u = (Z*g[i]/g[j+1]-1)/(B-1) if j+1<N else Q(0)
        b = beta*g[j]/g[i]
        assert 0 <= u < W <= Q(1,4) and b > 1 and b*(1+(B-1)*W) == B
        return u,W,b,F[i][j]*U/g[i],(1/b-u)/(1-u)
    ids = range(N)
    o = max(M[j]*band(i,j)[4] for i in ids for j in ids)+max(M)/chi
    J = log_bounds(r)[1]
    floor = Q(1,r-1)
    kappa = Q(1,1000)
    eps = Q(1,10**8)
    slacks = []
    for i in ids:
        cases = [[] for _ in range(8)]
        edges = []
        for j in ids:
            u,W,b,f,t = band(i,j)
            assert 0 < t < 1
            edges.append((u,W,f,(c[j]-kappa)*x/b**q))
            for a in (q,q+1):
                for k,(l,h) in enumerate(zip(int_probs(a,u),int_probs(a,W))):
                    m = h-l
                    z = t**(a-k)
                    if a==q:
                        cases[0].append((z,m*f))
                        cases[1].append((z*f,m))
                        code = 4 if k<q else 6
                        local = z*M[j] if k<q else M[j]/chi
                        cases[code].append((local,m*f))
                        cases[code+1].append((local*f,m))
                    else:
                        cases[2].append((z*max(F[j]),m*f))
                        cases[3].append((z,m*f))
        E = [envelope(p,r) for p in cases]
        R = (x*sum(E[4:]) + o*x*x/(1-x)*(E[0]+E[1]) +
             o*x*U/g[i]*rho/(1-x)*(E[2]+rho/(1-rho)*E[3]))
        nominal = o*x/(1-x)*(1+U/g[i]/(1-rho))
        assert c[i] > 2*(M[i]+nominal)*floor+kappa
        cost = M[i]*(J+r*eta*eps)+R*(r*floor+J)
        p = (B-beta*g[i]/g[-1])/(B-1)
        assert 0 < p < 1
        penalty = loss(1)+p**q*(loss(chi)-loss(1))
        for z in [Q(0)]+[edge[1] for edge in edges]:
            budget = Q(1)
            credit = Q(0)
            for u,W,f,value in sorted(edges,key=lambda e:-e[3]):
                take = min(budget, f*max(0,W-max(z,u)))
                budget -= take
                credit += take*value
            score = r*(M[i]*(eta*(2*hit(z)-1-extra-fee)-penalty)+credit)/2
            slacks.append(score-c[i]-cost)
            assert slacks[-1] > 0, (q,i,z)
    # The integer is a lower bound in units of 10^(-6).
    print("arity",q,"tests",len(slacks),"minimum slack times 10^6 >=",int(10**6*min(slacks)))

def ledger():
    widths = list(map(Q,['19.146','2.918','.577','.504']))
    rates = list(map(Q,['.04407','.0411746','.036957','.029353']))
    costs = list(map(Q,['10','7.082','6.505','6.001']))
    raw = sum(t*u for t,u in zip(widths,rates))
    print('Lower expansion sum', raw)
    assert raw > 1
    h = Q('.836')
    gamma = Q('.0004')
    e = X = 0
    for q,t,C in zip([6,6,5,4],widths,costs):
        X += t
        if q < 6:
            e += t*(h-Q('.785'))
        mu = (q+5+e)/h-4
        assert 4 < mu < Q('9.16')
        assert X+C+4 <= Q('33.146')
        if X == widths[0]:
            assert 1+(4+mu)/2 < C
        else:
            assert max(6+gamma,q+1,2+(mu+gamma)/2,
                       Q(1,2)+gamma+(4+mu+gamma)/2) <= C
    print('Total exponent before logs at most 33.146')

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    verify()
    ledger()
