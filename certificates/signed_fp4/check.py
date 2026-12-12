"""Exact checks for the signed rank rows with two labelled copies.
Run python3 check.py with assertions on."""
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

def check(lines,arity,branching,rate):
    row = next(lines).split()
    q,N,r = map(int,row[:3])
    assert q == arity and N > 0 and r == branching and r > 1 and r%2 == 1
    B,d,rho,eta,U,chi,*roots = map(Q,row[3:])
    arr = [list(map(Q,next(lines).split())) for _ in range(N+3)]
    assert all(len(a)==N for a in arr)
    g,M,c,*F = arr
    assert B > 1 and 0 < d < 1 and 0 < rho < 1 and U > 0 and chi > 1
    assert all(x > 0 for x in M) and all(0 < t <= 1 for a in F for t in a)
    assert g[0]==1 and all(a < b for a,b in zip(g,g[1:]))
    assert slope(B,d,r) > rate
    Z = 1+(B-1)*d
    beta = B/Z
    x = rho/beta
    orig = rank_weights(q,roots)
    zeta = Q(1,10**10)
    w = [(1-zeta)*orig[j-1]+zeta*Q(2*(q+1-j),q*(q+1)) for j in range(1,q+1)]
    assert sum(w)==1
    if q==6:
        assert w[0] > Q(7,5)
    V = (1-zeta)*moment(orig)+zeta
    S = sum(map(abs,w))
    wide = max(map(abs,w))+(q-1)*max(map(abs,w[1:]))
    assert 0 < eta*chi*S <= eta*chi*wide < 1
    def hit(z):
        return sum(p*sum(w[:j]) for j,p in enumerate(binom(q,z)))
    def loss(t):
        return eta**2*V*t/(2*(1-eta*t*S))
    def band(i,j):
        W = (Z*g[i]/g[j]-1)/(B-1)
        u = (Z*g[i]/g[j+1]-1)/(B-1) if j+1<N else Q(0)
        b = beta*g[j]/g[i]
        assert 0 <= u < W < 1 and b > 1 and b*(1+(B-1)*W) == B
        return u,W,b,F[i][j]*U/g[i],(1/b-u)/(1-u)
    ids = range(N)
    o = max(M[j]*band(i,j)[4] for i in ids for j in ids)+max(M)/chi
    J = log_bounds(r)[1]
    floor = Q(1,r-1)
    kappa = Q(1,1000)
    eps = Q(1,10**12)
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
            score = r*(M[i]*(eta*(2*hit(z)-1)-penalty)+credit)/2
            slacks.append(score-c[i]-cost)
            assert slacks[-1] > 0, (q,i,z)
    # The integer is a lower bound in units of 10^(-6).
    print("arity",q,"tests",len(slacks),"minimum slack times 10^6 >=",int(10**6*min(slacks)))

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    lines = iter(Path(__file__).with_name("bands").read_text().splitlines())
    signed = {6:Q(".0441118"), 5:Q(".039927"), 4:Q(".032045")}
    for q,r in [(6,147157),(5,38765),(4,16229)]:
        check(lines,q,r,signed[q])
    assert next(lines,None) is None
    # Winner rates of an alternative schedule (not used by the paper).
    winners = [
        (6,11437,"3.955985279598874","0.12403567146630837",".0401572"),
        (5,7227,"4.416014077104671","0.15023654182618795",".036957"),
        (4,6519,"4.239755785470573","0.18246834973476492",".029353"),
        (3,6955,"3.2436361118315316","0.23075170631784034",".019343"),
        (2,18023,"2.20620420672","0.3107633035525473",".007887"),
    ]
    win = {}
    for q,r,B,d,rate in winners:
        win[q] = Q(rate)
        assert slope(Q(B),Q(d),r)>win[q]
    a,b = signed[6],win[6]
    H = win[5]+win[4]+win[3]
    diff5,diff4 = signed[5]-win[5],signed[4]-win[4]
    assert (diff5,diff4)==(Q(".002970"),Q(".002692"))
    assert a>b>0 and (1-H-diff5-diff4-win[2])/b>8
    assert 60*win[3]>1 and 1/a<Q("22.670")
    def line(p,c,P,C,large=False):
        dp,dc = Q(P)-p,Q(C)-c
        assert dp+dc>0 and (dc>0 if large else dp>0), (p,c,P,C)
        print("Power bound",P,C,"verified")
    for j,k,P,C in [(1,1,"27.421","2.516"), (0,1,"27.489","2.112"),
                    (0,0,"27.550","1.806")]:
        p = 7+(1-H-diff5*j-diff4*k-win[2])/a
        c = 8-(7*b-6*diff5*j-5*diff4*k-win[2])/a
        line(p,c,P,C)
    line(7+(1-H-2*b)/a,8-5*b/a,"25.907","3.449",True)
    line(5+(1-H)/b,Q(3),"27.770","3.001",True)
    assert (1-H)/b<Q("22.770")
    assert Q("27.55")+Q("1.806")==Q("25.907")+Q("3.449")==Q("29.356")
