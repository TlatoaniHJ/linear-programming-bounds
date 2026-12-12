"""Integer interval verification of the rank, transfer and cost inequalities.

The count and floor formulas follow the checker of the median rows.
Run with assertions enabled. Arguments, if supplied, select individual states.
"""
from pathlib import Path
from fractions import Fraction as Q
from math import comb
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from intervals import I, imin, imax, S

if not __debug__:
    raise SystemExit('The certificate requires assertions. Run Python without -O or -OO.')
ROOT = Path(__file__).resolve().parent

def binom(a,w):
    return [comb(a,z)*w**z*(1-w)**(a-z) for z in range(a+1)]

def table(a,w):
    p = binom(a,w)
    t = [sum(p[z:]) for z in range(a+1)]
    v = binom(a+1,w)
    j = [sum((u-z)*v[u] for u in range(z+1,a+2))/(a+1)
         for z in range(a+1)] + [I(0)]
    return p,t,j

def local_law(q,u,w,b,p):
    power = b**q
    cap = imax(*[(q*b*w-z)/sum((k-z)*p[k] for k in range(z+1,q+1))
                 for z in range(q)])
    if cap.hi >= power.lo:
        h = (1-b*u)/(1-u)
        return power, [b**z*h**(q-z) for z in range(q+1)]
    v = [None]*(q+1)
    rem = I(1)
    for z in reversed(range(q+1)):
        v[z] = imin(cap, imax(0,rem)/p[z])
        rem -= p[z]*v[z]
    f = (w-u)/(1-u)
    return cap, [sum(zp*v[z+k] for k,zp in enumerate(binom(q-z,f)))
                 for z in range(q+1)]

def envelope(entries,tables,birth,r):
    # Integrate upper bounds over density levels, largest level first.
    last = [-1]*len(tables[0][0])
    zsum = 0
    csum = 0
    value = 0
    prev = S
    for d,t,z,mass in sorted(entries,reverse=True):
        assert 0 <= d <= prev
        value += (prev-d)*min(S,r*zsum,r*csum)
        prev = d
        csum += mass
        if t > last[z]:
            h = 2 if birth else 1
            inc = tables[t][h][z]
            if last[z] >= 0:
                inc -= tables[last[z]][h][z]
            zsum += inc.hi
            last[z] = t
    value += prev*min(S,r*zsum,r*csum)
    return I(value//S, -(-value//S))

def verify_dual(i,grid,credits):
    # dx, log terms, credits rounded towards a lower bound
    dx = (C[i]*h[i]/m).lo
    assert dx > 0
    dif = [M[i]*((1-u)**q-(1-w)**q) for u,w in zip(grid,grid[1:])]
    tail = M[i]*(1-h[i])**q
    logs = [(1+eta*(1-2*w)).log() for w in W]
    assert len(credits)==len(dif)==m
    events = []
    # In units S^2 for values and V=dx*(S*y) for the scalar argument.
    base = (tail*logs[-1]).lo*S
    for d0,row in zip(dif,credits):
        a = [(d0*v).lo*S for v in logs]
        c = [dx*v for v in row]
        assert len(a)==len(c)==g+1 and c[0]==0
        assert all(x>=y for x,y in zip(a,a[1:]))
        assert all(x<=y for x,y in zip(c,c[1:]))
        right = a[g]+c[g]
        for j in range(g-1,-1,-1):
            # On [c[j],c[j+1]] the minimum is min(a[j],right-V).
            lo = max(c[j],right-a[j])
            if lo < c[j+1]:
                events.append((lo,-dx))
                events.append((c[j+1],dx))
            right = min(right,a[j]+c[j])
        base += right
    value = base*dx
    minimum = value
    slope = S
    last = 0
    for position,delta in sorted(events):
        value += (position-last)*slope
        minimum = min(value,minimum)
        last = position
        slope += delta
    assert slope == S
    gap = minimum-raw[i].hi*S*dx
    assert gap>0, (i,gap)
    return gap//dx

def state(i):
    grid = [h[i]*t/m for t in range(m+1)]
    tests = [[table(a,w) for w in grid] for a in [q,q+1]]
    entries = [[] for _ in range(5)]
    credits = []
    for t,j in enumerate(policy[i],1):
        assert 0 <= j <= K and Br*gp[j] > zg[i]
        assert 1+(zg[i]-1)*t/m <= zg[i]/gp[j]
        b = beta*G**(j-i)
        u,w = grid[t-1:t+1]
        cap,dens = local_law(q,u,w,b,tests[0][t][0])
        lam = imin(x/b**q,o*x/(M[j]*cap))
        credits.append([0] + [max(0,(lam*(r*tw*raw[j]-fee[j]-kappa)).lo)
                              for tw in tau])
        for mode in range(5):
            extra = int(mode == 2)
            a = q+extra
            birth = mode in (1,4)
            old = tests[extra][t-1][2]
            new = tests[extra][t][2]
            for z in range(a+1):
                mass = (new[z]-old[z])-(new[z+1]-old[z+1])
                if not birth: mass *= C[i]
                if mode <= 2:
                    den = lam*b**q/x*((1/b-u)/(1-u))**(a-z)
                else:
                    den = lam*M[j]*dens[z]/(o*x)
                entries[mode].append((min(S,den.hi),t,z,mass.hi))
    E = [envelope(entries[v],tests[int(v==2)],v in (1,4),r) for v in range(5)]
    first = o*x*(E[3]+C[i]*E[4])
    deep = E[0]+C[i]*E[1]
    future = C[i]*E[2]
    rem = first + o*x*x/(1-x)*deep + o*x/(1-x)*future*rho/(1-rho)
    cost = r*M[i]*(1+eta/I(10**12)).log()-M[i]*s0.log()
    floor = -(1-s0).log()
    for ell in range(1,7):
        amount = first if ell == 1 else o*x**ell*(deep+future*sum(beta**k for k in range(1,ell)))
        ret = (sm+[sinf]*3)[ell-1]
        cost += amount*(r*floor-ret.log())
        rem -= amount
        floor = -(1-ret+ret*(-r*floor).exp()).log()
    cost += rem*(-r*(1-sinf).log()-sinf.log())
    assert cost.hi < fee[i].lo, (i,cost.hi,fee[i].lo)
    nominal = o*x/(1-x)*(1+C[i]/(1-rho))
    maxfloor = imax(*[-(1-v).log() for v in [s0,sinf]+sm])
    minimum = r*tau[0]*raw[i]-fee[i]
    assert minimum.lo > kappa.hi
    if i==0:
        median = r*tau[g//2]*raw[i]-fee[i]
        assert median.lo > (2*(M[i]+nominal)*maxfloor+kappa).hi
    gap = verify_dual(i,grid,credits)
    print("State",i,"minimum score margin in units 10^-12",gap*10**12//S**2,flush=True)

def read():
    global q,K,r,m,g,B,d,rho,eta,o,G,F,s0,sinf,sm,M,raw,fee,W,tau
    global h,C,gp,zg,Br,beta,x,policy,kappa
    head,*lines = (ROOT/'head').read_text().splitlines()
    v = head.split()
    q,K,r,m,g = map(int,v[:5])
    assert r > 1 and r%2 and g > 0 and g%2 and m > 0
    B,d,rho,eta,o,G,F,s0,sinf,*sm = map(I,v[5:])
    assert len(sm)==3
    M,raw,fee,wa,ta = [list(map(I,line.split())) for line in lines]
    assert len(wa)==len(ta)==g//2
    W = [I(0)]+wa+[1-w for w in reversed(wa)]+[I(1)]
    tau = ta+[I('.5')]+[1-t for t in reversed(ta)]
    for a in (W,[I(0)]+tau+[I(1)]):
        assert all(l.hi < u.lo for l,u in zip(a,a[1:]))
    assert all(len(row)==K+1 and all(t.lo>0 for t in row) for row in (M,raw,fee))
    assert M[0].lo == M[0].hi == S
    assert G.lo>S and B.lo>S and F.lo>0 and o.lo>0 and d.lo>0
    assert all(0 < t.lo <= t.hi < S for t in [rho,eta,s0,sinf]+sm)
    policy = [list(map(int,line.split())) for line in (ROOT/'policies').read_text().splitlines()]
    assert len(policy)==K+1 and all(len(row)==m for row in policy)
    Z = 1+(B-1)*d
    beta = B/Z
    x = rho/beta
    h = [(Z*G**i-1)/(B-1) for i in range(K+1)]
    C = [F/(d*G**i) for i in range(K+1)]
    assert all(0<z.lo<=z.hi<S for z in h) and (B-Z*Z).lo>0
    Br,dr,gr = map(Q,[v[5],v[6],v[10]])
    gp = [gr**i for i in range(K+1)]
    zg = [p*(1+(Br-1)*dr) for p in gp]
    kappa = I('.001')

def ledger():
    assert (q,r,g)==(6,10093,11)
    # Parameters of the two median rows (certificates/transport/envelopes/rows).
    rows = [(q,r,B,d,rho),
            (5,7227,I("4.416014077104671"),I("0.15023654182618795"),I("0.5735061206659461")),
            (4,6519,I("4.239755785470573"),I("0.18246834973476492"),I("0.1355733953568399"))]
    pos = total = debt = Q(0)
    h0 = Q(".8377")
    chi = gamma = Q(".0004")
    for (v,count,Bv,dv,rhov),width,u,rate,cost in zip(
            rows,("23.421",".578",".488"),(".0411746",".036957",".029353"),
            (".8377",".785",".785"),("7.067","6.488","6.001")):
        Z = 1+(Bv-1)*dv
        assert (Bv.log()/2-Z.log()-I(count).log()*I(u)).lo > 0
        assert (((Bv/Z)**(v+1)/rhov).log()-I(count).log()*I(rate)).lo > 0
        width,u,rate,cost = map(Q,(width,u,rate,cost))
        assert rate <= h0
        pos += width
        total += width*u
        debt += width*(h0-rate)
        mu = (v+5+debt)/h0-4
        assert mu > 4
        assert max(6+gamma,5+max(1,v-4),v+1,2+(mu+chi)/2,Q(".5")+gamma+(4+mu+chi)/2) <= cost
        assert pos+6+cost <= Q("36.488")
    assert total == Q("1.0000357166") > 1
    print("Verified expansion and schedule",flush=True)

if __name__ == "__main__":
    read()
    ledger()
    selected = set(map(int,sys.argv[1:])) if len(sys.argv)>1 else set(range(K+1))
    assert selected and selected <= set(range(K+1))
    for index in sorted(selected):
        state(index)
