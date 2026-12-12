"""Certificate for the arity-six row with list returns."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from fractions import Fraction as Q
from math import comb
from intervals import I, imin, imax

root=Path(__file__).resolve().parent
pol=iter((root/'policies').read_text().splitlines())
N=512
scale=10**26

def up(x): return int((x.hi*scale).next_plus().to_integral_value(rounding="ROUND_CEILING"))
def low(x): return int((x.lo*scale).next_minus().to_integral_value(rounding="ROUND_FLOOR"))

def binom(a,w):
    return [comb(a,j)*w**j*(1-w)**(a-j) for j in range(a+1)]

def primitive(a,w):
    weights=binom(a+1,w)
    return [sum((t-z)*weights[t] for t in range(z+1,a+2))/(a+1) for z in range(a+1)]

def state(f,i,h,U,cs,params):
    q,K,r,m,br=params
    B,d,rho,eta,o,G,F,T,s,S,*sm=f
    Z=1+(B-1)*d
    beta=B/Z
    x=rho/beta
    M=masses[i]
    grid=[h[i]*t/m for t in range(m+1)]
    last=[[[0]*(q+2) for _ in range(N)] for _ in range(6)]
    integ=[[0]*N for _ in range(6)]
    choices=list(map(int,next(pol).split()))
    assert len(choices)==m
    credits=[]
    P=[[binom(a,w) for w in grid] for a in [q,q+1]]
    J=[[primitive(a,w) for w in grid] for a in [q,q+1]]
    for t,j in enumerate(choices,1):
        assert 0<=j<=K and br*gp[j]>zgi[i]
        assert 1+(zgi[i]-1)*t/m<=zgi[i]/gp[j]
        u,w=grid[t-1:t+1];b=beta*G**(j-i)
        probs=P[0][t]
        fill=imax(*[(q*b*w-z)/sum((k-z)*probs[k] for k in range(z+1,q+1)) for z in range(q)])
        if fill.hi<(b**q).lo:
            cap=fill
            rem=I(1);arr=[None]*(q+1)
            for z in reversed(range(q+1)):
                arr[z]=imin(cap,imax(0,rem)/probs[z])
                rem=rem-arr[z]*probs[z]
            frac=(w-u)/(1-u)
            dens=[sum(v*arr[z+l] for l,v in enumerate(binom(q-z,frac))) for z in range(q+1)]
        else:
            cap=b**q
            dens=[b**z*((1-b*u)/(1-u))**(q-z) for z in range(q+1)]
        lam=imin(x/b**q,o*x/(masses[j]*cap))
        credits.append((lam,j))
        for mode in range(6):
            extra=int(mode in (2,3));a=q+extra
            birth=mode in (1,5)
            pref=0
            for z in range(a+1):
                ratio=lam*masses[j]*dens[z]/(o*x) if mode>=4 else lam*b**q/x*((1/b-u)/(1-u))**(a-z)
                if mode==2:ratio=ratio*G**j/h[j]/U
                end=min(N,max(0,int((N*ratio).hi)+1))
                for lev in range(end):last[mode][lev][z]=t
                if end<=pref:continue
                length=J[extra][t][z]-J[extra][t-1][z]
                mass=up(length if birth else length*F/h[i])
                for lev in range(pref,end):integ[mode][lev]+=mass
                pref=end
    E=[]
    for mode in range(6):
        extra=int(mode in (2,3));a=q+extra
        total=0
        for lev,positions in enumerate(last[mode]):
            mass=0
            for z,t in enumerate(positions[:a+1]):
                if t:
                    mass+=up(J[extra][t][z] if mode in (1,5) else sum(P[extra][t][z:]))
            total+=min(scale,r*mass,r*integ[mode][lev])
        E.append(I(total)/(N*scale))
    first=o*x*(E[4]+F/h[i]*E[5])
    total=first+o*x*x/(1-x)*(E[0]+F/h[i]*E[1])+o*x*F*U/G**i*rho/(1-x)*(E[2]+rho/(1-rho)*E[3])
    nominal=o*x/(1-x)*(1+F/h[i]+F*U/G**i*rho/(1-rho))
    maxfloor=imax(*[-(1-v).log() for v in [s,S]+sm])
    assert (cs[i]/2-costs[i]).lo>(2*(M+nominal)*maxfloor+I('.001')).hi
    rem=total
    floor=-(1-s).log()
    cost=r*M*(1+eta/I(10**12)).log()-M*s.log()
    for depth in range(1,7):
        amount=first if depth==1 else o*x**depth*(E[0]+F/h[i]*E[1]+F*U/G**i*(beta*E[2]+sum(beta**k for k in range(2,depth))*E[3]))
        ret=(sm+[S]*3)[depth-1]
        cost=cost+amount*(r*floor-ret.log());rem=rem-amount
        floor=-(1-ret+ret*(-r*floor).exp()).log()
    cost=cost+rem*(-r*(1-S).log()-S.log())
    assert (cost+I('.001')).hi<costs[i].lo,(i,cost.hi,costs[i].lo)
    A=(1+eta).log();loss=-(1-eta).log()
    # Bound the dual loss by trapezoids using rational numbers.
    lines=[];cells=[];deficit=0
    for k,(lam,j) in enumerate(credits):
        D=Q(up(M*(A+loss)*((1-grid[k])**q-(1-grid[k+1])**q)),scale)
        c=Q(low(lam*((1-T)*cs[j]-costs[j])),scale)
        b=min(Q(low(F/m),scale),Q(low(I(D.numerator)/D.denominator/(lam*(1-2*T)*cs[j])),scale))
        assert min(D,b,c)>0
        lines.append((D,c,b))
        short=up(lam*(costs[j]-T*cs[j]))
        cells.append((short,c if short<=0 else Q(up(lam*((1-T)*cs[j]-costs[j])),scale)))
        deficit=max(deficit,short)
    # If few slots strictly beat the threshold, discard all cells with a shortfall.
    bad=max((c for short,c in cells if short>0),default=0)
    for k in range(m):
        if low(M*A*(1-(1-grid[k])**q))>=deficit:break
    else:raise AssertionError(i)
    good=sum(s<=0 and c>=bad for s,c in cells[k:])
    assert (good*F/m).lo>1,(i,k,good)
    # Check all changes of slope by a sweep.
    changes=[];slope=Q(1);val=Q(0)
    for d0,c,b in lines:
        u=c-d0/b
        if u>0:changes.append((u,-b))
        else:
            val+=b*u
            slope-=b
        changes.append((c,b))
    prev=0;least=val
    for t,inc in sorted(changes):
        val+=slope*(t-prev)
        slope+=inc
        prev=t
        least=min(least,val)
    score=r*(M*(A-(A+loss)*(1-h[i])**q)+I(least.numerator)/least.denominator)
    assert score.lo>cs[i].hi,(i,score.lo,cs[i].hi)
    print(i,"charge slack",float(score.lo-cs[i].hi),"cost slack",float(costs[i].lo-cost.hi),flush=True)

def ledger(head):
    # B,d,rho of the median rows with q=5,4,3 (certificates/transport/envelopes/rows)
    rows=[(6,9943,*head),
          (5,7227,"4.416014077104671","0.15023654182618795","0.5735061206659461"),
          (4,6519,"4.239755785470573","0.18246834973476492","0.1355733953568399"),
          (3,6955,"3.2436361118315316","0.23075170631784034","0.02216300237105267")]
    expan=Q(0)
    penalty=Q(0)
    pos=Q(0)
    for (q,r,B,d,rho),u,h,width,cost in zip(rows,
            (".04124665",".0369571",".0293532",".0193435"),(".8401507",".7857688",".7854819",".7739458"),
            ("23.13311",".57648",".57638",".3936"),("8.54646","7.96998","7.3936","7")):
        B,d,rho=map(I,(B,d,rho))
        Z=1+(B-1)*d
        assert (B.log()/2-Z.log()-I(r).log()*I(u)).lo>0
        assert (((B/Z)**(q+1)/rho).log()-I(r).log()*I(h)).lo>0
        u,h,width,cost=map(Q,(u,h,width,cost))
        pos+=width
        expan+=u*width
        penalty+=width*(Q(".8401507")-h)
        mu=(q+5+penalty)/Q(".8401507")-4
        assert mu>4 and 2+(4+mu)/2<cost
        assert max(q+1, Q("8.119") if q==6 else 7)<=cost
        assert pos+6+cost<=Q("37.67957")
    assert expan>1
    print("Verified expansion and cost",flush=True)

def check():
    global masses,zgi,gp,costs
    line,mass_line,credits,expenses=(root/'data').read_text().splitlines()
    v=line.split()
    q,K,r,m=map(int,v[:4])
    assert (q,K,r,m)==(6,24,9943,192)
    ledger(v[4:7])
    f=list(map(I,v[4:]))
    masses=list(map(I,mass_line.split()))
    cs=list(map(I,credits.split()))
    costs=list(map(I,expenses.split()))
    assert len(cs)==len(masses)==len(costs)==K+1 and len(f)==13
    B,d,rho,eta,o,G,F,T,s,S,*sm=f
    Z=1+(B-1)*d
    assert G.lo>1 and F.lo>=1 and o.lo>0 and B.lo>1 and d.lo>0 and (2*T).hi<1
    assert masses[0].lo==masses[0].hi==1
    assert all(t.lo>0 for t in masses+cs+costs)
    assert all(0<t.lo<=t.hi<1 for t in [rho,eta,s,S,T]+sm)
    h=[(Z*G**i-1)/(B-1) for i in range(K+1)]
    assert all(0<u.lo<=u.hi<1 for u in h) and (B-Z*Z).lo>0
    U=imax(*[G**i/u for i,u in enumerate(h)])
    br,dr,gr=map(Q,[v[4],v[5],v[9]])
    gp=[gr**i for i in range(K+1)]
    zgi=[g*(1+(br-1)*dr) for g in gp]
    indices = set(map(int,sys.argv[1:])) if len(sys.argv)>1 else set(range(K+1))
    assert indices and indices <= set(range(K+1))
    for i in range(K+1):
        if i in indices: state(f,i,h,U,cs,(q,K,r,m,br))
        else: next(pol)
    assert next(pol,None) is None

if __name__=='__main__':
    check()
