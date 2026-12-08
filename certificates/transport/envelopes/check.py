"""Run python3 check.py. Every inequality affecting acceptance is enclosed."""
from pathlib import Path
from fractions import Fraction as Q
from math import comb
from intervals import I, imin, imax

root=Path(__file__).resolve().parent
pol=iter((root/'policies').read_text().splitlines())
N=32
scale=10**26

def up(x): return int((x.hi*scale).next_plus().to_integral_value(rounding="ROUND_CEILING"))
def low(x): return int((x.lo*scale).next_minus().to_integral_value(rounding="ROUND_FLOOR"))

def binom(a,w):
    return [comb(a,j)*w**j*(1-w)**(a-j) for j in range(a+1)]

def primitive(a,w):
    weights=binom(a+1,w)
    return [sum((t-z)*weights[t] for t in range(z+1,a+2))/(a+1) for z in range(a+1)]

def state(f,i,h,U,cs,params):
    q,K,r,m,br,zr,gr=params
    B,d,rho,eta,o,G,F,T,s,S,*sm=f
    Z=1+(B-1)*d
    beta=B/Z
    x=rho/beta
    M=T**i
    grid=[h[i]*t/m for t in range(m+1)]
    last=[[[0]*(q+2) for _ in range(N)] for _ in range(6)]
    integ=[[0]*N for _ in range(6)]
    choices=list(map(int,next(pol).split()))
    assert len(choices)==m
    credits=[]
    P=[[binom(a,w) for w in grid] for a in [q,q+1]]
    J=[[primitive(a,w) for w in grid] for a in [q,q+1]]
    for t,j in enumerate(choices,1):
        assert 0<=j<=K and br*gr**(j-i)>zr
        assert 1+(zr*gr**i-1)*t/m<=zr*gr**(i-j)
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
        lam=imin(x/b**q,o*x/(T**j*cap))
        credits.append(low(lam*(cs[j]-I('.001'))))
        for mode in range(6):
            extra=int(mode in (2,3));a=q+extra
            birth=mode in (1,5)
            pref=0
            for z in range(a+1):
                ratio=lam*T**j*dens[z]/(o*x) if mode>=4 else lam*b**q/x*((1/b-u)/(1-u))**(a-z)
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
    assert cs[i].lo>(2*(M+nominal)*maxfloor+I('.001')).hi
    rem=total
    floor=-(1-s).log()
    cost=r*M*(1+eta/I(10**12)).log()-M*s.log()
    for depth in range(1,7):
        amount=first if depth==1 else o*x**depth*(E[0]+F/h[i]*E[1]+F*U/G**i*(beta*E[2]+sum(beta**k for k in range(2,depth))*E[3]))
        ret=(sm+[S]*3)[depth-1]
        cost=cost+amount*(r*floor-ret.log());rem=rem-amount
        floor=-(1-ret+ret*(-r*floor).exp()).log()
    cost=cost+rem*(-r*(1-S).log()-S.log())
    pool=[];A=(1+eta).log();loss=-(1-eta).log()
    for k in reversed(range(m+1)):
        if k<m:pool.append(credits[k])
        budget=scale;value=0
        for cr in sorted(pool,reverse=True):
            take=min(budget,low(F/m));value+=take*cr;budget-=take
            if budget==0:break
        miss=(1-grid[k])**q
        score=(M*(A*(1-miss)-loss*miss)+I(value)/scale**2)*r/2
        assert score.lo>(cost+cs[i]).hi,(q,i,k,score.lo,(cost+cs[i]).hi)

arities=[]
for line in (root/'rows').read_text().splitlines():
    v=line.split();q,K,r,m=map(int,v[:4])
    assert q==len(arities)+2 and r%2==1 and r>1 and m>0
    f=list(map(I,v[4:17]));cs=list(map(I,v[17:]));assert len(cs)==K+1
    B,d,rho,eta,o,G,F,T,s,S,*sm=f;Z=1+(B-1)*d
    assert G.lo>1 and F.lo>=1 and T.lo>0 and o.lo>0
    assert all(0<t.lo<=t.hi<1 for t in [rho,eta,s,S]+sm)
    h=[(Z*G**i-1)/(B-1) for i in range(K+1)]
    assert all(0<u.lo<=u.hi<1 for u in h) and (B-Z*Z).lo>0
    U=imax(*[G**i/u for i,u in enumerate(h)])
    br,dr,gr=map(Q,[v[4],v[5],v[9]])
    for i in range(K+1):
        state(f,i,h,U,cs,(q,K,r,m,br,1+(br-1)*dr,gr))
    arities.append(q)
    print('Verified arity',q,flush=True)
assert next(pol,None) is None and arities == list(range(2,7))
