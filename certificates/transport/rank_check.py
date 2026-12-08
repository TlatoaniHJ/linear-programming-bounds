"""Exact certificate for adaptive suffix measures. Run with Python 3."""
from fractions import Fraction as Q
from math import comb
from functools import lru_cache

unit = 10**35

def down(x):
    return Q(x.numerator*unit//x.denominator, unit)

def series(x):
    t = (x-1)/(x+1)
    s = 2*sum(t**(2*j+1)/(2*j+1) for j in range(42))
    return down(s), -down(-s-2*t**85/(85*(1-t*t)))

@lru_cache(None)
def log(x):
    h = 0
    while x < 1:
        h -= 1
        x *= 2
    while x >= 2:
        h += 1
        x /= 2
    a,b = series(x)
    c,d = series(Q(2))
    return a+min(h*c,h*d), b+max(h*c,h*d)


def certify(line):
    fields = line.split()
    q,K,r,m = map(int, fields[:4])
    B,d,rho,eta,o,G,F,T,s,S,*c = map(Q, fields[4:])
    assert 2<=q<=7 and K>=0 and r%2==1 and r>1 and m>0
    Z=1+(B-1)*d
    beta=B/Z
    x=rho/beta
    assert 1<Z and Z*Z<B and 0<rho<1 and G>1 and F>=1
    assert 0<eta<1 and 0<S<s<1 and o>0 and T>0 and len(c)==K+1
    a=log(1+eta)[0]
    loss=-log(1-eta)[0]
    nu=log(1+eta/10**12)[1]
    L0,LD=-log(1-s)[0],-log(1-S)[0]
    J0,JD=-log(s)[0],-log(S)[0]
    h=[(Z*G**i-1)/(B-1) for i in range(K+1)]
    assert all(0<u<1 for u in h) and 0<x<1
    high=max(G**i/u for i,u in enumerate(h))
    slack=Q(1,1000)
    for i in range(K+1):
        M=T**i
        R1=o*x*(1+F/h[i])
        R=(R1+o*x*F*high/G**i*rho/(1-rho))/(1-x)
        assert R>=R1 and c[i]>(M+R)*max(L0,LD)+slack
        cost=r*(M*nu+R1*L0+(R-R1)*LD)+M*J0+R*JD
        cells=[]
        width=h[i]/m
        for t in range(m):
            u=t*width
            W=u+width
            atoms=[comb(q,k)*W**k*(1-W)**(q-k) for k in range(q+1)]
            moments=[sum((z-k)*atoms[z] for z in range(k+1,q+1)) for k in range(q)]
            choices=[]
            for j in range(K+1):
                b=beta*G**(j-i)
                if b<=1 or b*(1+(B-1)*W)>B:continue
                assert 0<b*W<1
                density=min(b**q,max((q*b*W-k)/moments[k] for k in range(q)))
                lam=min(x/b**q,o*x/(T**j*density))
                choices.append(lam*(c[j]-slack))
            cells.append((u,down(max(choices)),down(F/m)))
        pool=[]
        for u,credit,cap in [(h[i],Q(0),Q(0))]+list(reversed(cells)):
            pool.append((credit,cap))
            pool.sort(reverse=True)
            budget=Q(1)
            val=Q(0)
            for v,length in pool:
                take=min(budget,length)
                val+=take*v
                budget-=take
                if not budget: break
            hit=1-(1-u)**q
            assert r*(M*(a*hit-loss*(1-hit))+val)/2>cost+c[i],i
