from pathlib import Path
from fractions import Fraction as F
from rank_check import certify,log
from sys import argv
base=Path(__file__).resolve().parent
rows={}
def record(idx,q,r,B,d,rho):
        Z=1+(B-1)*d
        al=log(B)[0]/2-log(Z)[1]
        ah=log(B)[1]/2-log(Z)[0]
        assert al>0 and 0<rho<1 and B>Z>1
        def down(v):return F((v*10**6).__floor__(),10**6)
        assert int(idx) not in rows
        rows[int(idx)]=(q,-down(-log(F(r))[1]/al),down(log(1/rho)[0]/ah),down(log(B/Z)[0]/ah))


for line in (base/'adaptive_rows').read_text().splitlines():
    i,part=line.split(' ',1)
    fields=part.split()
    if '--ledger-only' not in argv:
        certify(part)
        print('verified adaptive row',i,flush=True)
    record(i,int(fields[0]),int(fields[2]),*map(F,fields[4:7]))

for line in (base/'envelopes'/'rows').read_text().splitlines():
    fields=line.split()
    q=int(fields[0])
    record(10000+q,q,int(fields[2]),*map(F,fields[4:7]))

from bisect import bisect_right
for tag in ('fp','lp'):
    sch=[(rows[int(i)],F(int(f),10**11)) for i,f in (l.split() for l in (base/(tag+'_schedule')).read_text().splitlines())]
    assert all(f>0 for _,f in sch) and sum(f for _,f in sch)>1
    P=[F(0)]
    for (v,b,a,g),f in sch:P.append(P[-1]+b*f)
    def interp(x,src,dst):
        if x==src[-1]:return dst[-1]
        j=bisect_right(src,x)-1
        return dst[j]+(dst[j+1]-dst[j])*(x-src[j])/(src[j+1]-src[j])
    peak=max(50,P[-1]+16) if tag=='lp' else F(0)
    for j,((q,*_),f) in enumerate(sch):
        ends={P[j],P[j+1]}
        curves=[]
        for absolute in (False,True):
            E=(4 if tag=='lp' else 1)+(q+1)*absolute
            D=[F(0)]
            for (v,b,a,g),length in sch[:j+1]:
                assert 7>=v>=q>=2 and a>0 and g>0
                D.append(D[-1]+length*(a+(v-q+(q+1)*absolute)*g))
            for y in D:
                if D[-2]<y+E<D[-1]:ends.add(interp(y+E,D,P[:j+2]))
            curves.append((D,E))
        def histories(x):
            out=[]
            for D,E in curves:
                y=interp(x,P[:j+2],D)
                out.append(x-interp(max(0,y-E),D,P[:j+2])+max(0,E-y))
            return out
        points=sorted(ends)
        for l,r in zip(points,points[1:]):
            h,k=histories(l);a=h-k
            h,k=histories(r);b=h-k
            if a*b<0:ends.add(l+(r-l)*a/(a-b))
        for x in ends:
            H=histories(x)[0] if tag=='fp' else min(histories(x))
            if tag=='fp':peak=max(peak,x+q+2+(q-1+F(q,1000000))*H,x+q+4+F(1,100000))
            else:peak=max(peak,x+q+7+(q-1+F(1,10000))*H,x+q+11,x+6+min(2*q+4,max(q+7,13)))
    print(len(sch),float(P[-1]),float(peak))
    assert peak<(F('60.70') if tag=='lp' else F('40.966'))
    if tag=='fp':assert P[-1]<F('34.282')
