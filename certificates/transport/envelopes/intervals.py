"""Closed intervals. Decimal basic operations round to nearest; enlarge one ulp."""
from decimal import Decimal as D, getcontext
getcontext().prec = 48

class I:
    def __init__(self, a, b=None):
        self.lo = D(a)
        self.hi = self.lo if b is None else D(b)
    def __add__(a,b):
        b=iv(b)
        return I((a.lo+b.lo).next_minus(),(a.hi+b.hi).next_plus())
    __radd__=__add__
    def __neg__(a):
        return I(a.hi.copy_negate(),a.lo.copy_negate())
    def __sub__(a,b): return a+(-iv(b))
    def __rsub__(a,b): return iv(b)+(-a)
    def __mul__(a,b):
        b=iv(b)
        vals=[u*v for u in (a.lo,a.hi) for v in (b.lo,b.hi)]
        return I(min(vals).next_minus(),max(vals).next_plus())
    __rmul__=__mul__
    def __truediv__(a,b):
        b=iv(b)
        assert b.lo>0
        return a*I((1/b.hi).next_minus(),(1/b.lo).next_plus())
    def __rtruediv__(a,b): return iv(b)/a
    def __pow__(a,n):
        if n<0:return 1/(a**(-n))
        v=I(1)
        for _ in range(n):v=v*a
        return v
    def log(a):
        assert a.lo>0
        return I(a.lo.ln().next_minus(),a.hi.ln().next_plus())
    def exp(a):
        return I(a.lo.exp().next_minus(),a.hi.exp().next_plus())

def iv(v):return v if isinstance(v,I) else I(v)
def imax(*vs):
    v=list(map(iv,vs))
    return I(max(x.lo for x in v),max(x.hi for x in v))
def imin(*vs):
    v=list(map(iv,vs))
    return I(min(x.lo for x in v),min(x.hi for x in v))
