"""Fixed-point closed intervals for the price-search certificate."""
from fractions import Fraction

S = 10**40

class I:
    __slots__ = ("lo", "hi")
    def __init__(self, a, b=None):
        if b is not None:                 # endpoints already scaled
            assert type(a) is type(b) is int and a <= b
            self.lo, self.hi = a, b
        elif type(a) is int:
            self.lo = self.hi = a*S
        else:
            n = Fraction(a)*S
            self.lo, self.hi = n//1, -(-n//1)

    def __add__(a, b):
        b = iv(b)
        return I(a.lo + b.lo, a.hi + b.hi)
    __radd__ = __add__

    def __neg__(a): return I(-a.hi, -a.lo)
    def __sub__(a,b): return a + (-iv(b))
    def __rsub__(a,b): return iv(b) + (-a)

    def __mul__(a,b):
        b = iv(b)
        v = (a.lo*b.lo, a.lo*b.hi, a.hi*b.lo, a.hi*b.hi)
        return I(min(v)//S, -(-max(v)//S))
    __rmul__ = __mul__

    def __truediv__(a,b):
        b = iv(b)
        assert b.lo > 0
        return a * I(S*S//b.hi, -(-S*S//b.lo))
    def __rtruediv__(a,b): return iv(b)/a

    def __pow__(a,n):
        assert isinstance(n, int)
        if n < 0: return 1/a**(-n)
        v = I(1)
        for _ in range(n): v *= a
        return v

    def log(a):
        assert a.lo > 0
        k = 0
        while a.lo < S:
            a *= 2
            k -= 1
        while a.lo >= 2*S:
            a /= 2
            k += 1
        return k*LOG_TWO + log_small(a)

    def exp(a):
        # Horner evaluation of the degree-40 Maclaurin polynomial
        k = 0
        while max(-a.lo, a.hi) > S:
            a /= 2
            k += 1
        y = I(1)
        for j in range(40,0,-1):
            y = 1 + a*y/j
        y += I(-1,1)                     # 3/41! < 1/S
        for _ in range(k): y *= y
        return y

def iv(x): return x if type(x) is I else I(x)
def imin(*args):
    v = list(map(iv, args))
    return I(min(x.lo for x in v), min(x.hi for x in v))
def imax(*args):
    v = list(map(iv, args))
    return I(max(x.lo for x in v), max(x.hi for x in v))

def log_small(a):
    t = (a-1)/(a+1)
    assert 0 <= t.lo <= t.hi and 2*t.hi <= S
    y, w = I(0), t*t
    for k in range(69,-1,-1):
        y = y*w + I(1)/(2*k+1)
    return 2*t*y + I(0,1)               # tail <= (8/3) 2^(-141)

LOG_TWO = log_small(I(2))
