"""Exact check of the fixed-point width schedule and its exponents.

All arithmetic is in rational numbers.  The script
  1. verifies, with outward-rounded rational logarithms, that each stated
     rate is a strict lower bound for log A / log r, where
     A = sqrt(B) / (1 + (B - 1) kappa) is the expansion of the row;
  2. defines the widths of the eight runs as functions of t = log_d L and
     checks, at many rational t, that every used run satisfies
     (cumulative width) + (cost exponent) <= Omega + 7 + 2u;
  3. computes the exact coefficients of the affine majorants of the bit-work
     exponent t + Omega + 7 + 2u and checks the rounded coefficients stated in
     the paper, with strict slack;
  4. computes the exponent at t = 0 and t = 1, the evaluation exponents, and
     the exponents of the separate evaluation-count schedule.
Run with:  python3 fp_exponent.py   (assertions must be enabled).
"""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Enable assertions.")


def log_bounds(y):
    """Rational lower and upper bounds for the natural logarithm of y >= 1."""
    def series(x):
        # log x = 2 atanh((x-1)/(x+1)); 20 odd terms and a geometric tail.
        assert 1 <= x <= 2
        s = (x - 1) / (x + 1)
        lo = sum(2 * s**j / j for j in range(1, 41, 2))
        return lo, lo + 2 * s**41 / (1 - s * s)
    y = Q(y)
    assert y >= 1
    m = 0
    while y > 2:
        y /= 2
        m += 1
    a, b = series(Q(2))
    u, v = series(y)
    return m * a + u, m * b + v


def rate_lower(B, kappa, r):
    """A rational lower bound for log(sqrt(B)/(1+(B-1)kappa)) / log r."""
    num = log_bounds(B)[0] / 2 - log_bounds(1 + (B - 1) * kappa)[1]
    assert num > 0
    return num / log_bounds(r)[1]


# Rows in execution order: name, arity, branching r, boost B, cutoff kappa,
# stated rate.  The signed rows of arity 6 and 5 and the four-slot signed row
# come from the signed-rank certificates, the list row from the arity-six list
# certificate, and the median rows from the envelope appendix.
ROWS = [
    ("S6", 6, 58619, "5.164766272", "0.085908391", ".046915"),
    ("W6list", 6, 9943, "4.049762211604392", "0.12350869720536649", ".0412466"),
    ("S5", 5, 20355, "5.071300413", "0.119341093", ".041910"),
    ("W5", 5, 7227, "4.416014077104671", "0.15023654182618795", ".036957"),
    ("S4", 4, 16229, "4.5717567", "0.1587956", ".032045"),
    ("W4", 4, 6519, "4.239755785470573", "0.18246834973476492", ".029353"),
    ("W3", 3, 6955, "3.2436361118315316", "0.23075170631784034", ".019343"),
    ("W2", 2, 18023, "2.20620420672", "0.3107633035525473", ".007887"),
]
rate = {}
for name, q, r, B, kappa, stated in ROWS:
    assert r % 2 == 1
    lower = rate_lower(Q(B), Q(kappa), r)
    assert lower > Q(stated), name
    rate[name] = Q(stated)
    print(f"rate {name:7s} r={r:6d}  log A/log r > {float(lower):.7f} > {stated}")

a, b = rate["S6"], rate["W6list"]
e5 = rate["S5"] - rate["W5"]          # gain of S5 over W5 per unit width
e4 = rate["S4"] - rate["W4"]          # gain of S4 over W4 per unit width
e2 = rate["W2"]
Z = rate["W5"] + rate["W4"] + rate["W3"]
assert a > b > 0 and e5 > 0 and e4 > 0
assert 60 * rate["W3"] > 1             # the factor 2^60 adds expansion > 2


def pos(x):
    return max(Q(0), x)


def schedule(t):
    """Widths and per-probe cost exponents of the runs at t = log_d L."""
    u = pos(t - 1)
    v5, v4, v2 = pos(1 - 6 * t), pos(1 - 5 * t), pos(1 - t)
    Gamma = Z + e5 * v5 + e4 * v4 + e2 * v2
    wb = min(7 * t - 2 * u, (1 - Gamma) / b)
    ws = (1 - Gamma - b * wb) / a
    assert ws >= 0 and wb > 0
    runs = [("S6", ws, 7 + 7 * t), ("W6list", wb, 7 + 2 * u),
            ("S5", v5, 6 + 6 * t), ("W5", 1 - v5, 6 + 2 * u),
            ("S4", v4, 5 + 5 * t), ("W4", 1 - v4, 5 + 2 * u),
            ("W3", Q(1), 4 + 2 * u), ("W2", v2, 3 + t + u)]
    # Expansion: sum of rate times width is exactly one.
    assert sum(rate[n] * w for n, w, _ in runs) == 1
    return u, wb + ws, runs


def exponent(t):
    """Bit-work exponent t + Omega + 7 + 2u, checked against every run."""
    u, Omega, runs = schedule(t)
    cumulative, worst = Q(0), Q(0)
    for name, w, C in runs:
        if w == 0:
            continue
        cumulative += w
        assert cumulative + C <= Omega + 7 + 2 * u, (name, t)
        worst = max(worst, cumulative + C)
    assert worst == Omega + 7 + 2 * u
    evaluations = t + cumulative          # log_d of L * (probes per trial)
    return t + worst, evaluations, Omega


# Exact affine majorants p + c t of the exponent.
# For t <= 1, w_b = 7t; replace v5, v4 by 1-6t, 1-5t or by 0.
assert (1 - Z - e5 - e4 - e2) / b > 7
lines_small = []
for j, k, P, C in [(1, 1, "26.159", "2.935"), (0, 1, "26.264", "2.301"),
                   (0, 0, "26.322", "2.014")]:
    p = 7 + (1 - Z - j * e5 - k * e4 - e2) / a
    c = 8 - (7 * b - 6 * j * e5 - 5 * k * e4 - e2) / a
    assert Q(P) - p > 0 and Q(P) + Q(C) - p - c > 0
    lines_small.append((p, c, Q(P), Q(C)))
    print(f"t<=1 line ({j},{k}): exact {float(p):.6f} + {float(c):.6f} t;"
          f" stated {P} + {C} t; slack {float(Q(P)-p):.6f} at 0,"
          f" {float(Q(P)+Q(C)-p-c):.6f} at 1")
# For t >= 1, Gamma = Z and Omega increases with w_b.
lines_large = []
for p, c, P, C in [(7 + (1 - Z - 2 * b) / a, 8 - 5 * b / a, "24.731", "3.605"),
                   (5 + (1 - Z) / b, Q(3), "27.168", "3.001")]:
    assert Q(P) + Q(C) - p - c > 0 and Q(C) - c > 0
    lines_large.append((p, c, Q(P), Q(C)))
    print(f"t>=1 line: exact {float(p):.6f} + {float(c):.6f} t;"
          f" stated {P} + {C} t; slack {float(Q(P)+Q(C)-p-c):.6f} at 1,"
          f" slope slack {float(Q(C)-c):.6f}")

# The exponent lies below the exact majorants on a grid of rational t,
# the evaluation exponents are as stated, and Omega <= (1 - Z)/b.
for i in range(0, 801):
    t = Q(i, 100)
    if t == 0:
        continue
    E, ev, Omega = exponent(t)
    assert Omega <= (1 - Z) / b
    lines = lines_small if t <= 1 else lines_large
    assert E <= min(p + c * t for p, c, _, _ in lines), t
    if t <= 1:
        assert ev == E - 3 - t
    else:
        assert ev == E - 2 - 2 * t
# Limits at t = 0 and the value at t = 1 (exact formulas).
E0 = 7 + (1 - Z - e5 - e4 - e2) / a
E1, ev1, Omega1 = exponent(Q(1))
print(f"exponent at t=0: {float(E0):.6f}   at t=1: {float(E1):.6f}")
assert E0 < Q("26.159") and E1 < Q("28.336")
print(f"evaluation exponent at t=0: {float(E0 - 3):.6f}   at t=1: {float(ev1):.6f}")
assert (1 - Z) / b < Q("22.168")
assert Q("26.322") + Q("2.014") == Q("24.731") + Q("3.605") == Q("28.336")
# The dropped middle line improves the two-line minimum by less than 0.01.
gain = max(min(Q("26.159") + Q("2.935") * t, Q("26.322") + Q("2.014") * t)
           - (Q("26.264") + Q("2.301") * t) for t in (Q(i, 1000) for i in range(1001)))
assert 0 < gain < Q(1, 100)
print(f"largest gain of the middle line on [0,1]: {float(gain):.6f}")
# Separate schedule: S6 alone with r^h >= (4d)^(1/a).
assert 1 / a < Q("21.316") and 7 + 1 / a < Q("28.316")
print(f"separate schedule: evaluations d^{float(1/a):.6f} L,"
      f" work d^{float(7 + 1/a):.6f} L^8")
print("all checks passed")
