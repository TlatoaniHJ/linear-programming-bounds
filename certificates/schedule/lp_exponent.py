#!/usr/bin/env python3
"""Exact check of the linear-programming cost exponent.

Recomputes, in rational arithmetic, the exponent bookkeeping of the
linear-programming schedule (Table ls:runs): four runs S6, W6ord, W5, W4.
All inputs are the decimal constants printed in the paper; no floating
point is used.  Run from the repository root:

    python3 -I certificates/schedule/lp_exponent.py
"""
from fractions import Fraction as F

TARGET = F("33.146")
TRIALS = 4                       # T = O~(N^4) root trials
H0 = F("0.836")                  # common slope used for retention
SLOPE_DEFICIT = F("0.051")       # .836 - .785 for the rows W5 and W4
GAMMA = F("0.0004")              # absorbs logarithmic factors
XI = F("0.0004")                 # thinning exponent xi_t
SIGNED_PRICING = F(10)           # Lemma pc:lp-signed
SETUP = 30                       # O~(D^15) = O~(N^30)
SETUP_ALLOWANCE = 32

# name, arity q, branching r, width w, rate, slope, stated C
RUNS = [
    ("S6",    6, 155001, F("19.146"), F("0.04407"),   F("0.836"),  F(10)),
    ("W6ord", 6, 10093,  F("2.918"),  F("0.0411746"), F("0.8377"), F("7.082")),
    ("W5",    5, 7227,   F("0.577"),  F("0.036957"),  F("0.785"),  F("6.505")),
    ("W4",    4, 6519,   F("0.504"),  F("0.029353"),  F("0.785"),  F("6.001")),
]


def check(cond, msg):
    if not cond:
        raise SystemExit("FAILED: " + msg)
    print("ok   " + msg)


def fmt(x, d=6):
    return f"{float(x):.{d}f}"


def main():
    # 1. cumulative widths and the identity 4 + X + C = 33.146
    X = F(0)
    cum = {}
    for name, q, r, w, rate, slope, C in RUNS:
        X += w
        cum[name] = X
        check(TRIALS + X + C == TARGET,
              f"{name}: 4 + X + C = 4 + {X} + {C} = {TARGET}")

    # 2. expansion: sum of width * rate exceeds one
    s = sum(w * rate for _, _, _, w, rate, _, _ in RUNS)
    check(s > 1, f"sum w*rate = {s} = {fmt(s, 10)} > 1")

    # 3. slopes: deficit below H0 only for W5, W4, equal to .051
    for name, q, r, w, rate, slope, C in RUNS:
        if slope < H0:
            check(H0 - slope == SLOPE_DEFICIT,
                  f"{name}: slope deficit {H0 - slope} = .051")
        else:
            check(slope >= H0, f"{name}: slope {slope} >= {H0}")

    # 4. retention exponents mu_q = (q+5+e_q)/h0 - 4
    e = {6: F(0)}
    low = F(0)
    for name, q, r, w, rate, slope, C in RUNS:
        if q < 6:
            low += w
            e[q] = SLOPE_DEFICIT * low
    mu = {q: (q + 5 + e[q]) / H0 - 4 for q in e}
    for q in sorted(mu, reverse=True):
        print(f"     e_{q} = {e[q]}   mu_{q} = {fmt(mu[q])}")
    check(mu[6] < F("9.158") and mu[5] < F("7.997") and mu[4] < F("6.832"),
          "mu_6 < 9.158, mu_5 < 7.997, mu_4 < 6.832")
    check(all(m >= 4 for m in mu.values()), "mu_q >= 4 (hypothesis M >= N^4)")
    check(all(mu[q] + 4 < cum["S6"] for q in mu),
          "mu_q + 4 < 19.146: only signed-run classes are root-retained")
    check(mu[6] + 4 < F("13.16"), "root-retained classes: l_root <= N^13.16")

    # 5. per-probe cost lower bounds
    for name, q, r, w, rate, slope, C in RUNS:
        if name == "S6":
            hist = 3 + mu[6] / 2
            need = max(SIGNED_PRICING, F(7), hist, F(6))
            check(need <= C,
                  f"S6: max(10, 7, 3+mu6/2={fmt(hist, 4)}, 6) = {fmt(need, 4)} <= {C}")
        else:
            m = 6 if name == "W6ord" else q
            need = max(F(6), F(q + 1), F(5 + max(1, q - 4)),
                       F(5, 2) + (mu[m] + XI) / 2) + GAMMA
            check(need <= C, f"{name}: winner bound {fmt(need, 5)} <= {C}")

    # 6. side terms
    m6 = mu[6]
    terms = {
        "setup (O~(N^30))": F(SETUP),
        "setup allowance (O~(N^32))": F(SETUP_ALLOWANCE),
        "maps 2+2+(2+mu6)+10": 2 + 2 + (2 + m6) + 10,
        "maps, conservative 2+2+(2+mu6)+16": 2 + 2 + (2 + m6) + 16,
        "static build 2+6+(6+mu6)": 2 + 6 + (6 + m6),
        "static reads 4+(mu6+4)+3+(6+mu6)/2": 4 + (m6 + 4) + 3 + (6 + m6) / 2,
        "labels at W4 4+X+6": TRIALS + cum["W4"] + 6,
        "learning requests 2+4": F(6),
    }
    for k, v in terms.items():
        check(v < TARGET, f"{k} = {fmt(v, 3)} < {TARGET}")

    print(f"exponent {TARGET}; fixed log factors absorbed below 33.15")
    print("all checks passed")


if __name__ == "__main__":
    main()
