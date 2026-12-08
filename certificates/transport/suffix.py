"""Check the grouped fixed-point schedule against the manuscript and both parameter files."""
from fractions import Fraction as Q
from pathlib import Path
certificates = Path(__file__).resolve().parent
from rank_check import log  # outward-rounded rational intervals

fields = {}
for line in (certificates / "adaptive_rows").read_text().splitlines():
    key, *row = line.split()
    fields[key] = row
new_rows = certificates / "envelopes/rows"
for line in new_rows.read_text().splitlines():
    row = line.split()
    fields["N" + row[0]] = row

# Each tuple is one independently amplified group, in execution order.
groups = [("N6",), ("3604",), ("3713", "N5"), ("3612",),
          ("3700", "N4"), ("3600", "N3", "N2")]
# Round each overhead upward to 0.001 before allocating integer depths.
arity, overhead, growth = [], [], []
for group_number, group in enumerate(groups, 1):
    prefix = []
    for key in group:
        row = fields[key]
        q = int(row[0])
        r, boost, cutoff, decay = map(Q, (row[2], *row[4:7]))
        beta = boost / (1 + (boost - 1) * cutoff)
        log_r = log(r)
        log_boost = log(boost)
        log_z = log(boost / beta)
        p = (log_r[0] / (log_boost[1]/2 - log_z[0]),
             log_r[1] / (log_boost[0]/2 - log_z[1]))
        prefix.append((q, log_r[1], decay, beta))
        h = max(Q(1), *(lr / log(b**(v-q) / rho)[0] for v,lr,rho,b in prefix))
        power = group_number + max(2, 1 + (q-1)*h, (q-1+Q(q,1000))*h)
        a = Q(-(-power * 1000 // 1), 1000)
        assert not growth or growth[-1][1] < p[0]
        assert not arity or arity[-1] >= q
        assert not overhead or overhead[-1] >= a
        arity.append(q)
        growth.append(p)
        overhead.append(a)
        print(key, q, float(a))

def upper_coefficient(values):
    tail = sum((a-b)/p[1] for a,b,p in zip(values, values[1:], growth[1:]))
    return values[0] - growth[0][0]*tail

# Group the two dimension terms with p_1 before interval evaluation.
dimension_factor = 1 - sum(Q(a-b)/p[1] for a,b,p in zip(arity, arity[1:], growth[1:]))
assert dimension_factor > 0
dimension = arity[0] + 1 + Q(1,100000) + growth[0][1]*dimension_factor
precision = upper_coefficient(overhead)
assert dimension < Q("29.66622") and precision < Q("27.875")
print("Certified D < 29.66622 and E < 27.875.")
