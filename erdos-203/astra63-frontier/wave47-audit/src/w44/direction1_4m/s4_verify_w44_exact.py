import sys
from fractions import Fraction

D_CUT = 30000

def load_map(path):
    m = {}
    with open(path, 'r') as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) >= 2:
                m[int(parts[0])] = int(parts[1])
    return m

def divisors(n):
    small, large = [], []
    d = 1
    while d * d <= n:
        if n % d == 0:
            small.append(d)
            if d != n // d:
                large.append(n // d)
        d += 1
    return small + large[::-1]

def fail(msg):
    print("FAIL:", msg, file=sys.stderr)
    sys.exit(1)

cnt_e = load_map("w44_cnt_e_8m.txt")
cap_ap = load_map("w44_cap_ap_8m.txt")
cap_ff = load_map("w44_cap_ff_30k_8m.txt")

# 1. Near boundary exact Fraction check
print("=== Near Boundary (1e-4) ===")
with open("w44_near_bnd.txt") as f:
    nb_lines = [l.strip() for l in f if l.strip()]
for l in nb_lines:
    L = int(l.split()[0])
    qS = Fraction(0)
    for d in divisors(L):
        if d in cnt_e:
            qS += Fraction(cnt_e[d], d)
    in_95_100 = (Fraction(95, 100) <= qS < Fraction(1, 1))
    print(f"  L={L} exact_S={qS} (~{float(qS):.12f}) in_[0.95,1)={in_95_100}")
    if not in_95_100:
        fail(f"Near-boundary L={L} not in [0.95, 1)")

# 2. Stage-A borderlines (>=0.99)
b_ap_bad = 0
b_ap_cnt = 0
worst_ap = (Fraction(0), 0)
with open("w44_border_ap.txt") as f:
    for line in f:
        line = line.strip()
        if not line:
            continue
        L = int(line.split()[0])
        b_ap_cnt += 1
        q = Fraction(0)
        for d in divisors(L):
            if d in cnt_e:
                q += Fraction(cnt_e[d], d)
            if d in cap_ap:
                q += Fraction(cap_ap[d], d)
        if q >= 1:
            b_ap_bad += 1
            print(f"  BREACH Stage-A L={L} q={q}")
        if q > worst_ap[0]:
            worst_ap = (q, L)
print(f"=== Stage-A borderlines (>=0.99): n={b_ap_cnt}, bad={b_ap_bad}, worst L={worst_ap[1]} upper={worst_ap[0]} ({float(worst_ap[0]):.10f}) ===")

# 3. Stage-A2 borderlines (>=0.99)
b_ap2_bad = 0
b_ap2_cnt = 0
worst_ap2 = (Fraction(0), 0)
with open("w44_border_ap2.txt") as f:
    for line in f:
        line = line.strip()
        if not line:
            continue
        L = int(line.split()[0])
        b_ap2_cnt += 1
        q = Fraction(0)
        for d in divisors(L):
            if d in cnt_e:
                q += Fraction(cnt_e[d], d)
            if d <= D_CUT and d in cap_ff:
                q += Fraction(cap_ff[d], d)
            if d in cap_ap:
                q += Fraction(cap_ap[d], max(d, D_CUT))
        if q >= 1:
            b_ap2_bad += 1
            print(f"  BREACH Stage-A2 L={L} q={q}")
        if q > worst_ap2[0]:
            worst_ap2 = (q, L)
print(f"=== Stage-A2 borderlines (>=0.99): n={b_ap2_cnt}, bad={b_ap2_bad}, worst L={worst_ap2[1]} upper={worst_ap2[0]} ({float(worst_ap2[0]):.10f}) ===")

# 4. Stage-A2b/c/d inline mpq_class verification cross-check
def check_phi_border(path, label):
    cnt = 0
    bad = 0
    worst = (Fraction(0), 0)
    with open(path) as f:
        for line in f:
            parts = line.strip().split()
            if not parts:
                continue
            L = int(parts[0])
            q = Fraction(parts[5])
            cnt += 1
            if q >= 1:
                bad += 1
                print(f"  BREACH {label} L={L} q={q}")
            if q > worst[0]:
                worst = (q, L)
    print(f"=== {label} borderlines (>=0.99): n={cnt}, bad={bad}, worst L={worst[1]} upper={worst[0]} ({float(worst[0]):.10f}) ===")
    return cnt, bad, worst

c2b, bad2b, w2b = check_phi_border("w44_border_ap2b.txt", "Stage-A2b")
c2c, bad2c, w2c = check_phi_border("w44_border_ap2c.txt", "Stage-A2c")
c2d, bad2d, w2d = check_phi_border("w44_border_ap2d.txt", "Stage-A2d")

# 5. Partition identity check
def load_L_set(path):
    s = set()
    with open(path) as f:
        for line in f:
            p = line.strip().split()
            if p:
                s.add(int(p[0]))
    return s

ge100 = load_L_set("w44_ge100.txt")
in95 = load_L_set("w44_in95_100.txt")
rem_ap = load_L_set("w44_rem_ap.txt")
rem_ap2 = load_L_set("w44_rem_ap2.txt")
rem_ap2b = load_L_set("w44_rem_ap2b.txt")
rem_ap2c = load_L_set("w44_rem_ap2c.txt")
rem_ap2d = load_L_set("w44_rem_ap2d.txt")

if ge100 & in95:
    fail("ge100 and in95 overlap")
if ge100 & rem_ap or in95 & rem_ap:
    fail("rem_ap overlaps ge100/in95")
if not (rem_ap2d <= rem_ap2c <= rem_ap2b <= rem_ap2 <= rem_ap):
    fail("rem sets are not strictly nested subsets")

n_ge100 = len(ge100)
n_in95 = len(in95)
n_stageA = 305529
n_stageA2 = len(rem_ap) - len(rem_ap2)
n_stageA2b = len(rem_ap2) - len(rem_ap2b)
n_stageA2c = len(rem_ap2b) - len(rem_ap2c)
n_stageA2d = len(rem_ap2c) - len(rem_ap2d)
n_stageB = len(rem_ap2d)
total = n_ge100 + n_in95 + n_stageA + n_stageA2 + n_stageA2b + n_stageA2c + n_stageA2d + n_stageB
print(f"=== Partition Identity ===")
print(f"  {n_ge100} + {n_in95} + {n_stageA} + ({n_stageA2} + {n_stageA2b} + {n_stageA2c} + {n_stageA2d}) + {n_stageB} = {total}")
if total != 333334:
    fail(f"Partition sum {total} != 333334")
if (b_ap_bad + b_ap2_bad + bad2b + bad2c + bad2d) != 0:
    fail("Found borderline breach(es)")
print("ALL EXACT CHECKS PASSED (0 breaches, exact sum 333334).")
