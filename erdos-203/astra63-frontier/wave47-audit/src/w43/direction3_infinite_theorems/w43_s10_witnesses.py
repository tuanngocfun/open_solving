import sys
import math
import itertools

q = 23

def verify_full_cover_44(label, A_c, B_c, C, D, m_val, q):
    """Verify all q*q points of GF(q)^2 are covered by:
       x in A_c, y in B_c, x+y in C, x+m_val*y in D.
    """
    A_c_s, B_c_s, C_s, D_s = set(A_c), set(B_c), set(C), set(D)
    uncovered = []
    for x in range(q):
        for y in range(q):
            if (x in A_c_s) or (y in B_c_s) or ((x + y) % q in C_s) or ((x + m_val * y) % q in D_s):
                continue
            uncovered.append((x, y))
    total_lines = len(A_c_s) + len(B_c_s) + len(C_s) + len(D_s)
    print(f"[{label}] q={q}, m={m_val}: sizes=({len(A_c_s)},{len(B_c_s)},{len(C_s)},{len(D_s)}), "
          f"total_lines={total_lines}, covered={q*q - len(uncovered)}/{q*q}, uncovered={len(uncovered)}")
    return len(uncovered) == 0

def transform_m_neg1_to_m2(A, B, C, D, q):
    """Given a cover of A x B by {x+y in C} U {x-y in D} (slopes inf, 0, -1, +1),
    apply the linear change of variables that maps the 4 slopes (inf, 0, -1, +1) -> (inf, 0, -1, -2):
      Let x' = x, y' = ? Wait:
      In (x, y): lines are:
        x = const       (A_c)
        y = const       (B_c)
        x + y = const   (C)
        x - y = const   (D)
      Map (x, y) -> (u, v) = (x - y, 2y)? No:
        u = x + y  => C becomes u = const (slope inf)
        v = x - y  => D becomes v = const (slope 0)
        Then u + v = 2x => A_c becomes u + v = const (slope -1)
        And u - v = 2y => B_c becomes u - v = const (slope +1)
      To get slope -2, use the 3-slope affine map fixing inf, 0, -1:
        No, PGL_2(q) fixes (inf, 0, -1, -2) <-> (inf, 0, -1, +1) by permuting the 4 slopes!
        Specifically, swap {inf, 0, -1, +1} -> {0, inf, -1, -2}?
        Cross ratio of (inf, 0, -1, +1) is -1.
        For (s0, s1, s2, s3) = (-1, +1, inf, 0):
          m = ((0 - 1)(inf - (-1))) / ((0 - (-1))(inf - 1)) = (-1) / 1 = -1.
        For (s0, s1, s2, s3) = (inf, -1, 0, +1):
          m = ((1 - (-1))(0 - inf)) / ((1 - inf)(0 - (-1))) = 2 / 1 = 2!!
        YES! So the linear map sending lines:
          x = t     (inf) -> inf:  u = x
          x + y = t (-1)  -> 0:    v = x + y
        gives:
          y = t     (0)   -> v - u = t  => u - v = -t  (slope -1!)
          x - y = t (+1)  -> 2u - v = t => u + (-1/2)v = t/2 ... wait:
            since y = v - u, x - y = u - (v - u) = 2u - v = t => (-2)u + v = -t (slope -2 in u/v)!
        Or set u = x + y, v = -x:
          x = t     -> v = -t         (slope 0)
          x + y = t -> u = t          (slope inf)
          y = t     -> u + v = t      (slope -1)
          x - y = t -> u + 2v = -t    (slope -2!)
    Check: u = x + y, v = -x => x = -v, y = u + v.
      Then x - y = -u - 2v = -t  <=>  u + 2v = t!
    """
    A_c = set(range(q)) - set(A)
    B_c = set(range(q)) - set(B)
    # In (u, v) = (x+y, -x):
    new_A_c = sorted(set(c % q for c in C))                       # u = c
    new_B_c = sorted(set((-a) % q for a in A_c))                  # v = -a
    new_C   = sorted(set(b % q for b in B_c))                     # u + v = y = b
    new_D   = sorted(set((-d) % q for d in D))                    # u + 2v = -(x-y) = -d
    return new_A_c, new_B_c, new_C, new_D

# 1. Verify (11, 11, 11, 11, 2) at q=23!
r = 6
A = list(range(2 * r))
B = list(range(2 * r))
C = [(2 * j + 1) % 23 for j in range(2 * r - 1)]
D = [(2 * j) % 23 for j in range(-(r - 1), r)]
nAc, nBc, nC, nD = transform_m_neg1_to_m2(A, B, C, D, 23)
verify_full_cover_44("(11,11,11,11,2) WITNESS", nAc, nBc, nC, nD, 2, 23)
print("  A_c =", nAc)
print("  B_c =", nBc)
print("  C   =", nC)
print("  D   =", nD)

# 2. Verify 10x10 (9, 9, 9, 9, 2) at q=19!
r10 = 5
A10 = list(range(2 * r10))
B10 = list(range(2 * r10))
C10 = [(2 * j + 1) % 19 for j in range(2 * r10 - 1)]
D10 = [(2 * j) % 19 for j in range(-(r10 - 1), r10)]
nAc10, nBc10, nC10, nD10 = transform_m_neg1_to_m2(A10, B10, C10, D10, 19)
verify_full_cover_44("10x10 (9,9,9,9,2) q=19 WITNESS", nAc10, nBc10, nC10, nD10, 2, 19)

# 3. Also test (13, 13, 13, 5, 2) and (17, 9, 9, 9, 2) at q=23!
# First check if a simple parity/AP construction covers (13, 13, 13, 5, 2) or (17, 9, 9, 9, 2)
# In (13, 13, 13, 5, -1) frame: |A| = |B| = 10, |C| = 13, |D| = 5!
# Try A = B = {0, 1, ..., 9}:
#   x - y is in {-9..9}. To use only |D| = 5 lines, D = {-4, -2, 0, 2, 4} covers only 5 even diffs, leaving +-6, +-8.
#   WAIT: what about A = B = {0, 1, ..., 9} in mod 23? No, x+y has 19 values; removing 5 diffs leaves >13 sums.
#   What about A = {0, 1, ..., 9}, B = {0, 1, ..., 9} with D = {0, 1, 2, ...}?
# Check with exact counts for APs of different step sizes / shifted APs!
def try_ap_cover(a_sz, b_sz, c_sz, d_sz, q, m_val=2):
    """Quick check for AP covers of (q-a_sz, q-b_sz, c_sz, d_sz) at m=-1."""
    alpha, beta = q - a_sz, q - b_sz
    # Try A = {0..alpha-1}, B = {0..beta-1} with parity split (odd sums vs even diffs)
    A = list(range(alpha))
    B = list(range(beta))
    pairs = [(x, y) for x in A for y in B]
    # Test all odd/even splits
    even_s = sorted(set((x + y) % q for x, y in pairs if (x + y) % 2 == 0))
    odd_s  = sorted(set((x + y) % q for x, y in pairs if (x + y) % 2 == 1))
    even_d = sorted(set((x - y) % q for x, y in pairs if (x - y) % 2 == 0))
    odd_d  = sorted(set((x - y) % q for x, y in pairs if (x - y) % 2 == 1))
    # Also try with step 2: A = {0, 1, ..., alpha-1}
    print(f"  AP ({alpha}x{beta}) at m=-1: |even_s|={len(even_s)}, |odd_s|={len(odd_s)}, "
          f"|even_d|={len(even_d)}, |odd_d|={len(odd_d)} (need c={c_sz}, d={d_sz})")
    return None

print("\nChecking AP parity sizes for remaining 2 orbits at q=23:")
try_ap_cover(13, 13, 13, 5, 23)
try_ap_cover(13, 13, 5, 13, 23)
try_ap_cover(17, 9, 9, 9, 23)
try_ap_cover(9, 17, 9, 9, 23)

# Wait! In (17, 9, 9, 9, 2): S4-orbit has m=-1 with sizes (17, 9, 9, 9) OR (9, 9, 17, 9)!
# Check (9, 9, 17, 9) => |A| = 14, |B| = 14, |C| = 17, |D| = 9!
# Check (17, 9, 9, 9) => |A| = 6, |B| = 14, |C| = 9, |D| = 9!
#   OH!! |A| = 6, |B| = 14, |C| = 9, |D| = 9 AT m = -1!!
#   Look at even_s and odd_d for A = {0..5}, B = {0..13}:
#   odd sums: {1, 3, 5, ..., 17} -> size 9! (EXACTLY 9!!)
#   even diffs: {-12, -10, ..., 4} -> size 9! (EXACTLY 9!!)
#   TOTAL = 9 + 9 = 18 = |C| + |D|!!
print("\n=== TESTING (17, 9, 9, 9, 2) EXACT WITNESS! ===")
A2 = list(range(6))
B2 = list(range(14))
C2 = [(2 * j + 1) % 23 for j in range(9)]            # {1, 3, 5, ..., 17} (size 9)
D2 = [(2 * j) % 23 for j in range(-6, 3)]            # {-12, -10, ..., 4} (size 9)
nAc2, nBc2, nC2, nD2 = transform_m_neg1_to_m2(A2, B2, C2, D2, 23)
verify_full_cover_44("(17,9,9,9,2) WITNESS", nAc2, nBc2, nC2, nD2, 2, 23)
print("  A_c =", nAc2)
print("  B_c =", nBc2)
print("  C   =", nC2)
print("  D   =", nD2)

# NOW CHECK (13, 13, 13, 5, 2)!!
# In m=-1 frame: sizes (13, 13, 13, 5) => |A| = 10, |B| = 10, |C| = 13, |D| = 5!
# OR permute (13, 13, 13, 5) -> (13, 5, 13, 13) => |A| = 10, |B| = 18, |C| = 13, |D| = 13!
# OR permute (13, 13, 13, 5) -> (5, 13, 13, 13) => |A| = 18, |B| = 10, |C| = 13, |D| = 13!
# CHECK A = {0..9}, B = {0..17} AT m = -1:
#   odd sums: {1, 3, 5, ..., 25}? Wait: mod 23, 25=2! Even better: A = {0..10}? No, |A|=10, |B|=18!
#   odd sums in [0..26]: {1,3,5,7,9,11,13,15,17,19,21,23,25} -> 13!
#   even diffs in [-17..9]: {-16,-14,-12,-10,-8,-6,-4,-2,0,2,4,6,8} -> 13!
print("\n=== TESTING (13, 13, 13, 5, 2) EXACT WITNESS! ===")
A3 = list(range(10))
B3 = list(range(18))
C3 = [(2 * j + 1) % 23 for j in range(13)]           # {1,3,5,...,25} mod 23 (size 13)
D3 = [(2 * j) % 23 for j in range(-8, 5)]            # {-16,-14,...,8} mod 23 (size 13)
nAc3, nBc3, nC3, nD3 = transform_m_neg1_to_m2(A3, B3, C3, D3, 23)
verify_full_cover_44("(13,13,13,5,2) WITNESS", nAc3, nBc3, nC3, nD3, 2, 23)
print("  A_c =", nAc3)
print("  B_c =", nBc3)
print("  C   =", nC3)
print("  D   =", nD3)
