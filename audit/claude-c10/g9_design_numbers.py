"""G9 design support (no training): (1) fresh seeds by a fixed rule, (2) exact McNemar detectable differences, (3) width of the Newcombe CI.
Usage: python -X utf8 g9_design_numbers.py"""
import numpy as np
from scipy.stats import binomtest, norm

# (1) seeds: the first ten primes above 91000 (rule fixed before any G9 run; G7 and G8 seeds are not reused)
def is_prime(n): return n > 1 and all(n % d for d in range(2, int(n**.5) + 1))
seeds, n = [], 91000
while len(seeds) < 10:
    n += 1
    if is_prime(n): seeds.append(n)
print("G9 seeds (first ten primes > 91000):", seeds)

# (2) smallest discordant split with exact two-sided McNemar p below the first Holm level (alpha/4) and below alpha = 0.05
print("\nexact McNemar: smallest split (x/y) of n_d discordant pairs that reaches p < 0.0125 (Holm, first of 4) and p < 0.05;"
      " detectable paired risk difference (points) for N = 120 and N = 240 networks")
for nd in (10, 20, 30, 40, 60, 80, 120):
    row = []
    for a in (0.0125, 0.05):
        x = next(x for x in range(nd//2, nd + 1) if binomtest(x, nd, 0.5).pvalue < a)
        row.append(f"{x}/{nd - x}: {100*(2*x - nd)/120:5.1f} | {100*(2*x - nd)/240:4.1f}")
    print(f"  n_d = {nd:3d}   p<0.0125 -> {row[0]}    p<0.05 -> {row[1]}")

# (3) Newcombe (method 10) 95% interval for a paired difference of proportions
def wilson(x, n, z=1.959964):
    p = x/n; c = z*np.sqrt(p*(1 - p)/n + z*z/(4*n*n)); m = p + z*z/(2*n); d = 1 + z*z/n
    return (m - c)/d, (m + c)/d
def newcombe(a, b, c, d):          # a: both, b: first only, c: second only, d: neither
    n = a + b + c + d; p1, p2 = (a + b)/n, (a + c)/n; l1, u1 = wilson(a + b, n); l2, u2 = wilson(a + c, n)
    den = (a + b)*(c + d)*(a + c)*(b + d)
    num = a*d - b*c; phi = 0. if den == 0 else (max(num - n/2, 0) if num > 0 else num)/np.sqrt(den)
    dl = np.sqrt((p1 - l1)**2 - 2*phi*(p1 - l1)*(u2 - p2) + (u2 - p2)**2)
    du = np.sqrt((u1 - p1)**2 - 2*phi*(u1 - p1)*(p2 - l2) + (p2 - l2)**2)
    return p1 - p2 - dl, p1 - p2 + du
print("\nNewcombe 95% CI of the paired difference (points) when two strong arms are equal (both ~90% perfect):")
for N, disc in ((120, 10), (120, 20), (240, 20), (240, 40)):
    b = c = disc//2; a = int(0.9*N) - b; d = N - a - b - c
    lo, hi = newcombe(a, b, c, d); print(f"  N = {N}, discordant {b}/{c}: [{100*lo:+.1f}, {100*hi:+.1f}]")
print("  check against G8 LF vs LL (73/7 discordant, 34 both, 6 neither):", [round(100*float(v), 1) for v in newcombe(34, 73, 7, 6)])
