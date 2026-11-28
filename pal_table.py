import sys
bases = {1: 1, 3: 2, 7: 4, 11: 6}
if "15" in sys.argv[1:]: bases[15] = 8
L = lambda d: (d + 2) // 2 + (1 if d % 4 == 1 and d > 1 else 0)   # ceil((d+1)/2) = (d+2)//2
Dmax = 60
U = [0] + [10**9] * Dmax
for d in range(1, Dmax + 1):
    U[d] = min(U[d - b] + t for b, t in bases.items() if b <= d)
exact = [d for d in range(1, Dmax + 1) if U[d] == L(d)]
assert all(U[d] >= L(d) for d in range(1, Dmax + 1))
print("bases", bases)
print("exact d (U==L):", exact, "count", len(exact))
print("first non-exact:", [(d, L(d), U[d]) for d in range(1, Dmax + 1) if U[d] != L(d)][:6])
# n(r): smallest n with S(n) > r; determined when U(m) <= r for all m < n0 and L(n0) > r, n0 = smallest with L > r
for r in range(1, 14):
    n0 = min(n for n in range(1, Dmax + 1) if L(n) > r)
    ok = all(U[m] <= r for m in range(1, n0))
    print("r=%d n(r)=%s" % (r, n0 if ok else "undetermined (<=%d)" % n0))
